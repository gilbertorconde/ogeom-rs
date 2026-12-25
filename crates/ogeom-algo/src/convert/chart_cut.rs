//! Where a converted surface's chart closes.
//!
//! A periodic surface converts to a spline patch that closes without
//! repeating: the patch's chart is one period wide, and its two edges image
//! the same column. A face's trims re-derived on the patch lie inside that
//! chart only where the closure falls on the face's own seam, or clear of
//! the face altogether. The conversion is taken over the period that puts it
//! there; a face that runs all the way round with no seam has no such
//! period, and is refused by name.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{
    Curve2d as _, Curve3d as _, PlanarCurve, Surface as _, SurfaceGeometry, TrimmedSurface,
};
use ogeom_math::Point2;
use ogeom_topo::{EdgeRepr, Model, Orientation, Shape, SurfaceId};

/// One of a chart's two directions.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Along {
    U,
    V,
}

impl Along {
    const fn of(self, p: Point2) -> f64 {
        match self {
            Self::U => p.x,
            Self::V => p.y,
        }
    }

    const fn across(self) -> Self {
        match self {
            Self::U => Self::V,
            Self::V => Self::U,
        }
    }

    const fn name(self) -> &'static str {
        match self {
            Self::U => "u",
            Self::V => "v",
        }
    }
}

/// A face's surface restated over the period its trims sit inside, and
/// where its chart closes.
pub(super) struct Charted {
    pub(super) surface: SurfaceGeometry,
    pub(super) closure: Closure,
}

/// Where a converted chart closes, read in the face's own chart: for each
/// direction that closes, the column (or row) it starts on, its period, and
/// how far off that column a trim still stands on it.
#[derive(Clone, Copy, Default)]
pub(super) struct Closure {
    u: Option<Cut>,
    v: Option<Cut>,
}

#[derive(Clone, Copy)]
struct Cut {
    start: f64,
    period: f64,
    slack: f64,
}

/// Where a coordinate of the face's own chart stands against the converted
/// chart's closure.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Stated {
    /// On the closure, either edge of the chart.
    On,
    /// Beside it, just after the chart's start or just before its end.
    Beside { after_start: bool },
}

impl Closure {
    /// Where `x`, a `u` (`in_u`) or `v` of the face's own chart, stands;
    /// `None` where that direction of the chart does not close.
    pub(super) fn stated(&self, in_u: bool, x: f64) -> Option<Stated> {
        let cut = if in_u { self.u } else { self.v }?;
        let off = x - cut.start;
        let off = off - cut.period * (off / cut.period).round();
        Some(if off.abs() <= cut.slack {
            Stated::On
        } else {
            Stated::Beside {
                after_start: off > 0.0,
            }
        })
    }
}

/// `surface`, the surface a face's conversion converts, restated over the
/// period of each closed direction that the face's own trims, on
/// `surface_id`, sit inside: from the column of the face's seam, or, for a
/// face with no seam that way, from inside the gap its trims leave. The
/// surface itself where its own window already is that period, or it does
/// not close.
///
/// Every reading is of a trim's form: its ends for where a wire goes next,
/// and closed-form extremes, or a spline's control hull, for its reach.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// the face runs all the way round a closed direction with no seam edge, its
/// seam does not run along one column, its trims reach all the way round, or
/// an edge of it has no trim on its surface.
pub(super) fn over_the_face_s_period(
    model: &Model,
    face: &Shape,
    surface_id: SurfaceId,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Charted> {
    let (basis, window) = match surface {
        SurfaceGeometry::Trimmed(t) => (t.basis(), surface.domain()),
        other => (other, other.domain()),
    };
    let ((bu0, bu1), (bv0, bv1)) = basis.domain();
    let closes = |periodic: bool, (a, b): (f64, f64), period: f64| {
        periodic && period.is_finite() && (b - a - period).abs() <= tol.parametric()
    };
    let u_period = closes(basis.is_periodic_u(), window.0, bu1 - bu0).then_some(bu1 - bu0);
    let v_period = closes(basis.is_periodic_v(), window.1, bv1 - bv0).then_some(bv1 - bv0);
    let mut charted = Charted {
        surface: surface.clone(),
        closure: Closure::default(),
    };
    if u_period.is_none() && v_period.is_none() {
        return Ok(charted);
    }
    let trims = face_trims(model, face, surface_id)?;
    let mut cut = window;
    for (along, period) in [(Along::U, u_period), (Along::V, v_period)] {
        let Some(period) = period else {
            continue;
        };
        let own = if along == Along::U {
            window.0
        } else {
            window.1
        };
        // A face with no boundary covers the whole surface, and has no trim
        // to place.
        let (range, slack) = if trims.wires.is_empty() {
            (own, tol.parametric())
        } else {
            Chart::new(model, surface_id, along, period)?.period_for(&trims, own, tol)?
        };
        let stated = Some(Cut {
            start: range.0,
            period,
            slack,
        });
        if along == Along::U {
            cut.0 = range;
            charted.closure.u = stated;
        } else {
            cut.1 = range;
            charted.closure.v = stated;
        }
    }
    if cut != window {
        charted.surface = TrimmedSurface::new(basis.clone(), cut.0, cut.1, tol)?.into();
    }
    Ok(charted)
}

/// The rows `(lo, hi)` a face on a surface of revolution whose profile
/// closes on itself (a whole circle or ellipse turned) uses, exactly, read
/// off its trims' forms; `None` where the face has a seam round the
/// profile, or its trims take the whole profile, which then converts whole.
///
/// # Errors
///
/// As [`over_the_face_s_period`], read along the profile.
pub(super) fn rows_of_a_closed_profile(
    model: &Model,
    face: &Shape,
    surface_id: SurfaceId,
    period: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(f64, f64)>> {
    let trims = face_trims(model, face, surface_id)?;
    if trims.wires.is_empty() {
        return Ok(None);
    }
    let chart = Chart::new(model, surface_id, Along::V, period)?;
    if chart.seam_column(&trims, tol)?.is_some() {
        return Ok(None);
    }
    let (lo, hi) = chart.lifted_reach(&trims, tol)?;
    Ok((hi - lo < period - 2.0 * tol.parametric()).then_some((lo, hi)))
}

/// One edge of a wire, as the wire walks it.
struct Piece<'a> {
    curve: &'a PlanarCurve,
    range: (f64, f64),
    backwards: bool,
}

impl Piece<'_> {
    /// Where the wire enters and leaves this piece.
    fn ends(&self, tol: Tolerances) -> OgeomResult<(Point2, Point2)> {
        let a = self.curve.point_at(self.range.0, tol)?;
        let b = self.curve.point_at(self.range.1, tol)?;
        Ok(if self.backwards { (b, a) } else { (a, b) })
    }

    fn reach(&self, along: Along, tol: Tolerances) -> OgeomResult<(f64, f64)> {
        reach(self.curve, self.range, along, tol)?.ok_or_else(|| {
            ogeom_core::OgeomError::Construction(
                format!(
                    "a trim of the face has no reach to read in {}, so the period the \
                     converted chart is taken over cannot be placed",
                    along.name()
                )
                .into(),
            )
        })
    }
}

/// A seam's two sides over its range, and the edge's tolerance in space.
struct Seam<'a> {
    forward: &'a PlanarCurve,
    reversed: &'a PlanarCurve,
    range: (f64, f64),
    tolerance: f64,
}

/// A face's trims as its wires walk them.
struct Trims<'a> {
    wires: Vec<Vec<Piece<'a>>>,
    /// Each seam once, however often its face walks it.
    seams: Vec<Seam<'a>>,
}

fn face_trims<'a>(model: &'a Model, face: &Shape, surface_id: SurfaceId) -> OgeomResult<Trims<'a>> {
    let pcurve = |id| {
        model
            .geometry()
            .pcurve(id)
            .ok_or_else(|| ogeom_core::OgeomError::Dangling("a trim is not in this model".into()))
    };
    let mut trims = Trims {
        wires: Vec::new(),
        seams: Vec::new(),
    };
    let mut seams_seen = Vec::new();
    for wire in model.ordered_children_of(&face.oriented(Orientation::Forward))? {
        let mut pieces = Vec::new();
        for edge in model.ordered_children_of(&wire)? {
            let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                ogeom_bail!(Construction, "edge node holds no edge data");
            };
            let backwards = edge.orientation() == Orientation::Reversed;
            match data.pcurve_for(surface_id, edge.location()) {
                Some(EdgeRepr::PCurve { curve, range, .. }) => pieces.push(Piece {
                    curve: pcurve(*curve)?,
                    range: *range,
                    backwards,
                }),
                Some(EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    ..
                }) => {
                    if !seams_seen.contains(&(*forward, *reversed)) {
                        seams_seen.push((*forward, *reversed));
                        trims.seams.push(Seam {
                            forward: pcurve(*forward)?,
                            reversed: pcurve(*reversed)?,
                            range: *range,
                            tolerance: data.tolerance.get(),
                        });
                    }
                    // Each occurrence walks its own side.
                    pieces.push(Piece {
                        curve: pcurve(if backwards { *reversed } else { *forward })?,
                        range: *range,
                        backwards,
                    });
                }
                _ => ogeom_bail!(
                    Construction,
                    "an edge of the face has no trim on its surface, so the period \
                     the converted chart is taken over cannot be read"
                ),
            }
        }
        if !pieces.is_empty() {
            trims.wires.push(pieces);
        }
    }
    Ok(trims)
}

/// One closed direction of a face's own surface, as the face's trims state
/// it.
struct Chart<'a> {
    /// The surface the face's trims are stated on, in model units.
    stated: &'a SurfaceGeometry,
    along: Along,
    period: f64,
}

/// Which way a wire turns where it meets a pole of its surface.
#[derive(Clone, Copy)]
enum Pole {
    /// The wire meets the pole from rows below it.
    Top,
    /// From rows above.
    Bottom,
}

/// Where a wire enters its next piece, lifted.
enum Joint {
    Lifted(f64),
    /// At a pole, along the column it left by, and the whole turn round
    /// the pole that would also meet it there.
    OpenPole(f64, f64),
}

/// A wire's run in the closed direction, lifted so each piece starts where
/// the one before ended.
struct Lifted {
    lo: f64,
    hi: f64,
    /// Whole periods the wire gains going once round.
    turns: f64,
    /// Whether the wire leaves a pole along the column it came in by, so
    /// that it turns round the pole no way or a whole turn, which its ends
    /// alone do not tell apart; the whole turn's sign as the face's side
    /// has it.
    open_pole: Option<f64>,
}

impl<'a> Chart<'a> {
    fn new(
        model: &'a Model,
        surface_id: SurfaceId,
        along: Along,
        period: f64,
    ) -> OgeomResult<Self> {
        let Some(stated) = model.geometry().surface(surface_id) else {
            ogeom_bail!(Dangling, "a face's surface is not in this model");
        };
        Ok(Self {
            stated,
            along,
            period,
        })
    }

    /// The period of this direction, `(lo, lo + period)`, the face's trims
    /// sit inside, `window`, the surface's own, where they already do; and
    /// how far off its start a trim still stands on the closure.
    fn period_for(
        &self,
        trims: &Trims<'_>,
        window: (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<((f64, f64), f64)> {
        let (period, near) = (self.period, tol.parametric());
        let same_column = |a: f64, b: f64, slack: f64| {
            let off = a - b;
            (off - period * (off / period).round()).abs() <= slack
        };
        // The chart starts where the seam starts; the rest of the seam
        // strays from that column within its edge's tolerance.
        if let Some((at, slack)) = self.seam_column(trims, tol)? {
            if same_column(at, window.0, near) {
                return Ok((window, slack));
            }
            return Ok(((at, at + period), slack));
        }
        // No seam: the face lies within one period, and the chart is taken
        // from inside the gap its trims leave.
        let (lo, hi) = self.lifted_reach(trims, tol)?;
        let gap = period - (hi - lo);
        // A start whose period holds the trims clear of the closure.
        let holds = |start: f64| start < lo - near && start + period > hi + near;
        // The surface's own window, a whole number of periods over, where
        // it already holds the face.
        if holds(window.0 + period * ((lo - near - window.0) / period).floor()) {
            return Ok((window, near));
        }
        // A start a whole quarter of a period from the surface's own: a
        // converted circle's spans run a quarter turn each from the chart's
        // start, and a rim converted on its own shares them, so its trim
        // on the patch is an exact row of the patch. Otherwise the middle
        // of the gap. A gap too narrow for either leaves one side, or
        // within the parametric tolerance both, on the closure: the chart
        // starts where the face does, and the face closes on itself only
        // where its sides stand that near.
        let middle = lo - gap * 0.5;
        let quarter = period * 0.25;
        let aligned = window.0 + quarter * ((middle - window.0) / quarter).round();
        let start = if holds(aligned) {
            aligned
        } else if holds(middle) {
            middle
        } else {
            lo
        };
        if same_column(start, window.0, near) {
            return Ok((window, near));
        }
        Ok(((start, start + period), near))
    }

    /// The column the face's seams in this direction stand on, a period
    /// from where each other side stands, and how far a seam may stray
    /// from it in this direction within its edge's tolerance; `None` for a
    /// face with no seam this way.
    fn seam_column(&self, trims: &Trims<'_>, tol: Tolerances) -> OgeomResult<Option<(f64, f64)>> {
        let (along, period, near) = (self.along, self.period, tol.parametric());
        let mut column: Option<(f64, f64)> = None;
        for seam in &trims.seams {
            let a = along.of(seam.forward.point_at(seam.range.0, tol)?);
            let b = along.of(seam.reversed.point_at(seam.range.0, tol)?);
            if (((a - b).abs() - period) / period).abs() > 1e-6 {
                continue;
            }
            let across = [
                reach(seam.forward, seam.range, along.across(), tol)?,
                reach(seam.reversed, seam.range, along.across(), tol)?,
            ];
            // A side strays from its column by its reach in this direction,
            // which moves its points in space by at most that times the
            // fastest the surface runs this way over the rows it spans.
            let slack = match across {
                [Some(f), Some(r)] => self
                    .speed_bound((f.0.min(r.0), f.1.max(r.1)), tol)?
                    .filter(|speed| *speed > 0.0)
                    .map_or(near, |speed| near.max(seam.tolerance / speed)),
                _ => near,
            };
            let sides = [
                reach_within(seam.forward, seam.range, along, slack, tol)?,
                reach_within(seam.reversed, seam.range, along, slack, tol)?,
            ];
            let straight = sides
                .iter()
                .all(|side| side.is_some_and(|(lo, hi)| hi - lo <= slack));
            if !straight {
                ogeom_bail!(
                    Construction,
                    "the face's seam does not run along one column in {}, so no chart of the \
                     converted surface, which closes without repeating, holds its trims",
                    along.name()
                );
            }
            let at = a.min(b);
            match column {
                Some((held, held_slack)) => {
                    let off = at - held;
                    if (off - period * (off / period).round()).abs() > held_slack.max(slack) {
                        ogeom_bail!(
                            Construction,
                            "the face's seams stand on different columns in {}, so no chart of \
                             the converted surface, which closes without repeating, holds its \
                             trims",
                            along.name()
                        );
                    }
                }
                None => column = Some((at, slack)),
            }
        }
        Ok(column)
    }

    /// The least and greatest value the face's trims take in this
    /// direction, each wire lifted so it runs on unbroken and each hole
    /// stated a period from its outline taken back to it.
    fn lifted_reach(&self, trims: &Trims<'_>, tol: Tolerances) -> OgeomResult<(f64, f64)> {
        let (along, period, near) = (self.along, self.period, tol.parametric());
        let mut spans = Vec::with_capacity(trims.wires.len());
        for wire in &trims.wires {
            let mut lifted = self.lifted(wire, false, tol)?;
            if lifted.turns != 0.0 && lifted.open_pole == Some(-lifted.turns.signum()) {
                // A wire that would wind leaves a pole down the column it
                // came up by: it turns a whole turn round the pole, the one
                // reading of the pole that closes it.
                lifted = self.lifted(wire, true, tol)?;
            }
            if lifted.turns != 0.0 {
                ogeom_bail!(
                    Construction,
                    "the face's trims reach all the way round its surface in {} with no seam \
                     edge, so the converted surface, which closes without repeating, has no \
                     chart that holds them; give it a seam first",
                    along.name()
                );
            }
            spans.push((lifted.lo, lifted.hi));
        }
        // The outline holds every hole, so it is the widest; a hole stated
        // a period over is taken back to it.
        let Some(&(mut lo, mut hi)) = spans
            .iter()
            .max_by(|a, b| (a.1 - a.0).total_cmp(&(b.1 - b.0)))
        else {
            ogeom_bail!(Construction, "a face with no trims has no period to read");
        };
        let middle = f64::midpoint(lo, hi);
        for &(a, b) in &spans {
            let shift = period * ((middle - f64::midpoint(a, b)) / period).round();
            lo = lo.min(a + shift);
            hi = hi.max(b + shift);
        }
        if hi - lo > period + near {
            ogeom_bail!(
                Construction,
                "the face's trims reach all the way round its surface in {}, so the converted \
                 surface, which closes without repeating, has no chart clear of them",
                along.name()
            );
        }
        Ok((lo, hi))
    }

    /// One wire's run in this direction, each piece shifted by whole
    /// periods to start where the one before ended. Where two pieces meet
    /// at a pole, the run round the pole goes the way that keeps the face
    /// on the wire's left: back along the pole's row at a top pole, on
    /// along it at a bottom one. A wire leaving a pole down the column it
    /// came up by turns round it a whole turn where `round_open_poles`
    /// says, and not at all otherwise.
    fn lifted(
        &self,
        wire: &[Piece<'_>],
        round_open_poles: bool,
        tol: Tolerances,
    ) -> OgeomResult<Lifted> {
        let (along, period) = (self.along, self.period);
        let mut out = Lifted {
            lo: f64::INFINITY,
            hi: f64::NEG_INFINITY,
            turns: 0.0,
            open_pole: None,
        };
        let Some(first) = wire.first() else {
            return Ok(out);
        };
        let start = first.ends(tol)?.0;
        // Where the wire stands, lifted, after each piece.
        let mut at = along.of(start);
        let mut previous: Option<&Piece<'_>> = None;
        for (k, piece) in wire.iter().chain(core::iter::once(first)).enumerate() {
            let (enter, leave) = piece.ends(tol)?;
            let next = match previous {
                None => at,
                Some(before) => {
                    let joint = self.step_over(before, at, piece, enter, tol)?;
                    let lifted = match joint {
                        Joint::Lifted(x) => x,
                        Joint::OpenPole(x, whole) => {
                            out.open_pole = Some(whole.signum());
                            if round_open_poles { x + whole } else { x }
                        }
                    };
                    out.lo = out.lo.min(at.min(lifted));
                    out.hi = out.hi.max(at.max(lifted));
                    lifted
                }
            };
            if k == wire.len() {
                // Back at the first piece: how far round the wire went,
                // a whole number of periods by construction.
                out.turns = ((next - along.of(start)) / period).round();
                break;
            }
            let shift = next - along.of(enter);
            let (lo, hi) = piece.reach(along, tol)?;
            out.lo = out.lo.min(lo + shift);
            out.hi = out.hi.max(hi + shift);
            at = along.of(leave) + shift;
            previous = Some(piece);
        }
        Ok(out)
    }

    /// Where, lifted, the wire enters `next` at `enter`, having left
    /// `before` lifted to `at`.
    fn step_over(
        &self,
        before: &Piece<'_>,
        at: f64,
        next: &Piece<'_>,
        enter: Point2,
        tol: Tolerances,
    ) -> OgeomResult<Joint> {
        let (along, period, near) = (self.along, self.period, tol.parametric());
        let gap = along.of(enter) - at;
        let over = gap - period * (gap / period).round();
        let across = along.across();
        let row = across.of(before.ends(tol)?.1);
        let slack = near.max(1e-9 * row.abs());
        let on_pole = along == Along::U
            && (across.of(enter) - row).abs() <= slack
            && self.is_pole_row(row, tol);
        if !on_pole {
            // The pieces meet, to the rounding or a period over; any gap
            // left is crossed the short way.
            return Ok(Joint::Lifted(at + over));
        }
        // Which side of the pole's row each piece lies on: below it, above
        // it, or along it (both).
        let side = |piece: &Piece<'_>| -> OgeomResult<(bool, bool)> {
            let (lo, hi) = piece.reach(across, tol)?;
            Ok((hi <= row + slack, lo >= row - slack))
        };
        let ((below_a, above_a), (below_b, above_b)) = (side(before)?, side(next)?);
        let (below, above) = (below_a && below_b, above_a && above_b);
        if over.abs() <= near {
            // The pieces meet. Only two pieces off the row, meeting the
            // pole from one side, leave the way round it open: the wire
            // leaves down the column it came up by.
            let off_row = !(below_a && above_a) && !(below_b && above_b);
            return Ok(match (off_row, below, above) {
                (true, true, false) => Joint::OpenPole(at + over, -period),
                (true, false, true) => Joint::OpenPole(at + over, period),
                _ => Joint::Lifted(at + over),
            });
        }
        let pole = match (below, above) {
            (true, false) => Pole::Top,
            (false, true) => Pole::Bottom,
            _ => ogeom_bail!(
                Construction,
                "a wire of the face meets a pole of its surface from both sides, so the \
                 period the converted chart is taken over cannot be read"
            ),
        };
        Ok(Joint::Lifted(match pole {
            Pole::Top => at - (-gap).rem_euclid(period),
            Pole::Bottom => at + gap.rem_euclid(period),
        }))
    }

    /// Whether the row at `v` of the stated surface closes to a point, in
    /// closed form: a cone's apex, a sphere's pole, a profile's point on
    /// its axis.
    fn is_pole_row(&self, v: f64, tol: Tolerances) -> bool {
        let mut surface = self.stated;
        while let SurfaceGeometry::Trimmed(t) = surface {
            surface = t.basis();
        }
        let radius = match surface {
            SurfaceGeometry::Cone(c) => c.cone().radius_at(v),
            SurfaceGeometry::Sphere(s) => s.sphere().radius() * v.cos(),
            SurfaceGeometry::Torus(t) => t
                .torus()
                .minor_radius()
                .mul_add(v.cos(), t.torus().major_radius()),
            SurfaceGeometry::Revolution(r) => match r.curve().point_at(v, tol) {
                Ok(p) => p.distance(r.axis().project(p)),
                Err(_) => return false,
            },
            _ => return false,
        };
        radius.abs() <= tol.confusion()
    }

    /// The most the stated surface's point moves in space per unit of this
    /// direction, over the rows or columns `across` spans, in closed form;
    /// `None` where no closed form is to hand.
    fn speed_bound(&self, across: (f64, f64), tol: Tolerances) -> OgeomResult<Option<f64>> {
        let mut surface = self.stated;
        while let SurfaceGeometry::Trimmed(t) = surface {
            surface = t.basis();
        }
        Ok(match (self.along, surface) {
            (Along::U, SurfaceGeometry::Cylinder(c)) => Some(c.cylinder().radius()),
            (Along::U, SurfaceGeometry::Cone(c)) => {
                let cone = c.cone();
                Some(
                    cone.radius_at(across.0)
                        .abs()
                        .max(cone.radius_at(across.1).abs()),
                )
            }
            (Along::U, SurfaceGeometry::Sphere(s)) => Some(s.sphere().radius()),
            (Along::U, SurfaceGeometry::Torus(t)) => {
                Some(t.torus().major_radius() + t.torus().minor_radius())
            }
            (Along::V, SurfaceGeometry::Torus(t)) => Some(t.torus().minor_radius()),
            (Along::U, SurfaceGeometry::Revolution(r)) => {
                // A point turned about the axis moves at its distance from
                // it, which over a box is greatest at a corner.
                let Ok(bound) = crate::measure::curve_bounds_over(r.curve(), across, tol) else {
                    return Ok(None);
                };
                let (Some(low), Some(high)) = (bound.low(), bound.high()) else {
                    return Ok(None);
                };
                let axis = r.axis();
                let mut far: f64 = 0.0;
                for corner in 0..8_u8 {
                    let pick = |bit: u8, a: f64, b: f64| if corner & bit == 0 { a } else { b };
                    let p = ogeom_math::Point::new(
                        pick(1, low.x, high.x),
                        pick(2, low.y, high.y),
                        pick(4, low.z, high.z),
                    );
                    far = far.max(p.distance(axis.project(p)));
                }
                Some(far)
            }
            _ => None,
        })
    }
}

/// The least and greatest value `curve` takes in `along` over `range`, or
/// bounds holding them: closed-form extremes for lines, conics and trig
/// curves, the control hull of a spline's piece over the range. `None`
/// for a rational spline with a weight that is not positive, which its
/// hull need not hold.
fn reach(
    curve: &PlanarCurve,
    range: (f64, f64),
    along: Along,
    tol: Tolerances,
) -> OgeomResult<Option<(f64, f64)>> {
    let of_vector = |v: ogeom_math::Vector2| along.of(Point2::new(v.x, v.y));
    let ends = |tol| -> OgeomResult<(f64, f64)> {
        let a = along.of(curve.point_at(range.0, tol)?);
        let b = along.of(curve.point_at(range.1, tol)?);
        Ok((a.min(b), a.max(b)))
    };
    Ok(match curve {
        PlanarCurve::Line(_) => Some(ends(tol)?),
        PlanarCurve::Circle(c) => {
            let circle = c.circle();
            let frame = circle.frame();
            let r = circle.radius();
            Some(trig_reach(
                along.of(circle.centre()),
                0.0,
                r * of_vector(frame.x().vector()),
                r * of_vector(frame.y().vector()),
                angles(range, c.is_reversed()),
            ))
        }
        PlanarCurve::Ellipse(e) => {
            let ellipse = e.ellipse();
            let frame = ellipse.frame();
            Some(trig_reach(
                along.of(ellipse.centre()),
                0.0,
                ellipse.major_radius() * of_vector(frame.x().vector()),
                ellipse.minor_radius() * of_vector(frame.y().vector()),
                angles(range, e.is_reversed()),
            ))
        }
        PlanarCurve::Hyperbola(h) => {
            let hyperbola = h.hyperbola();
            let frame = hyperbola.frame();
            let a = hyperbola.major_radius() * of_vector(frame.x().vector());
            let b = hyperbola.minor_radius() * of_vector(frame.y().vector());
            let (mut lo, mut hi) = ends(tol)?;
            // `a cosh t + b sinh t` turns where `tanh t = -b / a`.
            if a.abs() > b.abs() {
                let (d0, d1) = h.domain();
                let turn = (-b / a).atanh();
                let t = if h.is_reversed() {
                    d0 + d1 - turn
                } else {
                    turn
                };
                if t > range.0 && t < range.1 {
                    let x = along.of(hyperbola.centre()) + a * turn.cosh() + b * turn.sinh();
                    lo = lo.min(x);
                    hi = hi.max(x);
                }
            }
            Some((lo, hi))
        }
        PlanarCurve::Trig(t) => {
            let (d0, d1) = t.domain();
            let inner = if t.is_reversed() {
                (d0 + d1 - range.1, d0 + d1 - range.0)
            } else {
                range
            };
            Some(trig_reach(
                along.of(t.constant()),
                of_vector(t.linear()),
                of_vector(t.cosine()),
                of_vector(t.sine()),
                inner,
            ))
        }
        PlanarCurve::BSpline(b) => {
            // The hull of the piece over the range: the spline split at the
            // range's ends, which knot insertion does exactly.
            let (mut knots, mut control) = (b.knots().clone(), b.control_points().to_vec());
            let (start, end) = knots.domain();
            if range.0 > start + tol.parametric() && range.0 < end - tol.parametric() {
                (knots, control) = ogeom_math::bspline::split(&knots, &control, range.0, tol)?.1;
            }
            let (start, end) = knots.domain();
            if range.1 > start + tol.parametric() && range.1 < end - tol.parametric() {
                control = ogeom_math::bspline::split(&knots, &control, range.1, tol)?
                    .0
                    .1;
            }
            let (mut lo, mut hi) = ends(tol)?;
            for c in &control {
                if c.weight <= 0.0 {
                    return Ok(None);
                }
                let x = along.of(Point2::from_vector(c.scaled.to_vector() / c.weight));
                lo = lo.min(x);
                hi = hi.max(x);
            }
            Some((lo, hi))
        }
        PlanarCurve::Trimmed(t) => {
            let (d0, d1) = t.domain();
            let inner = if t.is_reversed() {
                (d0 + d1 - range.1, d0 + d1 - range.0)
            } else {
                range
            };
            reach(t.basis(), inner, along, tol)?
        }
        PlanarCurve::Offset(o) => reach(o.basis(), range, along, tol)?
            .map(|(lo, hi)| (lo - o.distance().abs(), hi + o.distance().abs())),
    })
}

/// `curve`'s [`reach`], narrowed where it is wider than `width` to what the
/// curve's halves, quarters and so on down to 256 pieces reach: each such
/// reading still bounds the curve, and a spline's control hull closes on
/// it as the pieces shrink.
fn reach_within(
    curve: &PlanarCurve,
    range: (f64, f64),
    along: Along,
    width: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(f64, f64)>> {
    const HALVINGS: u32 = 8;
    let mut held = reach(curve, range, along, tol)?;
    for halving in 1..=HALVINGS {
        let Some((lo, hi)) = held else {
            break;
        };
        if hi - lo <= width {
            break;
        }
        let pieces = 1_u32 << halving;
        let at = |k: u32| (range.1 - range.0).mul_add(f64::from(k) / f64::from(pieces), range.0);
        let mut finer = (f64::INFINITY, f64::NEG_INFINITY);
        for k in 0..pieces {
            let Some((a, b)) = reach(curve, (at(k), at(k + 1)), along, tol)? else {
                return Ok(held);
            };
            finer = (finer.0.min(a), finer.1.max(b));
        }
        held = Some((lo.max(finer.0), hi.min(finer.1)));
    }
    Ok(held)
}

/// The angles a conic stated by angle sweeps over `range`, turned the
/// other way where it is reversed.
fn angles(range: (f64, f64), reversed: bool) -> (f64, f64) {
    if reversed {
        (-range.1, -range.0)
    } else {
        range
    }
}

/// The least and greatest of `c + l t + a cos t + b sin t` over `t` in
/// `range`: at its ends, or where it turns, at `sin(t - φ) = l / R` for
/// `a cos t + b sin t = R cos(t - φ)`.
fn trig_reach(c: f64, l: f64, a: f64, b: f64, range: (f64, f64)) -> (f64, f64) {
    use core::f64::consts::{PI, TAU};
    let at = |t: f64| c + l * t + a * t.cos() + b * t.sin();
    let (mut lo, mut hi) = (at(range.0).min(at(range.1)), at(range.0).max(at(range.1)));
    let r = a.hypot(b);
    if r > 0.0 && l.abs() <= r {
        let phase = b.atan2(a);
        let rise = (l / r).asin();
        for first in [phase + rise, phase + PI - rise] {
            let mut t = first + ((range.0 - first) / TAU).ceil() * TAU;
            while t < range.1 {
                lo = lo.min(at(t));
                hi = hi.max(at(t));
                t += TAU;
            }
        }
    }
    (lo, hi)
}
