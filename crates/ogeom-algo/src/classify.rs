//! Where a point sits relative to a shape.
//!
//! Three answers, never two: inside, outside, or *on* the boundary within
//! tolerance. The third is not a hedge. Geometry that meets is the normal case
//! in a kernel (a boolean's whole job is finding it), and a classifier that
//! forces every point to one side has to pick, silently, for exactly the points
//! where the choice matters most.
//!
//! # Accuracy
//!
//! [`classify_in_solid`] and [`classify_on_face`] work from the tessellation,
//! so a point nearer the boundary than the deflection cannot be told from one
//! on it. That is reported as [`Containment::On`] rather than guessed: the
//! band the answer is uncertain within is the deflection, and saying so is the
//! difference between an approximate answer and a wrong one.
//!
//! Tightening the deflection narrows the band. It never removes it: the
//! exact question needs ray/surface intersection, which is
//! [`classify_in_solid_exact`]: rays cast against the faces' true surfaces,
//! where the uncertain band shrinks from the deflection to the tolerance.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_math::{Aabb, Direction, Point, Point2, Vector};
use ogeom_mesh::{Deflection, RingShortfall, inside_boundary, open_chart_ring_held, triangulate};
use ogeom_topo::{Model, NodeData, Shape, ShapeType};

use crate::measure::project_on_surface;

/// Where a point sits relative to a shape.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Containment {
    /// Strictly inside.
    In,
    /// On the boundary, within tolerance of it.
    On,
    /// Strictly outside.
    Out,
}

impl Containment {
    /// Whether the point is inside or on the boundary.
    #[must_use]
    pub const fn is_inside_or_on(self) -> bool {
        matches!(self, Self::In | Self::On)
    }

    /// The classification of the same point against the complement.
    ///
    /// `In` and `Out` swap; `On` is its own opposite, since a boundary is
    /// shared by both sides.
    #[must_use]
    pub const fn inverted(self) -> Self {
        match self {
            Self::In => Self::Out,
            Self::On => Self::On,
            Self::Out => Self::In,
        }
    }
}

/// Where a point sits relative to a face.
///
/// A point off the face's surface is [`Containment::Out`]: a face is a patch of
/// surface, so "inside" can only mean inside its trimming, and a point in space
/// that does not lie on the surface at all is not inside anything.
///
/// The trim is drawn to `deflection`'s chord and angle; its
/// [`min_edge`](Deflection::min_edge) and [`max_edge`](Deflection::max_edge)
/// shape meshes, not sides, and are not read.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if `face` is not a
/// face, or the deflection settings are unusable;
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if a handle fails to
/// resolve.
pub fn classify_on_face(
    model: &Model,
    face: &Shape,
    point: Point,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Containment> {
    deflection.validate()?;
    classify_point(model, face, point, Some(lengths_unread(deflection)), tol)
}

/// `deflection` without its length controls. A side does not depend on how
/// long a mesh's edges are, and the chord bands classification reads are
/// measured on the face's unplaced surface, as unsized rings are drawn: a
/// sized ring keeps to the chord where the face stands instead, and a
/// length floor can leave it short of the chord.
fn lengths_unread(deflection: Deflection) -> Deflection {
    Deflection {
        min_edge: None,
        max_edge: None,
        ..deflection
    }
}

/// Like [`classify_on_face`], but refine a point in the chord band until
/// only the face tolerance and the intersection accuracy remain.
///
/// # Errors
///
/// As [`classify_on_face`], or a trim that cannot meet the required chord.
#[doc(hidden)]
pub fn classify_on_face_precise(
    model: &Model,
    face: &Shape,
    point: Point,
    tol: Tolerances,
) -> OgeomResult<Containment> {
    classify_point(model, face, point, None, tol)
}

fn classify_point(
    model: &Model,
    face: &Shape,
    point: Point,
    requested: Option<Deflection>,
    tol: Tolerances,
) -> OgeomResult<Containment> {
    if model.kind_of(face)? != ShapeType::Face {
        ogeom_bail!(Construction, "expected a face");
    }
    let Some(node) = model.node(face) else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    let NodeData::Face(data) = node.data() else {
        ogeom_bail!(Construction, "face node holds no face data");
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };

    // Into the surface's own frame first: the trimming lives in parameter
    // space, and the face may be placed anywhere.
    let placement = face.transform(model.datums())?;
    let local = placement.inverse()?.apply(point);

    // A grid dense enough to bracket a foot point on a surface that folds:
    // too coarse and Newton starts in the wrong basin and converges on a far
    // side of a cylinder.
    let projection = project_on_surface(surface, local, 32, tol)?;
    let reach = tol.confusion().max(data.tolerance.get());
    if projection.distance > reach {
        return Ok(Containment::Out);
    }

    let (u, v) = projection.parameters;
    let mut deflection = requested.unwrap_or_else(|| Deflection::for_tolerances(tol));
    let mut asked_edges = false;
    loop {
        ogeom_core::progress::checkpoint()?;
        let rings = if requested.is_some() {
            // A plane with many holes need only draw the nearby ones.
            Rings::of_kept(model, face, surface, deflection, tol)?
        } else {
            match ogeom_mesh::face_boundary_in_chart_held(model, face, deflection, tol)? {
                Ok(rings) => std::sync::Arc::new(Rings::All(rings, Periods::of(surface, tol))),
                Err(shortfall) => ogeom_bail!(
                    Construction,
                    "the face trim did not meet the chord needed to classify a contact: {}",
                    ogeom_mesh::shortfall_reason(shortfall)
                ),
            }
        };
        let at = rings.place(surface, Point2::new(u, v), tol);
        // A point between a chord and its arc is undecided at this
        // resolution. Only a point outside that band has a definite side.
        let band = parametric_band(surface, (u, v), reach + deflection.chord, tol);
        if !rings.within(model, face, deflection, at, band, tol)? {
            return Ok(if rings.inside(model, face, deflection, at, tol)? {
                Containment::In
            } else {
                Containment::Out
            });
        }
        if requested.is_some() || deflection.chord <= tol.intersection() {
            return Ok(Containment::On);
        }
        // Finer chords never settle a point on the trim itself: it stays in
        // the band down to the last chord, however many points that draws.
        if !asked_edges && on_an_edge(model, face, data.surface, surface, local, reach, tol)? {
            return Ok(Containment::On);
        }
        asked_edges = true;
        // Sixteen times less sag takes about four times as many chords
        // on an arc. Keep a hard ceiling and refuse an unmet deflection.
        deflection.chord = (deflection.chord / 16.0).max(tol.intersection());
        deflection.max_segments = (4 * deflection.max_segments).min(1 << 20);
    }
}

/// Whether `local`, a point in the frame of `surface`, lies within `reach`
/// of an edge of `face`, each read where its pcurve lifts onto the surface.
///
/// The curves themselves are asked, not chords drawn along them. `false`
/// settles nothing: a foot between two dips of the distance closer together
/// than the samples is missed.
fn on_an_edge(
    model: &Model,
    face: &Shape,
    id: ogeom_topo::SurfaceId,
    surface: &ogeom_geom::SurfaceGeometry,
    local: Point,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_topo::EdgeRepr;
    for edge in ogeom_topo::explore_unique(model, face, ShapeType::Edge)? {
        // One edge can bound a surface at more than one placement: only the
        // pcurve this occurrence is drawn from is this face's trim.
        let Some(repr) = model
            .node(&edge)
            .and_then(|n| n.data().as_edge())
            .and_then(|data| data.pcurve_for(id, edge.location()))
        else {
            continue;
        };
        let (sides, range) = match repr {
            EdgeRepr::PCurve { curve, range, .. } => ([Some(*curve), None], *range),
            EdgeRepr::Seam {
                forward,
                reversed,
                range,
                ..
            } => ([Some(*forward), Some(*reversed)], *range),
            _ => continue,
        };
        for pcurve in sides.into_iter().flatten() {
            if let Some(pcurve) = model.geometry().pcurve(pcurve)
                && lifted_curve_reaches(pcurve, range, surface, local, reach, tol)
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether `pcurve` over `range`, lifted onto `surface`, passes within
/// `reach` of `p`: read at its ends and samples, and at each foot of `p`
/// between two of them, where the way to `p` is square to the curve.
fn lifted_curve_reaches(
    pcurve: &ogeom_geom::PlanarCurve,
    range: (f64, f64),
    surface: &ogeom_geom::SurfaceGeometry,
    p: Point,
    reach: f64,
    tol: Tolerances,
) -> bool {
    use ogeom_geom::{Curve2d as _, Surface as _};
    const SAMPLES: u32 = 64;
    let off = |t: f64| -> Option<Vector> {
        let q = pcurve.point_at(t, tol).ok()?;
        Some(surface.point_at(q.x, q.y, tol).ok()? - p)
    };
    let reaches = |t: f64| off(t).is_some_and(|d| d.magnitude() <= reach);
    // Half the slope of the squared distance, NaN where the curve cannot be
    // read. Its zero places a foot to rounding, where the least distance
    // itself would only place it to the square root of that.
    let slope = |t: f64| -> f64 {
        let read = || {
            let (q, along) = (pcurve.point_at(t, tol).ok()?, pcurve.d1_at(t, tol).ok()?);
            let (du, dv) = surface.d1_at(q.x, q.y, tol).ok()?;
            Some(off(t)?.dot(du * along.x + dv * along.y))
        };
        read().unwrap_or(f64::NAN)
    };
    let criteria = ogeom_math::solve::Criteria {
        residual: 0.0,
        step: f64::EPSILON * range.0.abs().max(range.1.abs()),
        max_iterations: 100,
    };
    let at = |i: u32| {
        if i == SAMPLES {
            range.1
        } else {
            (range.1 - range.0).mul_add(f64::from(i) / f64::from(SAMPLES), range.0)
        }
    };
    let mut before = (at(0), slope(at(0)));
    if reaches(before.0) {
        return true;
    }
    for i in 1..=SAMPLES {
        let here = (at(i), slope(at(i)));
        if reaches(here.0) {
            return true;
        }
        if before.1 < 0.0
            && here.1 > 0.0
            && ogeom_math::solve::brent(slope, before.0, here.0, criteria)
                .is_ok_and(|foot| reaches(foot.value))
        {
            return true;
        }
        before = here;
    }
    false
}

/// A face's trim drawn once, for asking where many chart points of it fall,
/// as [`classify_on_face`] places a point it has projected.
pub struct FaceTrim<'m> {
    face: &'m Shape,
    surface: &'m ogeom_geom::SurfaceGeometry,
    rings: std::sync::Arc<Rings>,
    deflection: Deflection,
    /// Where the trim is one ring lying along the sides of its chart box
    /// (a ball's or a whole drum side's window), that box.
    window: Option<ChartWindow>,
}

/// A trim whose only ring lies along the four sides of its chart box,
/// each of its points and each of its segments within `slack` of a side,
/// with the box's middle inside it.
#[derive(Debug, Clone, Copy)]
struct ChartWindow {
    low: Point2,
    high: Point2,
    slack: f64,
}

impl ChartWindow {
    /// The window of `rings`, where they are one ring along their box's
    /// sides to a billionth of the box's reach from the origin.
    fn of(rings: &[Vec<Point2>]) -> Option<Self> {
        let [ring] = rings else {
            return None;
        };
        if ring.len() < 4 {
            return None;
        }
        let (mut low, mut high) = (ring[0], ring[0]);
        for q in ring {
            low = Point2::new(low.x.min(q.x), low.y.min(q.y));
            high = Point2::new(high.x.max(q.x), high.y.max(q.y));
        }
        let reach = low
            .x
            .abs()
            .max(low.y.abs())
            .max(high.x.abs())
            .max(high.y.abs());
        let slack = 1e-9 * (1.0 + reach);
        if !(reach.is_finite() && high.x - low.x > 4.0 * slack && high.y - low.y > 4.0 * slack) {
            return None;
        }
        // Each segment along one side: both its ends within the slack of
        // that side, so every point of it is too.
        let sides = |q: Point2| {
            [
                (q.x - low.x).abs() <= slack,
                (q.x - high.x).abs() <= slack,
                (q.y - low.y).abs() <= slack,
                (q.y - high.y).abs() <= slack,
            ]
        };
        let along = (0..ring.len()).all(|i| {
            let (a, b) = (sides(ring[i]), sides(ring[(i + 1) % ring.len()]));
            (0..4).any(|k| a[k] && b[k])
        });
        let middle = Point2::new(f64::midpoint(low.x, high.x), f64::midpoint(low.y, high.y));
        (along && inside_boundary(rings, middle)).then_some(Self { low, high, slack })
    }

    /// Whether the chart point `p`, carried into the box's period, stands
    /// farther than the slack inside every side of the box.
    ///
    /// Every point of the ring lies within the slack of a side, so such a
    /// point is joined to the box's middle by a segment that meets no ring:
    /// inside the trim, as the middle is.
    fn clear_of_sides(&self, p: Point2) -> bool {
        let du = (p.x - self.low.x).min(self.high.x - p.x) - self.slack;
        let dv = (p.y - self.low.y).min(self.high.y - p.y) - self.slack;
        du > 0.0 && dv > 0.0
    }

    /// Whether the chart point `p`, carried into the box's period, is
    /// inside the trim and farther than `band` from its ring, as the
    /// rings would say.
    ///
    /// Inside as [`clear_of_sides`](Self::clear_of_sides) has it. Its
    /// distance to the ring, in the band's scaled chart, is at least its
    /// distance in from the nearest side less the slack, scaled; held
    /// clear of the band's reach by a margin for rounding, so a point the
    /// ring's own segments would put on the band's edge is left to them.
    fn clearly_inside(&self, p: Point2, band: ChartBand) -> bool {
        let du = (p.x - self.low.x).min(self.high.x - p.x) - self.slack;
        let dv = (p.y - self.low.y).min(self.high.y - p.y) - self.slack;
        let clear = band.reach.mul_add(1.0 + 1e-9, 1e-300);
        du > 0.0 && dv > 0.0 && du * band.su > clear && dv * band.sv > clear
    }
}

impl core::fmt::Debug for FaceTrim<'_> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("FaceTrim")
            .field("face", self.face)
            .field("deflection", &self.deflection)
            .finish_non_exhaustive()
    }
}

impl<'m> FaceTrim<'m> {
    /// The trim of `face`, its rings drawn at `deflection`.
    ///
    /// # Errors
    ///
    /// As [`classify_on_face`].
    pub fn of(
        model: &'m Model,
        face: &'m Shape,
        deflection: Deflection,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        deflection.validate()?;
        let deflection = lengths_unread(deflection);
        let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
            ogeom_bail!(Construction, "expected a face");
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            ogeom_bail!(Dangling, "face refers to a surface not in this model");
        };
        let rings = Rings::of_kept(model, face, surface, deflection, tol)?;
        Ok(Self::from_rings(face, surface, deflection, rings))
    }

    fn from_rings(
        face: &'m Shape,
        surface: &'m ogeom_geom::SurfaceGeometry,
        deflection: Deflection,
        rings: std::sync::Arc<Rings>,
    ) -> Self {
        let window = match &*rings {
            Rings::All(all, _) => ChartWindow::of(all),
            Rings::Open { .. } => None,
        };
        Self {
            face,
            surface,
            rings,
            deflection,
            window,
        }
    }

    /// Where the chart point `at` falls: [`Containment::On`] within `reach`
    /// in space of the trim, plus the sag of the rings' chords.
    ///
    /// The answer is about the chart point, in any of its period copies.
    /// Where the surface passes through the same point of space at a second
    /// chart place (a whole circle revolved about an axis through its
    /// centre covers its surface twice), the place the face does not cover
    /// is [`Containment::Out`] although the other is not: the two have
    /// opposite normals. [`holds_in_space`](Self::holds_in_space) asks about
    /// the point of space instead.
    ///
    /// # Errors
    ///
    /// As [`classify_on_face`].
    pub fn holds(
        &self,
        model: &Model,
        at: (f64, f64),
        reach: f64,
        tol: Tolerances,
    ) -> OgeomResult<Containment> {
        if self.inside_window(at, reach, tol).is_some() {
            return Ok(Containment::In);
        }
        let folded = self.rings.fold(Point2::new(at.0, at.1));
        self.holds_folded(model, folded, reach, tol)
    }

    /// Where the point of the surface at the chart point `at` falls, read
    /// in space as [`classify_on_face`] reads a point it has projected,
    /// and the chart place the answer is at.
    ///
    /// As [`holds`](Self::holds), except that where the surface passes
    /// through the same point at a second chart place (a whole circle
    /// revolved covers its surface twice, so a projection's foot may land
    /// on either), both places are asked and the one the face holds
    /// answers: `In` before `On` before `Out`. The chart place returned is
    /// that one, carried into the period the rings are drawn in; its normal
    /// is the face's own.
    ///
    /// # Errors
    ///
    /// As [`classify_on_face`].
    pub fn holds_in_space(
        &self,
        model: &Model,
        at: (f64, f64),
        reach: f64,
        tol: Tolerances,
    ) -> OgeomResult<(Containment, (f64, f64))> {
        // In at the first place is the answer whatever the twin says.
        if let Some(inside) = self.inside_window(at, reach, tol) {
            return Ok((Containment::In, (inside.x, inside.y)));
        }
        let folded = self.rings.fold(Point2::new(at.0, at.1));
        let first = self.holds_folded(model, folded, reach, tol)?;
        if first == Containment::In {
            return Ok((first, (folded.x, folded.y)));
        }
        let Some(twin) = (match &*self.rings {
            Rings::All(..) => revolution_twin(self.surface, Point2::new(at.0, at.1), tol),
            Rings::Open { .. } => None,
        }) else {
            return Ok((first, (folded.x, folded.y)));
        };
        let twin = self.rings.fold(twin);
        let second = self.holds_folded(model, twin, reach, tol)?;
        let rank = |c: Containment| match c {
            Containment::In => 0,
            Containment::On => 1,
            Containment::Out => 2,
        };
        Ok(if rank(second) < rank(first) {
            (second, (twin.x, twin.y))
        } else {
            (first, (folded.x, folded.y))
        })
    }

    /// The chart place [`holds_in_space`](Self::holds_in_space) answers
    /// with for the chart point `at`, found from the trim's chart box
    /// alone, without reading the surface.
    ///
    /// `Some` where the trim is that box's sides, the surface passes
    /// through no point of space at two chart places, and `at`, carried
    /// into the box, stands inside it farther than the box's slack from
    /// every side. Such a point is inside the ring, as the box's middle is,
    /// so `holds_in_space` finds it `In` or `On` at that place and has no
    /// second place to ask: the place is the answer either way, and only
    /// which of the two the point is needs the surface's tangents there.
    #[must_use]
    pub fn place_in_box(&self, at: (f64, f64)) -> Option<(f64, f64)> {
        let window = self.window.as_ref()?;
        if matches!(self.surface, ogeom_geom::SurfaceGeometry::Revolution(_)) {
            return None;
        }
        let folded = self
            .rings
            .periods()
            .fold(Point2::new(at.0, at.1), window.low, window.high);
        window
            .clear_of_sides(folded)
            .then_some((folded.x, folded.y))
    }

    /// The chart point `at` carried into the trim's chart box, where the
    /// trim is that box's sides and the point stands inside the ring and
    /// clear of its band: `In`, answered from the box alone.
    ///
    /// The box is the rings' extent, so the point folds there as
    /// [`fold_toward_rings`] folds it, and inside the ring it stays: the
    /// same chart place, which [`holds_folded`](Self::holds_folded) would
    /// find `In`. `None` sends the point to the full test.
    fn inside_window(&self, at: (f64, f64), reach: f64, tol: Tolerances) -> Option<Point2> {
        let window = self.window.as_ref()?;
        let folded = self
            .rings
            .periods()
            .fold(Point2::new(at.0, at.1), window.low, window.high);
        let band = parametric_band(
            self.surface,
            (folded.x, folded.y),
            reach + self.deflection.chord,
            tol,
        );
        window.clearly_inside(folded, band).then_some(folded)
    }

    /// Where the chart point `at`, already carried into the rings' period,
    /// falls.
    fn holds_folded(
        &self,
        model: &Model,
        at: Point2,
        reach: f64,
        tol: Tolerances,
    ) -> OgeomResult<Containment> {
        let band = parametric_band(
            self.surface,
            (at.x, at.y),
            reach + self.deflection.chord,
            tol,
        );
        if self
            .rings
            .within(model, self.face, self.deflection, at, band, tol)?
        {
            return Ok(Containment::On);
        }
        Ok(
            if self
                .rings
                .inside(model, self.face, self.deflection, at, tol)?
            {
                Containment::In
            } else {
                Containment::Out
            },
        )
    }
}

/// Where a point sits relative to a closed shell or solid.
///
/// Ray casting against the tessellation: a ray from the point crosses the
/// boundary an odd number of times if and only if it started inside. Where
/// every ray meets an edge or a vertex, the point's winding number against
/// the tessellation answers instead, where it is within a hundredth of zero
/// or one.
///
/// # Errors
///
/// As [`triangulate()`], plus
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the boundary is
/// not closed (an open shell has no inside), and
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if every ray tried hit an
/// edge or a vertex, where the crossing count is ambiguous, and the winding
/// number reads neither zero nor one.
pub fn classify_in_solid(
    model: &Model,
    solid: &Shape,
    point: Point,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Containment> {
    SolidMesh::of(model, solid, deflection, tol)?.holds(point, tol)
}

/// A solid's boundary meshed once, to classify many points against.
///
/// [`classify_in_solid`] triangulates the whole solid for every point it is
/// asked about; a caller stepping a probe along a ray (a fillet feeling for
/// where its ball runs out of material) asks dozens of times about one
/// solid, and pays for dozens of meshes. This keeps the one.
#[derive(Debug, Clone)]
pub struct SolidMesh {
    triangles: Vec<[Point; 3]>,
    bound: ogeom_math::Aabb,
    reach: f64,
}

impl SolidMesh {
    /// Mesh `solid` at `deflection`, its length controls left unread as
    /// [`classify_on_face`] leaves them.
    ///
    /// # Errors
    ///
    /// As [`classify_in_solid`].
    pub fn of(
        model: &Model,
        solid: &Shape,
        deflection: Deflection,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        deflection.validate()?;
        let deflection = lengths_unread(deflection);
        let mesh = triangulate(model, solid, deflection, tol)?;
        if mesh.is_empty() || !mesh.is_closed() {
            ogeom_bail!(
                Construction,
                "the boundary is not closed, so there is no inside to be in"
            );
        }
        let triangles: Vec<[Point; 3]> = mesh
            .triangles
            .iter()
            .map(|t| t.map(|i| mesh.positions[i as usize]))
            .collect();
        let bound = ogeom_math::Aabb::of_points(&mesh.positions);
        Ok(Self {
            triangles,
            bound,
            reach: tol.confusion() + deflection.chord,
        })
    }

    /// Where `point` stands against the meshed boundary.
    ///
    /// # Errors
    ///
    /// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if every ray
    /// tried hit an edge or a vertex, where the crossing count is ambiguous,
    /// and the winding number reads neither zero nor one.
    pub fn holds(&self, point: Point, tol: Tolerances) -> OgeomResult<Containment> {
        // Outside the mesh's box by more than the boundary band, nothing is
        // near enough to be on it and no ray can cross it.
        if !self.bound.expanded(self.reach).contains(point) {
            return Ok(Containment::Out);
        }
        // On the boundary beats either side, and is decided in space rather
        // than along a ray: a point sitting on a face is on the boundary from
        // every direction, and no crossing count says so.
        for t in &self.triangles {
            if distance_to_triangle(point, *t) <= self.reach {
                return Ok(Containment::On);
            }
        }
        // A ray that grazes an edge or passes through a vertex is counted
        // once by one triangle and twice by its neighbour, or not at all.
        // Rather than patch the count, notice the near-miss and cast again
        // somewhere else.
        for direction in RAY_DIRECTIONS {
            let ray = Direction::new(Vector::new(direction[0], direction[1], direction[2]), tol)?;
            if let Some(crossings) = count_crossings(&self.triangles, point, ray, tol) {
                return Ok(if crossings % 2 == 1 {
                    Containment::In
                } else {
                    Containment::Out
                });
            }
        }
        // No ray counts, but the point stands off every triangle, and its
        // winding number against the closed mesh is an integer whatever the
        // rays met.
        if let Some(read) =
            crate::winding::reading(crate::winding::winding_number(point, self.triangles.iter()))
        {
            return Ok(read);
        }
        ogeom_bail!(
            NotDone,
            "every ray tried met an edge or a vertex, where the crossing count is \
             ambiguous, and the winding number is not near zero or one"
        )
    }
}

/// Where a point sits relative to a closed shell or solid, decided against
/// the true surfaces.
///
/// Rays are cast against each face's actual geometry through the
/// curve/surface intersector, so the band where the answer is *On* rather
/// than a side is the tolerance, not the deflection. A
/// point a micron off a sphere's wall classifies as the side it is on;
/// [`classify_in_solid`] at any practical deflection could only say *On*.
///
/// The crossing-parity argument is the same as the tessellated one, and so is
/// the discipline about degenerate hits. A ray that grazes a surface
/// tangentially, meets a face too near its boundary to be sure which side of
/// the trim it crossed, lies *in* a face's surface, or passes through a
/// pole or an apex, is not patched into a count; the ray is abandoned and
/// the next direction tried. Six directions, deterministic, none axis-aligned.
/// A crossing is near a trim within the chord the trims are drawn at: ten
/// thousand confusion distances, or on a solid under a tenth of a
/// millimetre across in its faces' own frames, a hundredth of that extent,
/// never under ten confusion distances or the loosest tolerance an edge or
/// vertex of the solid states.
/// Where all six are abandoned, the point's winding number against the
/// faces' meshes answers, where the point stands clear of the band between
/// each face and its mesh and the number is within a hundredth of zero or
/// one.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the shape is
/// not a solid or a shell, or its boundary is not closed;
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if every ray met a
/// degeneracy and the winding number could not be read: the point stands
/// within a curved face's mesh band at the finest chord tried, or the
/// boundary does not wind zero or one times about it.
pub fn classify_in_solid_exact(
    model: &Model,
    solid: &Shape,
    point: Point,
    tol: Tolerances,
) -> OgeomResult<Containment> {
    SolidBoundary::at_its_size(
        model,
        |chord| SolidBoundary::of_kept(model, solid, chord, false, tol),
        tol,
    )?
    .holds(model, point, tol)
}

/// The ring chord [`classify_in_solid_exact`] prepares a boundary at on a
/// solid a tenth of a millimetre across or more: ten thousand confusion
/// distances. A smaller solid is read at [`Prepared::sized_chord`].
pub(crate) fn exact_ring_chord(tol: Tolerances) -> f64 {
    tol.confusion() * 1e4
}

/// [`classify_in_solid_exact`] with the boundary band under the caller's
/// control.
///
/// The band is the ring polylines' chord tolerance, and with it the width of
/// the region that answers `On`. The default is generous (a boolean wants a
/// piece near a boundary called On and resolved against its partner), but a
/// caller that got On *without* a partner to resolve against needs to ask
/// again at a width where proximity stops impersonating coincidence.
///
/// # Errors
///
/// As [`classify_in_solid_exact`].
pub fn classify_in_solid_exact_banded(
    model: &Model,
    solid: &Shape,
    point: Point,
    ring_chord: f64,
    tol: Tolerances,
) -> OgeomResult<Containment> {
    SolidBoundary::of_kept(model, solid, ring_chord, false, tol)?.holds(model, point, tol)
}

/// What is drawn of a face the first time it is asked for, and kept: an
/// answer, or the refusal that drawing it met.
///
/// A prepared boundary is kept in its model, past the operation that first
/// asked it, so what was drawn while that operation was being cancelled is
/// not kept: the next to ask draws it. Two that ask at once draw it once.
#[derive(Debug)]
struct Drawn<T> {
    kept: std::sync::OnceLock<OgeomResult<T>>,
    drawing: std::sync::Mutex<()>,
}

impl<T> Default for Drawn<T> {
    fn default() -> Self {
        Self {
            kept: std::sync::OnceLock::new(),
            drawing: std::sync::Mutex::new(()),
        }
    }
}

impl<T> Drawn<T> {
    /// What is kept, or what `draw` gives, kept unless the active watch is
    /// cancelled by the time it is drawn.
    ///
    /// # Errors
    ///
    /// As `draw` reports, and
    /// [`OgeomError::Cancelled`](ogeom_core::OgeomError::Cancelled) where
    /// the watch was cancelled while it drew.
    fn get_or_draw(&self, draw: impl FnOnce() -> OgeomResult<T>) -> OgeomResult<&T> {
        let kept = if let Some(kept) = self.kept.get() {
            kept
        } else {
            let _drawing = self
                .drawing
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            // Another thread may have drawn it while this one waited.
            if let Some(kept) = self.kept.get() {
                kept
            } else {
                let drawn = draw();
                ogeom_core::progress::checkpoint()?;
                self.kept.get_or_init(|| drawn)
            }
        };
        kept.as_ref().map_err(Clone::clone)
    }
}

/// One face of a prepared boundary, with everything about it that does not
/// depend on the point being classified.
#[derive(Debug)]
struct PreparedFace {
    /// The surface, and the placement's inverse for carrying a point into
    /// the surface's frame, read the first time a point or a ray comes near
    /// the face.
    placed: std::sync::OnceLock<OgeomResult<(ogeom_geom::SurfaceGeometry, ogeom_math::Transform)>>,
    /// The face itself, for drawing its rings when first asked.
    face: Shape,
    /// The trimming rings, polylined at the boundary's stated chord, drawn
    /// the first time a point or a ray comes near the face: a boolean asks
    /// about a few faces of a large solid, and drawing every face's rings
    /// up front cost more than all its questions.
    rings: Drawn<Rings>,
    /// The rings drawn ten times finer, for a ray that meets the face
    /// near its trim (see [`PreparedFace::fine_rings`]).
    fine_rings: Drawn<Rings>,
    /// The face's surface in the model's store, under which rays cast
    /// against it are kept.
    surface: ogeom_topo::SurfaceId,
    /// Where the face can be, padded past anything its bound could miss: a
    /// point outside is not on it, and a ray missing it does not cross it.
    bound: Aabb,
    /// The face's own box, that `bound` pads.
    own: Aabb,
    /// The box the model keeps for the face, or the one found from its
    /// geometry, before any allowance for a mesh's chord: a measure of the
    /// face's size, which may fall short of where the face can be.
    drawn: Aabb,
    /// How far off the surface a point still lies on the face: the face's
    /// own tolerance, never under the confusion distance.
    reach: f64,
    /// The widest tolerance among the face's edges and vertices, read the
    /// first time a ray meets the face (see [`PreparedFace::rim`]).
    rim: std::sync::OnceLock<OgeomResult<f64>>,
    /// A spline surface's span boxes as projection seeds, built the first
    /// time a point comes near the face; `None` inside for any other
    /// surface, or a spline without them.
    seeds: std::sync::OnceLock<Option<ogeom_geom::SurfaceSeeds>>,
    /// The middles of the face's own mesh at the rings' deflection, in
    /// space and in the chart, in triangle order: drawn the first time a
    /// point off every face asks for a face's point near it. Empty where
    /// the face draws nothing or its mesh holds no parameters.
    middles: Drawn<(Deflection, Tolerances, Vec<Middle>)>,
}

/// A triangle's middle, in space and in the face's chart.
type Middle = (Point, (f64, f64));

/// The seed samples a point asking a face projects with.
const PROJECTION_SAMPLES: usize = 32;

/// How many bands from a curved face's trim a ray's hit is read again
/// against the rings drawn finer.
const NEAR_TRIM: f64 = 50.0;

/// A face's trimming rings at one chord.
#[derive(Debug)]
enum Rings {
    /// Every ring, drawn together, and the periods the walk may have
    /// carried them by.
    All(Vec<Vec<Point2>>, Periods),
    /// A plane's outer ring, and its holes each drawn the first time a
    /// point comes near it: a face with hundreds of holes is asked about
    /// near a few.
    Open {
        outer: Vec<Point2>,
        holes: Vec<Hole>,
    },
}

/// A hole of a plane face, its ring drawn when first needed.
#[derive(Debug)]
struct Hole {
    wire: Shape,
    /// A chart box holding every point its ring can have.
    low: Point2,
    high: Point2,
    ring: Drawn<Option<Vec<Point2>>>,
}

impl Hole {
    fn ring(
        &self,
        model: &Model,
        face: &Shape,
        deflection: Deflection,
        tol: Tolerances,
    ) -> OgeomResult<Option<&[Point2]>> {
        let ring = self.ring.get_or_draw(|| {
            under_raised_ceiling(deflection, |d| {
                open_chart_ring_held(model, face, &self.wire, false, d, tol)
            })
        })?;
        Ok(ring.as_deref())
    }

    /// How far `p` stands from the box, nothing inside it.
    fn box_distance(&self, p: Point2) -> f64 {
        let dx = (self.low.x - p.x).max(p.x - self.high.x).max(0.0);
        let dy = (self.low.y - p.y).max(p.y - self.high.y).max(0.0);
        dx.hypot(dy)
    }
}

/// A face's rings kept in the model, with what they were drawn at.
struct KeptRings {
    deflection: Deflection,
    tol: Tolerances,
    rings: std::sync::Arc<Rings>,
}

impl Rings {
    /// [`Rings::of`], kept in the model: a face asked about at many points
    /// one after another is drawn once for all of them.
    fn of_kept(
        model: &Model,
        face: &Shape,
        surface: &ogeom_geom::SurfaceGeometry,
        deflection: Deflection,
        tol: Tolerances,
    ) -> OgeomResult<std::sync::Arc<Self>> {
        let kept = model.kept_read(
            face,
            |k: &KeptRings| k.deflection == deflection && k.tol == tol,
            || {
                let rings = Self::of(model, face, surface, deflection, tol)?;
                let rings = std::sync::Arc::new(rings);
                Ok((
                    KeptRings {
                        deflection,
                        tol,
                        rings,
                    },
                    true,
                ))
            },
        )?;
        Ok(std::sync::Arc::clone(&kept.rings))
    }

    /// A face's rings as [`face_boundary_in_chart_met`](ogeom_mesh::face_boundary_in_chart_met) draws them: a plane's with
    /// several wires one wire at a time, where each hole's box can be read
    /// from its pcurves and is smaller than the outer ring, so the outer
    /// ring is the largest, as drawing all of them would find.
    fn of(
        model: &Model,
        face: &Shape,
        surface: &ogeom_geom::SurfaceGeometry,
        deflection: Deflection,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let all = || {
            under_raised_ceiling(deflection, |d| {
                ogeom_mesh::face_boundary_in_chart_held(model, face, d, tol)
            })
            .map(|rings| Rings::All(rings, Periods::of(surface, tol)))
        };
        let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
            return all();
        };
        // Stored order, the outer wire first: the walk of a reversed face
        // lists its holes first.
        let wires = model.children_of(face)?;
        if !matches!(surface, ogeom_geom::SurfaceGeometry::Plane(_)) || wires.len() < 2 {
            return all();
        }
        let Some(outer) = under_raised_ceiling(deflection, |d| {
            open_chart_ring_held(model, face, &wires[0], true, d, tol)
        })?
        else {
            return all();
        };
        // About the ring's first point: the plane's origin may stand far
        // off, where the sum is a difference of huge products.
        let mut area = 0.0;
        if let Some(&anchor) = outer.first() {
            for i in 0..outer.len() {
                area += (outer[i] - anchor).cross(outer[(i + 1) % outer.len()] - anchor);
            }
        }
        let area = area.abs() * 0.5;
        let mut holes = Vec::with_capacity(wires.len() - 1);
        for wire in &wires[1..] {
            let Some((low, high)) = chart_box(model, data.surface, wire, tol) else {
                return all();
            };
            if (high.x - low.x) * (high.y - low.y) >= area {
                return all();
            }
            holes.push(Hole {
                wire: wire.clone(),
                low,
                high,
                ring: Drawn::default(),
            });
        }
        Ok(Rings::Open { outer, holes })
    }

    /// The periods the rings may stand over by: none on a plane.
    const fn periods(&self) -> Periods {
        match self {
            Rings::All(_, periods) => *periods,
            Rings::Open { .. } => Periods::NONE,
        }
    }

    /// [`fold_toward_rings`]: on a plane the point stands where it is.
    fn fold(&self, at: Point2) -> Point2 {
        match self {
            Rings::All(rings, periods) => fold_toward_rings(*periods, rings, at),
            Rings::Open { .. } => at,
        }
    }

    /// [`place_on_rings`]: on a plane the point stands where it is.
    fn place(&self, surface: &ogeom_geom::SurfaceGeometry, at: Point2, tol: Tolerances) -> Point2 {
        match self {
            Rings::All(rings, periods) => place_on_rings(surface, *periods, rings, at, tol),
            Rings::Open { .. } => at,
        }
    }

    /// Whether `at` lies within `band` of a ring.
    fn within(
        &self,
        model: &Model,
        face: &Shape,
        deflection: Deflection,
        at: Point2,
        band: ChartBand,
        tol: Tolerances,
    ) -> OgeomResult<bool> {
        match self {
            Rings::All(rings, _) => Ok(band.meets_rings(rings, at)),
            Rings::Open { outer, holes } => {
                if band.meets_ring(outer, at) {
                    return Ok(true);
                }
                for hole in holes {
                    if hole.box_distance(at) <= band.radius()
                        && let Some(ring) = hole.ring(model, face, deflection, tol)?
                        && band.meets_ring(ring, at)
                    {
                        return Ok(true);
                    }
                }
                Ok(false)
            }
        }
    }

    /// Whether `at` lies inside the rings, by the even-odd count.
    fn inside(
        &self,
        model: &Model,
        face: &Shape,
        deflection: Deflection,
        at: Point2,
        tol: Tolerances,
    ) -> OgeomResult<bool> {
        match self {
            Rings::All(rings, _) => Ok(inside_boundary(rings, at)),
            Rings::Open { outer, holes } => {
                let mut inside = inside_boundary(core::slice::from_ref(outer), at);
                for hole in holes {
                    if hole.box_distance(at) <= 0.0
                        && let Some(ring) = hole.ring(model, face, deflection, tol)?
                        && inside_boundary(&[ring.to_vec()], at)
                    {
                        inside = !inside;
                    }
                }
                Ok(inside)
            }
        }
    }
}

/// `draw` at `deflection`, drawn again under four times the segment
/// ceiling each time the ceiling stopped it short of the chord, up to 2^20
/// segments, and refused by name where anything else stopped it.
///
/// The chord is the band classification reads, so it stays as asked: a
/// tight chord on a wide arc needs more segments than a mesh's ceiling,
/// and a ring stopped short of it would put a point between the ring and
/// the arc on the wrong side. A ring stopped by the length floor, or by a
/// span no bound holds, is drawn the same under any ceiling.
fn under_raised_ceiling<T>(
    deflection: Deflection,
    draw: impl Fn(Deflection) -> OgeomResult<Result<T, RingShortfall>>,
) -> OgeomResult<T> {
    let mut deflection = deflection;
    loop {
        // An edge's own subdivision refuses as not done where the ceiling
        // stops it before its ring is drawn.
        match draw(deflection) {
            Ok(Ok(drawn)) => return Ok(drawn),
            Ok(Err(RingShortfall::Ceiling)) | Err(ogeom_core::OgeomError::NotDone(_))
                if deflection.max_segments < 1 << 20 =>
            {
                deflection.max_segments = (4 * deflection.max_segments.max(1)).min(1 << 20);
            }
            Err(e) => return Err(e),
            Ok(Err(shortfall)) => ogeom_bail!(
                NotDone,
                "the face trim did not keep within the chord in its chart: {}",
                ogeom_mesh::shortfall_reason(shortfall)
            ),
        }
    }
}

/// A chart box holding every point a wire's pcurves on `surface` reach,
/// for lines and circles; `None` for a wire with another kind of pcurve.
fn chart_box(
    model: &Model,
    surface: ogeom_topo::SurfaceId,
    wire: &Shape,
    tol: Tolerances,
) -> Option<(Point2, Point2)> {
    use ogeom_geom::Curve2d as _;
    use ogeom_geom::PlanarCurve;
    let mut low = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut high = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut take = |p: Point2, rx: f64, ry: f64| {
        low = Point2::new(low.x.min(p.x - rx), low.y.min(p.y - ry));
        high = Point2::new(high.x.max(p.x + rx), high.y.max(p.y + ry));
    };
    // How far a ring's ends may be moved onto the vertices they belong to:
    // a vertex lies within its tolerance of its edge's end, and the edge
    // within its own of its pcurve.
    let mut loose = tol.confusion();
    for edge in model.ordered_children_of(wire).ok()? {
        let data = model.node(&edge)?.data().as_edge()?;
        loose = loose.max(data.tolerance.get());
        for vertex in model.children_of(&edge).ok()? {
            if let Some(v) = model.node(&vertex).and_then(|n| n.data().as_vertex()) {
                loose = loose.max(v.tolerance.get());
            }
        }
        let ogeom_topo::EdgeRepr::PCurve { curve, range, .. } =
            data.pcurve_for(surface, edge.location())?
        else {
            return None;
        };
        match model.geometry().pcurve(*curve)? {
            line @ PlanarCurve::Line(_) => {
                take(line.point_at(range.0, tol).ok()?, 0.0, 0.0);
                take(line.point_at(range.1, tol).ok()?, 0.0, 0.0);
            }
            PlanarCurve::Circle(arc) => {
                let circle = arc.circle();
                let (x, y) = (circle.frame().x().vector(), circle.frame().y().vector());
                let r = circle.radius();
                take(
                    circle.centre(),
                    r * (x.x.abs() + y.x.abs()),
                    r * (x.y.abs() + y.y.abs()),
                );
            }
            _ => return None,
        }
    }
    if !(low.x.is_finite() && low.y.is_finite() && high.x.is_finite() && high.y.is_finite()) {
        return None;
    }
    // Those moves twice over, and rounding in the points drawn and in a
    // line's points just past its ends.
    let slack = loose.mul_add(
        4.0,
        1e-9 * (1.0
            + low
                .x
                .abs()
                .max(low.y.abs())
                .max(high.x.abs())
                .max(high.y.abs())),
    );
    Some((
        Point2::new(low.x - slack, low.y - slack),
        Point2::new(high.x + slack, high.y + slack),
    ))
}

impl PreparedFace {
    /// The face's surface and its placement's inverse, read once.
    fn placed(
        &self,
        model: &Model,
    ) -> OgeomResult<&(ogeom_geom::SurfaceGeometry, ogeom_math::Transform)> {
        let read = || -> OgeomResult<(ogeom_geom::SurfaceGeometry, ogeom_math::Transform)> {
            let Some(NodeData::Face(data)) = model.node(&self.face).map(|n| n.data()) else {
                ogeom_bail!(Dangling, "face is not in this model");
            };
            let Some(surface) = model.geometry().surface(data.surface) else {
                ogeom_bail!(Dangling, "face refers to a surface not in this model");
            };
            let inverse = self.face.transform(model.datums())?.inverse()?;
            Ok((surface.clone(), inverse))
        };
        match self.placed.get_or_init(read) {
            Ok(placed) => Ok(placed),
            Err(e) => Err(e.clone()),
        }
    }

    /// The middles of the face's own mesh at `deflection`, drawn once:
    /// each triangle's in space and in the chart, in triangle order, none
    /// where the face draws nothing or its mesh holds no parameters. A
    /// boundary asks at one deflection and tolerance, the ones its rings
    /// are drawn to; the first asked are the ones kept. Only the middles
    /// are kept, not the mesh.
    fn middles(
        &self,
        model: &Model,
        deflection: Deflection,
        tol: Tolerances,
    ) -> OgeomResult<&[Middle]> {
        let (drawn, at, middles) = self.middles.get_or_draw(|| {
            let Ok(mesh) = ogeom_mesh::triangulate_face(model, &self.face, deflection, tol) else {
                return Ok((deflection, tol, Vec::new()));
            };
            if !mesh.has_parameters() {
                return Ok((deflection, tol, Vec::new()));
            }
            let middles = mesh
                .triangles
                .iter()
                .enumerate()
                .filter_map(|(i, t)| Some((t, mesh.triangle_parameters(i)?)))
                .map(|(t, [pa, pb, pc])| {
                    let [a, b, c] = t.map(|i| i as usize);
                    let uv = ((pa.0 + pb.0 + pc.0) / 3.0, (pa.1 + pb.1 + pc.1) / 3.0);
                    let at = Point::new(
                        (mesh.positions[a].x + mesh.positions[b].x + mesh.positions[c].x) / 3.0,
                        (mesh.positions[a].y + mesh.positions[b].y + mesh.positions[c].y) / 3.0,
                        (mesh.positions[a].z + mesh.positions[b].z + mesh.positions[c].z) / 3.0,
                    );
                    (at, uv)
                })
                .collect();
            Ok((deflection, tol, middles))
        })?;
        debug_assert!(
            *drawn == deflection && *at == tol,
            "a face's middles are kept for one deflection and tolerance"
        );
        Ok(middles)
    }

    /// The face's trimming rings at `deflection`, drawn once.
    fn rings(&self, model: &Model, deflection: Deflection, tol: Tolerances) -> OgeomResult<&Rings> {
        let (surface, _) = self.placed(model)?;
        self.rings
            .get_or_draw(|| Rings::of(model, &self.face, surface, deflection, tol))
    }

    /// The rings drawn at a tenth of `deflection`'s chord. A ring
    /// is a polyline in the chart, straight between points its edges are
    /// drawn at in space, and where the chart stretches (beside a sphere's
    /// pole) a chord that keeps to its edge in space strays from it in the
    /// chart by many times the band a hit near it is held to. The chord
    /// holds the chart, and the angle is the coarse rings' own: a thread's
    /// edges wind round every turn, and a tenth of the angle would draw
    /// them in hundreds of thousands of points. Drawn when a ray first
    /// meets the face near its trim.
    fn fine_rings(
        &self,
        model: &Model,
        deflection: Deflection,
        tol: Tolerances,
    ) -> OgeomResult<&Rings> {
        let (surface, _) = self.placed(model)?;
        let fine = Deflection {
            chord: deflection.chord * 0.1,
            ..deflection
        };
        self.fine_rings
            .get_or_draw(|| Rings::of(model, &self.face, surface, fine, tol))
    }

    /// The widest tolerance among the face's edges and vertices: how far
    /// the face's trim may stand from where its neighbours' trims meet it.
    /// Two faces sharing an edge lie within the edge's tolerance of it, not
    /// on it, and between them the boundary overlaps itself or leaves a gap
    /// that wide: a ray crossing either face that near its trim may cross
    /// both or neither.
    fn rim(&self, model: &Model) -> OgeomResult<f64> {
        let read = || -> OgeomResult<f64> {
            let mut widest = 0.0_f64;
            for kind in [ShapeType::Edge, ShapeType::Vertex] {
                for shape in ogeom_topo::explore_unique(model, &self.face, kind)? {
                    widest = widest.max(match model.node(&shape).map(|n| n.data()) {
                        Some(NodeData::Edge(data)) => data.tolerance.get(),
                        Some(NodeData::Vertex(data)) => data.tolerance.get(),
                        _ => 0.0,
                    });
                }
            }
            Ok(widest)
        };
        match self.rim.get_or_init(read) {
            Ok(rim) => Ok(*rim),
            Err(e) => Err(e.clone()),
        }
    }

    /// Where a point sits against this face: [`classify_on_face`] on what
    /// was prepared, with no surface lookup, placement or ring walk per
    /// question.
    fn holds(
        &self,
        model: &Model,
        point: Point,
        deflection: Deflection,
        tol: Tolerances,
    ) -> OgeomResult<Containment> {
        let (surface, inverse) = self.placed(model)?;
        let local = inverse.apply(point);
        // A spline's span boxes, kept, project as `project_on_surface`
        // does to the bit; and where they hold the point farther than the
        // reach from every point of the surface, the foot it would find is
        // farther too, and the answer is the same without it.
        let seeds = self
            .seeds
            .get_or_init(|| ogeom_geom::SurfaceSeeds::spans_of(surface));
        let projection = match seeds {
            Some(seeds) if seeds.farther_than(surface, local, self.reach, tol) => {
                return Ok(Containment::Out);
            }
            Some(seeds) => seeds.project(surface, local, tol)?,
            None => project_on_surface(surface, local, PROJECTION_SAMPLES, tol)?,
        };
        if projection.distance > self.reach {
            return Ok(Containment::Out);
        }
        // Against the rings drawn so far.
        let rings = self.rings(model, deflection, tol)?;
        let (u, v) = projection.parameters;
        let at = rings.place(surface, Point2::new(u, v), tol);
        let band = parametric_band(surface, (u, v), self.reach + deflection.chord, tol);
        if rings.within(model, &self.face, deflection, at, band, tol)? {
            return Ok(Containment::On);
        }
        Ok(if rings.inside(model, &self.face, deflection, at, tol)? {
            Containment::In
        } else {
            Containment::Out
        })
    }
}

/// A solid's boundary, prepared once and asked about many points.
///
/// Classifying a point casts rays and counts crossings, which is cheap. What
/// is not cheap is what the rays are cast *against*: every face's trimming
/// rings, polylined, plus its placement's inverse. That work depends on the
/// solid and the chord, never on the point, and a boolean asks once per face
/// piece. Preparing costs hundreds of times the ray casting it serves, so it
/// is done once.
#[derive(Debug)]
pub struct SolidBoundary {
    /// The faces prepared, which a boundary kept in the model shares with
    /// every boundary of the same solid read back from it.
    prepared: std::sync::Arc<Prepared>,
    /// Per face, the kept surface rays are cast against, looked up the
    /// first time a ray comes near the face; `None` inside for a surface a
    /// line meets in closed form.
    rays: Vec<std::sync::OnceLock<Option<std::sync::Arc<KeptSurface>>>>,
    /// What the rays cast against spline faces found, shared with whoever
    /// handed the cache over.
    kept: ProbeCache,
}

/// A solid's faces prepared, with what is drawn of them as points and
/// rays come near.
///
/// Everything prepared of a face depends only on the nodes below it, the
/// chord and the tolerances, so a solid prepared beside a kept one holding
/// the same face shares it, with what has been drawn of it.
#[derive(Debug)]
struct Prepared {
    faces: Vec<std::sync::Arc<PreparedFace>>,
    /// The tolerances the boundary was prepared at, which its kept rays
    /// are cast at.
    tol: Tolerances,
    bound: ogeom_math::Aabb,
    centre: Point,
    diagonal: f64,
    /// The diagonal of the faces' boxes before any allowance for a mesh's
    /// chord: how large the solid is, for lengths that follow its size.
    extent: f64,
    ring_chord: f64,
    /// Whether the solid's shells were found closed here.
    checked: bool,
    /// The solid, meshed for winding numbers when a point no ray reads
    /// first asks.
    solid: Shape,
    /// Its faces meshed at [`Prepared::winding_chord`], or `None` where
    /// they would not mesh; unset until asked, and left unset by a meshing
    /// cancelled part way.
    winding: std::sync::Mutex<Option<Option<std::sync::Arc<crate::winding::WindingMesh>>>>,
    /// Each face's place among `faces`, found when first asked.
    places: std::sync::OnceLock<ogeom_core::FastMap<ogeom_topo::SameKey, u32>>,
    /// The faces' bounds in a tree, built when first asked.
    boxes: std::sync::OnceLock<FaceBoxes>,
    /// The places among `faces` of those the model kept no box for, each
    /// bounded from its geometry.
    unboxed: Vec<usize>,
    /// [`Prepared::sized_chord`], found when first asked.
    sized: std::sync::OnceLock<f64>,
}

impl Prepared {
    /// The chord a point is classified at against this solid
    /// ([`SolidBoundary::at_its_size`]), in the faces' own frames, where
    /// their rings are drawn and their bands read.
    ///
    /// The solid's extent is read in the frame of the face whose placement
    /// shrinks it most, or grows it least, where the solid reads largest:
    /// a part built large and shrunk by its placement reads large there,
    /// and one built small and grown reads small. Faces placed at other
    /// scales read the solid smaller in their own frames, so the chord is
    /// coarser against them, never finer.
    ///
    /// At a tenth of a millimetre or more in the model's unit, whatever
    /// scale the tolerances are read at, the chord is [`exact_ring_chord`].
    /// Below, it is a hundredth of that extent, never under ten confusion
    /// distances, nor under the loosest tolerance an edge or vertex of the
    /// solid states, read in that same frame: a point on a face's surface
    /// past its trim by no more than that tolerance reads on the boundary,
    /// as at the ordinary chord. It is never over [`exact_ring_chord`].
    ///
    /// # Errors
    ///
    /// As reading the faces' placements and the tolerances their edges and
    /// vertices state.
    fn sized_chord(&self, model: &Model, tol: Tolerances) -> OgeomResult<f64> {
        if let Some(&sized) = self.sized.get() {
            return Ok(sized);
        }
        let ordinary = exact_ring_chord(tol);
        // How far each face's placement carries its own frame into space,
        // the least of them.
        let mut least = f64::INFINITY;
        for face in &self.faces {
            let scale = if face.face.location().is_identity() {
                1.0
            } else {
                face.face.transform(model.datums())?.scale_factor().abs()
            };
            least = least.min(scale);
        }
        let extent = self.extent / least;
        let sized = if extent < 1e-1 / tol.unit() {
            let mut loosest = 0.0_f64;
            for face in &self.faces {
                loosest = loosest.max(face.rim(model)?);
            }
            ordinary.min(
                (extent * 1e-2)
                    .max(tol.confusion() * 1e1)
                    .max(loosest / least),
            )
        } else {
            ordinary
        };
        Ok(*self.sized.get_or_init(|| sized))
    }

    /// The faces' bounds in a tree: see [`FaceBoxes`].
    fn boxes(&self) -> &FaceBoxes {
        self.boxes.get_or_init(|| {
            let bounds: Vec<Aabb> = self.faces.iter().map(|f| f.bound).collect();
            FaceBoxes::of(&bounds)
        })
    }

    /// Whether the model still keeps no box for any face that had none when
    /// this was prepared. Once it keeps one, a boundary prepared again
    /// reads that box, and its rays are cast from another centre.
    fn boxed_as_read(&self, model: &Model) -> bool {
        self.unboxed
            .iter()
            .all(|&i| model.face_bounds(&self.faces[i].face).is_none())
    }

    /// The face prepared among these, as the solid holds it.
    fn face_of(&self, face: &Shape) -> Option<&std::sync::Arc<PreparedFace>> {
        let places = self.places.get_or_init(|| {
            self.faces
                .iter()
                .enumerate()
                .map(|(i, f)| {
                    let at = u32::try_from(i).unwrap_or(u32::MAX);
                    (ogeom_topo::SameKey(f.face.clone()), at)
                })
                .collect()
        });
        let at = *places.get(&ogeom_topo::SameKey(face.clone()))?;
        let prepared = self.faces.get(at as usize)?;
        (prepared.face == *face).then_some(prepared)
    }

    /// Whether two preparations agree in everything prepared up front.
    fn same(&self, other: &Self) -> bool {
        self.faces.len() == other.faces.len()
            && self.faces.iter().zip(&other.faces).all(|(a, b)| {
                a.face == b.face
                    && a.surface == b.surface
                    && a.bound == b.bound
                    && a.own == b.own
                    && a.reach.to_bits() == b.reach.to_bits()
            })
            && self.tol == other.tol
            && self.bound == other.bound
            && self.centre == other.centre
            && self.diagonal.to_bits() == other.diagonal.to_bits()
            && self.ring_chord.to_bits() == other.ring_chord.to_bits()
            && self.checked == other.checked
            && self.solid == other.solid
    }
}

impl SolidBoundary {
    /// Prepare a solid's boundary for classification at a given ring chord.
    ///
    /// # Errors
    ///
    /// As [`classify_in_solid_exact`].
    pub fn of(model: &Model, solid: &Shape, ring_chord: f64, tol: Tolerances) -> OgeomResult<Self> {
        Self::prepare(model, solid, ring_chord, true, tol)
    }

    /// [`SolidBoundary::of`] for a solid whose shells the caller has
    /// already found closed: their closure is not asked again, and a shell
    /// that is open after all classifies as its faces fall.
    ///
    /// # Errors
    ///
    /// As [`SolidBoundary::of`], but for an open shell.
    pub fn of_closed(
        model: &Model,
        solid: &Shape,
        ring_chord: f64,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        Self::prepare(model, solid, ring_chord, false, tol)
    }

    /// [`SolidBoundary::of`], or [`SolidBoundary::of_closed`] where
    /// `closed` says the caller has found the shells closed, kept in the
    /// model: a later boundary of the solid unchanged, at the same chord
    /// and tolerances, shares the faces prepared and the rings drawn of
    /// them. A solid prepared for the first time shares each face it holds
    /// as a solid kept so holds it (a boolean's result, the faces it passed
    /// through from its operand).
    ///
    /// The rings are drawn at the tolerances a point is asked about at,
    /// the first time one comes near: the boundary is to be asked at
    /// `tol`.
    ///
    /// # Errors
    ///
    /// As [`SolidBoundary::of`], or [`SolidBoundary::of_closed`] where
    /// `closed`.
    pub fn of_kept(
        model: &Model,
        solid: &Shape,
        ring_chord: f64,
        closed: bool,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let check_closed = !closed;
        let prepared = model.kept_read(
            solid,
            |p: &Prepared| {
                p.ring_chord.to_bits() == ring_chord.to_bits()
                    && p.tol == tol
                    && (p.checked || !check_closed)
                    && p.boxed_as_read(model)
            },
            || {
                // The faces of a solid prepared and kept at this chord and
                // these tolerances, however its shells were checked.
                let kept = model.kept_reads(|p: &Prepared| {
                    p.ring_chord.to_bits() == ring_chord.to_bits()
                        && p.tol == tol
                        && p.unboxed.is_empty()
                });
                let (prepared, taken) =
                    Self::prepared(model, solid, ring_chord, check_closed, tol, &kept)?;
                if taken > 0 {
                    crate::derived::note_derived(taken);
                    if crate::derived::checks_derived_reads() {
                        let (fresh, _) =
                            Self::prepared(model, solid, ring_chord, check_closed, tol, &[])?;
                        assert!(
                            prepared.unboxed == fresh.unboxed && prepared.same(&fresh),
                            "a boundary prepared from kept faces differs from its fresh one"
                        );
                    }
                }
                // Another thread may have had the model keep a box for one
                // of them since.
                let keep = prepared.boxed_as_read(model);
                Ok((prepared, keep))
            },
        )?;
        Ok(Self::sharing(prepared))
    }

    /// A boundary over faces prepared, with no ray cast yet.
    fn sharing(prepared: std::sync::Arc<Prepared>) -> Self {
        let rays = (0..prepared.faces.len())
            .map(|_| std::sync::OnceLock::new())
            .collect();
        Self {
            prepared,
            rays,
            kept: ProbeCache::single(),
        }
    }

    fn prepare(
        model: &Model,
        solid: &Shape,
        ring_chord: f64,
        check_closed: bool,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let (prepared, _) = Self::prepared(model, solid, ring_chord, check_closed, tol, &[])?;
        Ok(Self::sharing(std::sync::Arc::new(prepared)))
    }

    /// The faces of `solid` prepared, and how many of them were taken from
    /// `kept`.
    ///
    /// `kept` are faces prepared at the same chord and tolerances, kept
    /// for solids whose nodes stand as they were read: a face one of them
    /// holds as this solid does is shared with it, as it would be prepared
    /// again.
    fn prepared(
        model: &Model,
        solid: &Shape,
        ring_chord: f64,
        check_closed: bool,
        tol: Tolerances,
        kept: &[std::sync::Arc<Prepared>],
    ) -> OgeomResult<(Prepared, usize)> {
        let kind = model.kind_of(solid)?;
        // A compound of solids bounds their union: each lump's shells are
        // boundary, and a ray counts the crossings of all of them.
        let lumps = kind == ShapeType::Compound
            && model
                .children_of(solid)?
                .iter()
                .all(|part| model.kind_of(part).is_ok_and(|k| k == ShapeType::Solid));
        if !matches!(kind, ShapeType::Solid | ShapeType::Shell) && !lumps {
            ogeom_bail!(Construction, "expected a solid or a shell, got {kind:?}");
        }
        let shells = if kind == ShapeType::Shell {
            vec![solid.clone()]
        } else {
            ogeom_topo::explore_unique(model, solid, ShapeType::Shell)?
        };
        if shells.is_empty() {
            ogeom_bail!(Construction, "the shape has no shell, so no boundary");
        }
        for shell in shells.iter().filter(|_| check_closed) {
            if !crate::build::is_shell_closed(model, shell)? {
                ogeom_bail!(
                    Construction,
                    "the boundary is not closed, so there is no inside to be in"
                );
            }
        }

        let faces = ogeom_topo::explore_unique(model, solid, ShapeType::Face)?;
        // One prepared face per face, in face order: its box, and what a
        // point or a ray coming near it reads of it then.
        let prepare = |face: &Shape| -> OgeomResult<std::sync::Arc<PreparedFace>> {
            ogeom_core::progress::checkpoint()?;
            let Some(node) = model.node(face) else {
                ogeom_bail!(Dangling, "face is not in this model");
            };
            let NodeData::Face(data) = node.data() else {
                ogeom_bail!(Construction, "face node holds no face data");
            };
            let Some(surface) = model.geometry().surface(data.surface) else {
                ogeom_bail!(Dangling, "face refers to a surface not in this model");
            };
            // The box the model keeps for the face where it keeps one: found
            // on a mesh for a surface without a closed form, it may fall
            // short by the mesh's chord.
            let held = model.face_bounds(face);
            let drawn = match held {
                Some(held) => held,
                None => crate::measure::shape_bounds(model, face, tol)?,
            };
            let own = match held {
                Some(held) if !closed_form(surface) => held.expanded(Deflection::default().chord),
                _ => drawn,
            };
            let bound = own.expanded(
                ring_chord + data.tolerance.get() + tol.confusion() * 1e2 + own.diagonal() * 0.02,
            );
            Ok(std::sync::Arc::new(PreparedFace {
                placed: std::sync::OnceLock::new(),
                face: face.clone(),
                rings: Drawn::default(),
                fine_rings: Drawn::default(),
                surface: data.surface,
                bound,
                own,
                drawn,
                reach: tol.confusion().max(data.tolerance.get()),
                rim: std::sync::OnceLock::new(),
                seeds: std::sync::OnceLock::new(),
                middles: Drawn::default(),
            }))
        };
        // Where every face keeps its box, preparing is a read per face. A
        // face without one is bounded from its geometry, which is the cost
        // worth spreading over threads.
        let unboxed: Vec<usize> = (0..faces.len())
            .filter(|&i| model.face_bounds(&faces[i]).is_none())
            .collect();
        let shared: Vec<Option<std::sync::Arc<PreparedFace>>> = faces
            .iter()
            .map(|face| kept.iter().find_map(|k| k.face_of(face)).cloned())
            .collect();
        let taken = shared.iter().flatten().count();
        let each = |face: &Shape, shared: &Option<std::sync::Arc<PreparedFace>>| match shared {
            Some(shared) => Ok(std::sync::Arc::clone(shared)),
            None => prepare(face),
        };
        let prepared = if unboxed.is_empty() {
            faces
                .iter()
                .zip(&shared)
                .map(|(face, shared)| each(face, shared))
                .collect::<OgeomResult<Vec<_>>>()?
        } else {
            ogeom_core::parallel::map_ordered(&faces, |i, face| each(face, &shared[i]))
                .into_iter()
                .collect::<OgeomResult<Vec<_>>>()?
        };
        // Anything outside the shape's bound is outside the shape, and the bound
        // also sets how long a ray must be to have left everything behind. A
        // solid holds shells and a shell faces, so the faces' bounds together
        // are the shape's.
        let bound = prepared
            .iter()
            .fold(Aabb::EMPTY, |bound, face| bound.union(&face.own));
        let (Some(centre), diagonal) = (bound.centre(), bound.diagonal()) else {
            ogeom_bail!(Construction, "the boundary bounds nothing");
        };
        let extent = prepared
            .iter()
            .fold(Aabb::EMPTY, |bound, face| bound.union(&face.drawn))
            .diagonal();
        Ok((
            Prepared {
                faces: prepared,
                tol,
                bound,
                centre,
                diagonal,
                extent,
                ring_chord,
                checked: check_closed,
                solid: solid.clone(),
                winding: std::sync::Mutex::new(None),
                places: std::sync::OnceLock::new(),
                boxes: std::sync::OnceLock::new(),
                unboxed,
                sized: std::sync::OnceLock::new(),
            },
            taken,
        ))
    }

    /// How large the solid is: the diagonal of its faces' boxes, each as
    /// the model keeps it or as found from its geometry.
    pub(crate) fn extent(&self) -> f64 {
        self.prepared.extent
    }

    /// The boundary `prepare` gives at [`exact_ring_chord`], or at
    /// [`Prepared::sized_chord`] where the solid prepared there reads
    /// shorter.
    ///
    /// # Errors
    ///
    /// As `prepare`, and as reading the faces' placements and the
    /// tolerances their edges and vertices state.
    pub(crate) fn at_its_size(
        model: &Model,
        prepare: impl Fn(f64) -> OgeomResult<Self>,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let chord = exact_ring_chord(tol);
        let boundary = prepare(chord)?;
        let sized = boundary.prepared.sized_chord(model, tol)?;
        if sized < chord {
            return prepare(sized);
        }
        Ok(boundary)
    }

    /// The cache this boundary casts its rays through.
    pub(crate) const fn kept(&self) -> &ProbeCache {
        &self.kept
    }

    /// This boundary, casting its rays through `kept`.
    pub(crate) fn keeping(mut self, model: &Model, kept: &ProbeCache) -> OgeomResult<Self> {
        if let Some(faces) = &kept.0.faces
            && let Some(prepared) = std::sync::Arc::get_mut(&mut self.prepared)
        {
            let lock = || {
                faces
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner)
            };
            let mut previous = std::mem::take(&mut *lock());
            let mut next = ogeom_core::FastMap::default();
            next.reserve(prepared.faces.len());
            let mut surfaces = ogeom_core::FastMap::default();
            for face in &mut prepared.faces {
                ogeom_core::progress::checkpoint()?;
                let key = ogeom_topo::SameKey(face.face.clone());
                let Some(content) = probe_content(model, &face.face, &mut surfaces) else {
                    continue;
                };
                let mut trim = None;
                if let Some(old) = previous.get_mut(&key)
                    && old.tol == prepared.tol
                    && old.chord == prepared.ring_chord
                    && old.content == content
                    && let Some(from) = std::sync::Arc::get_mut(&mut old.face)
                    && let Some(to) = std::sync::Arc::get_mut(face)
                {
                    trim = old.trim.take();
                    // Only complete polylines travel between models. A lazy
                    // hole still names a wire of the model it came from.
                    for (source, target) in [
                        (&mut from.rings, &mut to.rings),
                        (&mut from.fine_rings, &mut to.fine_rings),
                    ] {
                        if matches!(source.kept.get(), Some(Ok(Rings::All(..)))) {
                            std::mem::swap(source, target);
                        }
                    }
                }
                next.insert(
                    key,
                    ProbeFace {
                        content,
                        trim,
                        tol: prepared.tol,
                        chord: prepared.ring_chord,
                        face: std::sync::Arc::clone(face),
                    },
                );
            }
            *lock() = next;
        }
        self.kept = kept.clone();
        Ok(self)
    }

    /// Only the boundary that owns the entry may take or return a trim:
    /// a concurrent probe can replace the cache with another model's faces.
    fn with_probe_face<R>(&self, face: &Shape, f: impl FnOnce(&mut ProbeFace) -> R) -> Option<R> {
        let faces = self.kept.0.faces.as_ref()?;
        let prepared = self.prepared.face_of(face)?;
        let mut faces = faces
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        let entry = faces.get_mut(&ogeom_topo::SameKey(face.clone()))?;
        std::sync::Arc::ptr_eq(&entry.face, prepared).then(|| f(entry))
    }

    /// The probe site's trim has its own angular deflection, distinct
    /// from both sets of rings the rays cross.
    pub(crate) fn probe_trim<'m>(
        &self,
        model: &'m Model,
        face: &'m Shape,
        surface: &'m ogeom_geom::SurfaceGeometry,
        deflection: Deflection,
        tol: Tolerances,
    ) -> OgeomResult<FaceTrim<'m>> {
        if let Some(Some((drawn, rings))) = self.with_probe_face(face, |entry| entry.trim.take())
            && drawn == deflection
        {
            return Ok(FaceTrim::from_rings(face, surface, drawn, rings));
        }
        FaceTrim::of(model, face, deflection, tol)
    }

    pub(crate) fn keep_probe_trim(&self, trim: FaceTrim<'_>) {
        if matches!(*trim.rings, Rings::All(..)) {
            self.with_probe_face(trim.face, |entry| {
                entry.trim = Some((trim.deflection, trim.rings));
            });
        }
    }

    /// Where a point stands against this boundary.
    ///
    /// # Errors
    ///
    /// As [`classify_in_solid_exact`].
    pub fn holds(&self, model: &Model, point: Point, tol: Tolerances) -> OgeomResult<Containment> {
        let Prepared {
            faces,
            bound,
            ring_chord,
            ..
        } = &*self.prepared;
        let ring_deflection = Deflection {
            chord: *ring_chord,
            angular: 0.05,
            ..Deflection::default()
        };
        if !bound.expanded(tol.confusion()).contains(point) {
            return Ok(Containment::Out);
        }

        // On the boundary beats either side, and each face answers exactly:
        // projection distance against the true surface, trimming in parameter
        // space.
        for k in self.prepared.boxes().holding(point) {
            let prepared = &faces[k];
            if !prepared.bound.contains(point) {
                continue;
            }
            if prepared.holds(model, point, ring_deflection, tol)? != Containment::Out {
                return Ok(Containment::On);
            }
        }
        if let Some(read) = self.cast(model, point, tol)? {
            return Ok(read);
        }
        if let Some(read) = self.reached(model, point, tol)? {
            return Ok(read);
        }
        if let Some(read) = self.wound(model, point, tol) {
            return Ok(read);
        }
        ogeom_bail!(
            NotDone,
            "every ray tried met a tangency, a boundary, or a degenerate point, \
             where the crossing count is ambiguous, and the winding number is \
             not near zero or one"
        )
    }

    /// Whether the segment from `from` to `to` meets no face of the boundary
    /// but `except`: it crosses none inside its trim, comes within the
    /// rings' band of none's boundary, and lies in none's surface.
    ///
    /// A probe stepping off a face reads that face's two sides only along
    /// such a segment; one that meets another face on the way reads
    /// whatever that face bounds.
    ///
    /// # Errors
    ///
    /// As [`classify_in_solid_exact`].
    pub(crate) fn clear_between(
        &self,
        model: &Model,
        from: Point,
        to: Point,
        except: &Shape,
        tol: Tolerances,
    ) -> OgeomResult<bool> {
        self.clear_of(model, (from, to), std::slice::from_ref(except), false, tol)
    }

    /// Whether the segment from `from` to `to` meets no face of the boundary
    /// past the faces `from` lies on, `on`: it crosses none inside its trim
    /// but those at its start, comes within the rings' band of none's
    /// boundary, and lies in none's surface.
    ///
    /// A step off faces lying together reads their two sides only along
    /// such a segment. A face of `on` met again further along (the far
    /// wall of a drum stepped across) is met.
    ///
    /// # Errors
    ///
    /// As [`classify_in_solid_exact`].
    pub fn clear_from(
        &self,
        model: &Model,
        from: Point,
        to: Point,
        on: &[Shape],
        tol: Tolerances,
    ) -> OgeomResult<bool> {
        self.clear_of(model, (from, to), on, true, tol)
    }

    /// [`SolidBoundary::clear_between`] past `except`: wholly, or only at
    /// the segment's start where `at_start`.
    fn clear_of(
        &self,
        model: &Model,
        (from, to): (Point, Point),
        except: &[Shape],
        at_start: bool,
        tol: Tolerances,
    ) -> OgeomResult<bool> {
        let Prepared {
            faces, ring_chord, ..
        } = &*self.prepared;
        let ring_chord = *ring_chord;
        let ring_deflection = Deflection {
            chord: ring_chord,
            angular: 0.05,
            ..Deflection::default()
        };
        let reach = tol.confusion();
        for k in self.prepared.boxes().meeting(from, to) {
            let (prepared, rays) = (&faces[k], &self.rays[k]);
            let excepted = except.iter().any(|face| prepared.face.is_same(face));
            if (excepted && !at_start) || !segment_meets(&prepared.bound, from, to) {
                continue;
            }
            let (surface, inverse) = prepared.placed(model)?;
            let (start, end) = (inverse.apply(from), inverse.apply(to));
            // The segment's parameter runs with distance in the face's
            // frame, which a scaling placement stretches.
            let scale = (end - start).magnitude() / (to - from).magnitude();
            let found = match rays.get_or_init(|| {
                self.kept
                    .surface(prepared.surface, surface, self.prepared.tol)
            }) {
                Some(kept) if kept.tol == tol => kept.cross((start, end))?,
                _ => {
                    let ray: ogeom_geom::Curve =
                        ogeom_geom::LineCurve::segment(start, end, tol)?.into();
                    ogeom_intersect::intersect_curve_surface(
                        &ray,
                        surface,
                        ogeom_intersect::CurveSurfaceOptions::default(),
                        tol,
                    )?
                }
            };
            if !found.lying.is_empty() {
                return Ok(false);
            }
            for hit in &found.crossings {
                if excepted && hit.on_curve <= (reach + ring_chord) * scale {
                    continue;
                }
                let (u, v) = hit.on_surface;
                let rings = prepared.rings(model, ring_deflection, tol)?;
                let at = rings.place(surface, Point2::new(u, v), tol);
                let band = parametric_band(surface, (u, v), reach + ring_chord, tol);
                let face = &prepared.face;
                if rings.within(model, face, ring_deflection, at, band, tol)?
                    || rings.inside(model, face, ring_deflection, at, tol)?
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The distance from `from` along the unit `along` to the first face
    /// the ray meets within `max`, past the faces `from` lies on, `on`, at
    /// its start; `None` where it meets none.
    ///
    /// A face is met where the ray crosses its surface inside its trim, or
    /// within the rings' band of its boundary, at an angle to the surface
    /// whose sine is larger than `sin`: a crossing at no larger an angle,
    /// and a surface the ray runs in, are passed over. A face of `on` met
    /// again further along is met.
    ///
    /// # Errors
    ///
    /// As [`classify_in_solid_exact`].
    pub(crate) fn first_crossing(
        &self,
        model: &Model,
        (from, along): (Point, Vector),
        max: f64,
        on: &[Shape],
        sin: f64,
        tol: Tolerances,
    ) -> OgeomResult<Option<f64>> {
        let Prepared {
            faces,
            centre,
            diagonal,
            ring_chord,
            ..
        } = &*self.prepared;
        let ring_chord = *ring_chord;
        let ring_deflection = Deflection {
            chord: ring_chord,
            angular: 0.05,
            ..Deflection::default()
        };
        let reach = tol.confusion();
        // Past the far side of the boundary's box, nothing is met.
        let length = max.min(from.distance(*centre) + diagonal + 1.0);
        if length.is_nan() || length <= 0.0 {
            return Ok(None);
        }
        let to = from + along * length;
        let mut first: Option<f64> = None;
        for k in self.prepared.boxes().meeting(from, to) {
            let (prepared, rays) = (&faces[k], &self.rays[k]);
            if !segment_meets(&prepared.bound, from, to) {
                continue;
            }
            let at_start = on.iter().any(|face| prepared.face.is_same(face));
            let (surface, inverse) = prepared.placed(model)?;
            let (start, end) = (inverse.apply(from), inverse.apply(to));
            // The segment's parameter runs with distance in the face's
            // frame, which a scaling placement stretches.
            let scale = (end - start).magnitude() / length;
            let direction = (end - start) / (end - start).magnitude();
            let found = match rays.get_or_init(|| {
                self.kept
                    .surface(prepared.surface, surface, self.prepared.tol)
            }) {
                Some(kept) if kept.tol == tol => kept.cross((start, end))?,
                _ => {
                    let ray: ogeom_geom::Curve =
                        ogeom_geom::LineCurve::segment(start, end, tol)?.into();
                    ogeom_intersect::intersect_curve_surface(
                        &ray,
                        surface,
                        ogeom_intersect::CurveSurfaceOptions::default(),
                        tol,
                    )?
                }
            };
            for hit in &found.crossings {
                let distance = hit.on_curve / scale;
                if (at_start && hit.on_curve <= (reach + ring_chord) * scale)
                    || first.is_some_and(|held| distance >= held)
                {
                    continue;
                }
                let (u, v) = hit.on_surface;
                use ogeom_geom::Surface as _;
                if let Ok((du, dv)) = surface.d1_at(u, v, tol) {
                    let normal = du.cross(dv);
                    let size = normal.magnitude();
                    // A pole or an apex has no normal to be edge-on to.
                    if !ogeom_geom::tangents_collapse(du, dv, tol)
                        && normal.dot(direction).abs() <= sin * size
                    {
                        continue;
                    }
                }
                let rings = prepared.rings(model, ring_deflection, tol)?;
                let at = rings.place(surface, Point2::new(u, v), tol);
                let band = parametric_band(surface, (u, v), reach + ring_chord, tol);
                let face = &prepared.face;
                if rings.within(model, face, ring_deflection, at, band, tol)?
                    || rings.inside(model, face, ring_deflection, at, tol)?
                {
                    first = Some(distance);
                }
            }
        }
        Ok(first)
    }

    /// Where `point`, off every face, stands by the parity of a ray's
    /// crossings, or `None` where every ray met a tangency, a face's
    /// boundary or a degenerate point.
    fn cast(
        &self,
        model: &Model,
        point: Point,
        tol: Tolerances,
    ) -> OgeomResult<Option<Containment>> {
        Ok(self.crossed(model, point, tol)?.map(|(crossings, _)| {
            if crossings % 2 == 1 {
                Containment::In
            } else {
                Containment::Out
            }
        }))
    }

    /// The winding number of the boundary about `point`: how many times
    /// more a ray from it leaves through a face, along the face's outward
    /// normal, than it enters through one. One inside a solid and zero
    /// outside; past one where a boundary passing through itself encloses
    /// a region twice. `None` where `point` lies on a face, or where every
    /// ray met a tangency, a face's boundary or a degenerate point.
    ///
    /// # Errors
    ///
    /// As [`classify_in_solid_exact`].
    pub fn winding(
        &self,
        model: &Model,
        point: Point,
        tol: Tolerances,
    ) -> OgeomResult<Option<i64>> {
        if !self.faces_at(model, point, tol)?.is_empty() {
            return Ok(None);
        }
        Ok(self.crossed(model, point, tol)?.map(|(_, winding)| winding))
    }

    /// The faces `point` lies on, within each one's own reach.
    ///
    /// # Errors
    ///
    /// As [`classify_in_solid_exact`].
    pub fn faces_at(
        &self,
        model: &Model,
        point: Point,
        tol: Tolerances,
    ) -> OgeomResult<Vec<Shape>> {
        Ok(self
            .faces_holding(model, point, tol)?
            .into_iter()
            .map(|(face, _)| face)
            .collect())
    }

    /// [`SolidBoundary::faces_at`], with how each face holds `point`:
    /// [`Containment::On`] where it lies within the band of the face's
    /// trim, [`Containment::In`] where it lies inside the trim clear of it.
    pub(crate) fn faces_holding(
        &self,
        model: &Model,
        point: Point,
        tol: Tolerances,
    ) -> OgeomResult<Vec<(Shape, Containment)>> {
        let Prepared {
            faces, ring_chord, ..
        } = &*self.prepared;
        let ring_deflection = Deflection {
            chord: *ring_chord,
            angular: 0.05,
            ..Deflection::default()
        };
        let mut on = Vec::new();
        for k in self.prepared.boxes().holding(point) {
            let prepared = &faces[k];
            if !prepared.bound.contains(point) {
                continue;
            }
            let held = prepared.holds(model, point, ring_deflection, tol)?;
            if held != Containment::Out {
                on.push((prepared.face.clone(), held));
            }
        }
        Ok(on)
    }

    /// The first ray from `point` that crosses every face it meets
    /// transversally and clear of its trim: how many faces it crosses, and
    /// how many more of those it leaves through along their outward normal
    /// than it enters through. `None` where every ray met a tangency, a
    /// face's boundary or a degenerate point.
    fn crossed(
        &self,
        model: &Model,
        point: Point,
        tol: Tolerances,
    ) -> OgeomResult<Option<(usize, i64)>> {
        let Prepared {
            faces,
            centre,
            diagonal,
            ring_chord,
            ..
        } = &*self.prepared;
        let ring_chord = *ring_chord;
        let ring_deflection = Deflection {
            chord: ring_chord,
            angular: 0.05,
            ..Deflection::default()
        };
        let reach = tol.confusion();
        let length = point.distance(*centre) + diagonal + 1.0;
        'directions: for direction in RAY_DIRECTIONS {
            let along = Vector::new(direction[0], direction[1], direction[2]);
            let far = point + along * length;
            let mut crossings = 0_usize;
            let mut winding = 0_i64;

            for k in self.prepared.boxes().meeting(point, far) {
                let (prepared, rays) = (&faces[k], &self.rays[k]);
                if !segment_meets(&prepared.bound, point, far) {
                    continue;
                }
                let (surface, inverse) = prepared.placed(model)?;
                // Into the face's frame, as two points rather than a direction, so
                // a placement that scales still carries the ray faithfully.
                let from = inverse.apply(point);
                let to = inverse.apply(far);
                let found = match rays.get_or_init(|| {
                    self.kept
                        .surface(prepared.surface, surface, self.prepared.tol)
                }) {
                    Some(kept) if kept.tol == tol => kept.cross((from, to))?,
                    _ => {
                        let ray: ogeom_geom::Curve =
                            ogeom_geom::LineCurve::segment(from, to, tol)?.into();
                        ogeom_intersect::intersect_curve_surface(
                            &ray,
                            surface,
                            ogeom_intersect::CurveSurfaceOptions::default(),
                            tol,
                        )?
                    }
                };
                if !found.lying.is_empty() {
                    // The ray runs in this face's surface: it crosses nothing and
                    // touches everything, which no parity expresses.
                    continue 'directions;
                }
                for hit in &found.crossings {
                    if hit.on_curve <= tol.confusion() {
                        // At the very start: the probe lies in this face's
                        // *surface*. Whether that matters depends on the trim:
                        // the boundary test above already said the point is off
                        // every face, so a start-crossing far from this face's
                        // rings is the unbounded surface talking, not the face,
                        // and it neither counts nor poisons the ray.
                        let (u, v) = hit.on_surface;
                        let rings = prepared.rings(model, ring_deflection, tol)?;
                        let at = rings.place(surface, Point2::new(u, v), tol);
                        let band = parametric_band(surface, (u, v), reach + ring_chord, tol);
                        let face = &prepared.face;
                        if rings.within(model, face, ring_deflection, at, band, tol)?
                            || rings.inside(model, face, ring_deflection, at, tol)?
                        {
                            continue 'directions;
                        }
                        continue;
                    }
                    let (u, v) = hit.on_surface;
                    use ogeom_geom::Surface as _;
                    let Ok((du, dv)) = surface.d1_at(u, v, tol) else {
                        continue 'directions;
                    };
                    let normal = du.cross(dv);
                    if ogeom_geom::tangents_collapse(du, dv, tol) {
                        // A pole or an apex: no normal, no transversality.
                        continue 'directions;
                    }
                    let ray_direction = (to - from) / (to - from).magnitude();
                    if normal.dot(ray_direction).abs() <= GRAZING * normal.magnitude() {
                        // Tangential. A grazing contact counts once where parity
                        // needs zero or two; abandon the ray rather than guess.
                        continue 'directions;
                    }
                    // Through a crease inside the face (the ruling of a kink
                    // in an extruded profile), whose two sides may face the
                    // ray either way: the ray can pass a reflex fold from
                    // material into material. The normal read there is one
                    // side's, so the crossing is not counted on it.
                    let creased = ogeom_geom::span_hull::near_crease(
                        surface,
                        (u, v),
                        (
                            reach / du.magnitude().max(f64::MIN_POSITIVE),
                            reach / dv.magnitude().max(f64::MIN_POSITIVE),
                        ),
                    );
                    if creased {
                        continue 'directions;
                    }
                    let mut rings = prepared.rings(model, ring_deflection, tol)?;
                    let mut at = rings.place(surface, Point2::new(u, v), tol);
                    let band = parametric_band(
                        surface,
                        (u, v),
                        reach.max(prepared.rim(model)?) + ring_chord,
                        tol,
                    );
                    let face = &prepared.face;
                    // Near the trim on a curved face, the rings are read again
                    // drawn finer: drawn straight in a stretched chart, they
                    // can stray from the trim by more than the band.
                    if !matches!(surface, ogeom_geom::SurfaceGeometry::Plane(_))
                        && rings.within(
                            model,
                            face,
                            ring_deflection,
                            at,
                            parametric_band(surface, (u, v), (reach + ring_chord) * NEAR_TRIM, tol),
                            tol,
                        )?
                    {
                        rings = prepared.fine_rings(model, ring_deflection, tol)?;
                        at = rings.place(surface, Point2::new(u, v), tol);
                    }
                    if rings.within(model, face, ring_deflection, at, band, tol)? {
                        // Too near the face's boundary to know which side of the
                        // trim it crossed, and a shared edge would be counted by
                        // both faces or neither: within the ring's chord, or
                        // within the tolerance its edges and vertices are
                        // known to.
                        continue 'directions;
                    }
                    if rings.inside(model, face, ring_deflection, at, tol)? {
                        crossings += 1;
                        // The face's own frame reads the sign alike under a
                        // reflecting placement, which turns the normal and
                        // the ray together.
                        let leaves = (normal.dot(ray_direction) > 0.0)
                            != (face.orientation() == ogeom_topo::Orientation::Reversed);
                        winding += if leaves { 1 } else { -1 };
                    }
                }
            }
            return Ok(Some((crossings, winding)));
        }
        Ok(None)
    }

    /// Where `point`, off every face, stands by the segment to a face's own
    /// point nearest it: where that segment meets no face before its end,
    /// and meets the face there transversally and clear of its trim, the
    /// point lies on the side of that face the segment comes from, In when
    /// the segment runs out through the face along its outward normal.
    ///
    /// No ray direction is guessed: each segment ends inside one face, and
    /// is taken only where every other face it passes is shown to be
    /// missed. `None` where no face offers such a segment.
    fn reached(
        &self,
        model: &Model,
        point: Point,
        tol: Tolerances,
    ) -> OgeomResult<Option<Containment>> {
        use ogeom_geom::Surface as _;
        let Prepared {
            faces, ring_chord, ..
        } = &*self.prepared;
        let ring_chord = *ring_chord;
        let ring_deflection = Deflection {
            chord: ring_chord,
            angular: 0.05,
            ..Deflection::default()
        };
        let reach = tol.confusion();
        // Each face's own nearest point, inside its trim and clear of it,
        // nearest first: the face's index, the distance, the point in
        // world space, the face's chart point and its normal there.
        let mut feet = Vec::new();
        for (k, prepared) in faces.iter().enumerate() {
            let (surface, inverse) = prepared.placed(model)?;
            let local = inverse.apply(point);
            let forward = inverse.inverse()?;
            // The face's point nearest the probe, and where that falls on
            // or past its trim, the middles of its mesh's triangles nearest
            // the probe: points a ray can aim at inside the face.
            let mut aims: Vec<(f64, f64)> = Vec::new();
            if let Ok(found) = project_on_surface(surface, local, 16, tol) {
                aims.push(found.parameters);
            }
            let mut middles: Vec<(f64, (f64, f64))> = prepared
                .middles(model, ring_deflection, tol)?
                .iter()
                .map(|&(at, uv)| (at.distance(point), uv))
                .collect();
            middles.sort_by(|a, b| a.0.total_cmp(&b.0));
            aims.extend(middles.into_iter().take(AIMS_PER_FACE).map(|(_, uv)| uv));
            let rings = prepared.rings(model, ring_deflection, tol)?;
            for (u, v) in aims {
                let Ok((du, dv)) = surface.d1_at(u, v, tol) else {
                    continue;
                };
                let normal = du.cross(dv);
                if ogeom_geom::tangents_collapse(du, dv, tol) {
                    continue;
                }
                // A foot on a crease (a probe's nearest point in a reflex
                // fold often is) has one side's normal, which says nothing
                // of the side the probe stands on.
                let reaches = (
                    reach / du.magnitude().max(f64::MIN_POSITIVE),
                    reach / dv.magnitude().max(f64::MIN_POSITIVE),
                );
                if ogeom_geom::span_hull::near_crease(surface, (u, v), reaches) {
                    continue;
                }
                let at = rings.place(surface, Point2::new(u, v), tol);
                let band = parametric_band(surface, (u, v), reach + ring_chord, tol);
                let face = &prepared.face;
                if rings.within(model, face, ring_deflection, at, band, tol)?
                    || !rings.inside(model, face, ring_deflection, at, tol)?
                {
                    continue;
                }
                let foot = forward.apply(surface.point_at(u, v, tol)?);
                feet.push((point.distance(foot), k, foot, (u, v), normal));
            }
        }
        feet.sort_by(|a, b| a.0.total_cmp(&b.0));
        'feet: for (length, k, foot, _, normal) in feet {
            if length <= reach {
                continue;
            }
            // Past the foot by half the segment again, so the face's own
            // crossing stands inside the segment rather than at its end.
            let along = (foot - point) / length;
            let far = point + along * (length * 1.5);
            let margin = reach + ring_chord;
            for j in self.prepared.boxes().meeting(point, far) {
                let prepared = &faces[j];
                if !segment_meets(&prepared.bound, point, far) {
                    continue;
                }
                let (surface, inverse) = prepared.placed(model)?;
                let (from, to) = (inverse.apply(point), inverse.apply(far));
                let ray: ogeom_geom::Curve = ogeom_geom::LineCurve::segment(from, to, tol)?.into();
                let found = ogeom_intersect::intersect_curve_surface(
                    &ray,
                    surface,
                    ogeom_intersect::CurveSurfaceOptions::default(),
                    tol,
                )?;
                if !found.lying.is_empty() {
                    continue 'feet;
                }
                // The segment's parameter runs with distance in the face's
                // frame; the foot stands `length` along it in world space,
                // which a scaling placement stretches alike.
                let scale = (to - from).magnitude() / (length * 1.5);
                let at_foot = length * scale;
                for hit in &found.crossings {
                    let (hu, hv) = hit.on_surface;
                    if j == k && (hit.on_curve - at_foot).abs() <= margin * scale {
                        // The segment's own end on this face: it crosses
                        // there, not along it.
                        let Ok((du, dv)) = surface.d1_at(hu, hv, tol) else {
                            continue 'feet;
                        };
                        let n = du.cross(dv);
                        let d = (to - from) / (to - from).magnitude();
                        if n.dot(d).abs() <= GRAZING * n.magnitude() {
                            continue 'feet;
                        }
                        continue;
                    }
                    if hit.on_curve > at_foot + margin * scale {
                        continue;
                    }
                    // Any other face met before the foot, or at it, must be
                    // met outside its trim and clear of it.
                    let rings = prepared.rings(model, ring_deflection, tol)?;
                    let at = rings.place(surface, Point2::new(hu, hv), tol);
                    let band = parametric_band(surface, (hu, hv), margin, tol);
                    let face = &prepared.face;
                    if rings.within(model, face, ring_deflection, at, band, tol)?
                        || rings.inside(model, face, ring_deflection, at, tol)?
                    {
                        continue 'feet;
                    }
                }
            }
            // Out through the face along its outward normal: inside. The
            // face's own frame reads the sign alike under a reflecting
            // placement, which turns the normal and the segment together.
            let prepared = &faces[k];
            let (_, inverse) = prepared.placed(model)?;
            let side = normal.dot(inverse.apply(foot) - inverse.apply(point));
            let outward = if prepared.face.orientation() == ogeom_topo::Orientation::Reversed {
                -side
            } else {
                side
            };
            if outward.abs() <= GRAZING * normal.magnitude() * length {
                continue;
            }
            return Ok(Some(if outward > 0.0 {
                Containment::In
            } else {
                Containment::Out
            }));
        }
        Ok(None)
    }

    /// Where `point`, off every face, stands by its winding number against
    /// the faces' meshes, or `None` where that reads neither in nor out.
    ///
    /// The mesh's number is the solid's where the point stands clear of the
    /// band between each face and its mesh (see [`crate::winding`]). A
    /// point within a curved face's band asks again at a chord a quarter of
    /// its distance from the mesh, twice at most, and no finer than
    /// [`WINDING_FINEST`] of the solid's size.
    fn wound(&self, model: &Model, point: Point, tol: Tolerances) -> Option<Containment> {
        self.wound_finer(model, point, 3, tol)
    }

    /// [`SolidBoundary::wound`] at the first chord alone, never meshing the
    /// faces finer: `None` also where the point stands within a curved
    /// face's band at that chord.
    pub(crate) fn wound_coarsely(
        &self,
        model: &Model,
        point: Point,
        tol: Tolerances,
    ) -> Option<Containment> {
        self.wound_finer(model, point, 1, tol)
    }

    /// [`SolidBoundary::wound`], meshing the faces at most `meshes` times.
    fn wound_finer(
        &self,
        model: &Model,
        point: Point,
        meshes: usize,
        tol: Tolerances,
    ) -> Option<Containment> {
        use crate::winding::{WindingMesh, Wound};
        let prepared = &*self.prepared;
        let finest = prepared.winding_finest(tol);
        let mesh = |chord: f64| {
            WindingMesh::of(model, &prepared.solid, chord, Some(self.kept.meshes()), tol)
                .map(std::sync::Arc::new)
        };
        let first = {
            let mut kept = prepared
                .winding
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            if let Some(first) = &*kept {
                first.clone()
            } else {
                match mesh(prepared.winding_chord(tol)) {
                    // Nothing the solid is: the next to ask meshes it.
                    Err(ogeom_core::OgeomError::Cancelled) => return None,
                    meshed => kept.insert(meshed.ok()).clone(),
                }
            }
        };
        let mut meshed = first?;
        for asked in 1..=meshes {
            match meshed.wind(point) {
                Wound::Reads(read) => return Some(read),
                Wound::Unread => return None,
                Wound::Near(distance) => {
                    let chord = distance * 0.25;
                    if asked == meshes || chord < finest || chord >= meshed.chord() {
                        return None;
                    }
                    meshed = mesh(chord).ok()?;
                }
            }
        }
        None
    }
}

/// The finest chord, over the solid's diagonal, a winding number meshes
/// its faces at.
const WINDING_FINEST: f64 = 1e-5;

impl Prepared {
    /// The chord the faces are first meshed at for winding numbers: a
    /// thousandth of the solid's size, never under a thousand confusion
    /// distances times [`Prepared::winding_share`].
    fn winding_chord(&self, tol: Tolerances) -> f64 {
        let share = self.winding_share(tol);
        (self.winding_size(share) * 1e-3).max(tol.confusion() * 1e3 * share)
    }

    /// The finest chord a winding number meshes the faces at, by the same
    /// measure as [`Prepared::winding_chord`].
    fn winding_finest(&self, tol: Tolerances) -> f64 {
        let share = self.winding_share(tol);
        (self.winding_size(share) * WINDING_FINEST).max(tol.confusion() * 1e3 * share)
    }

    /// The size the winding chords follow: the diagonal of the faces' boxes,
    /// padded where a face's box was found on a mesh, or on a solid under a
    /// tenth of a millimetre across its extent, which the padding would
    /// swamp.
    fn winding_size(&self, share: f64) -> f64 {
        if share < 1.0 {
            self.extent
        } else {
            self.diagonal
        }
    }

    /// The share of a thousand confusion distances the winding chords are
    /// held to: one on a solid a tenth of a millimetre across or more, so
    /// that a thousandth of it is at least that length; below, the share
    /// that keeps the floor at a thousandth of its extent, never under ten
    /// confusion distances.
    fn winding_share(&self, tol: Tolerances) -> f64 {
        let floor = tol.confusion() * 1e3;
        let wanted = self.extent * 1e-3;
        if wanted >= floor || !wanted.is_finite() {
            1.0
        } else {
            wanted.max(tol.confusion() * 1e1) / floor
        }
    }
}

/// What probing a model's solids finds that probing them again would find
/// the same: the faces' meshes and complete trimming rings, and where
/// each ray cast meets a surface that has no closed form against a line.
///
/// Meshes and rings are keyed by the face's content. Rings also depend
/// on the surfaces of neighbouring charts. A ray is keyed by its two ends
/// and the surface it was cast against, compared whole and to the bit.
/// One cache serves probes of a model before and after it is mended:
/// only what the mend left alone is read back.
/// Clones share what is kept.
#[derive(Debug, Clone)]
pub struct ProbeCache(std::sync::Arc<Kept>);

#[derive(Debug, Default)]
struct Kept {
    meshes: ogeom_mesh::FaceMeshCache,
    rays: std::sync::Mutex<ogeom_core::FastMap<ogeom_topo::SurfaceId, std::sync::Arc<KeptSurface>>>,
    faces: Option<std::sync::Mutex<ogeom_core::FastMap<ogeom_topo::SameKey, ProbeFace>>>,
}

/// Only the most recent boundary is kept, one entry per face.
#[derive(Debug)]
struct ProbeFace {
    content: ProbeContent,
    trim: Option<(Deflection, std::sync::Arc<Rings>)>,
    tol: Tolerances,
    chord: f64,
    face: std::sync::Arc<PreparedFace>,
}

#[derive(Debug, PartialEq)]
struct ProbeContent {
    face: Vec<u8>,
    // A slit walks back through the same vertices, not just coincident ones.
    occurrences: Vec<Shape>,
    charts: Vec<std::sync::Arc<str>>,
}

/// Edge sampling refines against every incident chart. The face key
/// includes the other pcurves but not the surfaces they lie on.
fn probe_content(
    model: &Model,
    face: &Shape,
    surfaces: &mut ogeom_core::FastMap<ogeom_topo::SurfaceId, std::sync::Arc<str>>,
) -> Option<ProbeContent> {
    let own = model.node(face)?.data().as_face()?.surface;
    let mut charts = Vec::new();
    let occurrences = ogeom_topo::explore(model, face, ogeom_topo::Filter::All).ok()?;
    for shape in &occurrences {
        let Some(data) = model.node(shape)?.data().as_edge() else {
            continue;
        };
        for repr in &data.representations {
            let Some(id) = repr.surface() else { continue };
            // A placed pcurve is selected by its location chain, not
            // just the transform written into the face's content.
            if repr.location().is_some_and(|l| !l.is_identity()) {
                return None;
            }
            if id != own {
                let surface = model.geometry().surface(id)?;
                let text = surfaces
                    .entry(id)
                    .or_insert_with(|| format!("{surface:?}").into());
                charts.push(std::sync::Arc::clone(text));
            }
        }
    }
    Some(ProbeContent {
        face: ogeom_topo::face_content(model, face)?,
        occurrences,
        charts,
    })
}

impl Default for ProbeCache {
    fn default() -> Self {
        Self(std::sync::Arc::new(Kept {
            faces: Some(std::sync::Mutex::default()),
            ..Kept::default()
        }))
    }
}

/// One surface readied for rays, and the rays cast against it.
#[derive(Debug)]
struct KeptSurface {
    readied: ogeom_intersect::PreparedSurface,
    /// The surface's debug text, which writes every coordinate so that it
    /// reads back to the bit, `-0.0` apart from `0.0`: the surface asked
    /// about again is this one only where its text is the same.
    content: String,
    tol: Tolerances,
    answers:
        std::sync::Mutex<ogeom_core::FastMap<[u64; 6], ogeom_intersect::CurveSurfaceIntersection>>,
}

impl ProbeCache {
    /// An empty cache.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// A single probe has no next boundary to draw its rings from.
    pub(crate) fn single() -> Self {
        Self(std::sync::Arc::default())
    }

    /// The face meshes kept.
    pub(crate) fn meshes(&self) -> &ogeom_mesh::FaceMeshCache {
        &self.0.meshes
    }

    /// The surface stored under `id`, readied for rays at `tol`: the one
    /// kept where it is still the same surface, else a fresh one, kept
    /// from then on. `None` for a surface a line meets in closed form,
    /// where asking costs less than looking up.
    fn surface(
        &self,
        id: ogeom_topo::SurfaceId,
        surface: &ogeom_geom::SurfaceGeometry,
        tol: Tolerances,
    ) -> Option<std::sync::Arc<KeptSurface>> {
        use ogeom_geom::SurfaceGeometry as S;
        if matches!(
            surface,
            S::Plane(_) | S::Sphere(_) | S::Cylinder(_) | S::Cone(_) | S::Torus(_)
        ) {
            return None;
        }
        let mut rays = self
            .0
            .rays
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        let content = format!("{surface:?}");
        if let Some(kept) = rays.get(&id)
            && kept.tol == tol
            && kept.content == content
        {
            return Some(kept.clone());
        }
        let options = ogeom_intersect::CurveSurfaceOptions::default();
        let kept = std::sync::Arc::new(KeptSurface {
            readied: ogeom_intersect::PreparedSurface::new(surface.clone(), options, tol),
            content,
            tol,
            answers: std::sync::Mutex::default(),
        });
        rays.insert(id, kept.clone());
        Some(kept)
    }
}

impl KeptSurface {
    /// Where the segment from `from` to `to` pierces the surface, as
    /// [`ogeom_intersect::intersect_curve_surface`] at its default options
    /// answers.
    fn cross(
        &self,
        (from, to): (Point, Point),
    ) -> OgeomResult<ogeom_intersect::CurveSurfaceIntersection> {
        let key = [from.x, from.y, from.z, to.x, to.y, to.z].map(f64::to_bits);
        let answers = || {
            self.answers
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
        };
        if let Some(found) = answers().get(&key) {
            return Ok(found.clone());
        }
        let ray: ogeom_geom::Curve = ogeom_geom::LineCurve::segment(from, to, self.tol)?.into();
        let found = self.readied.intersect(&ray)?;
        answers().insert(key, found.clone());
        Ok(found)
    }
}

/// The sine of the shallowest crossing angle a counted ray/surface crossing
/// may make.
///
/// Below this the hit is treated as a graze: a tangential contact is one
/// crossing where parity arithmetic needs zero or two, and the seed of the
/// threshold is the same as the marching intersector's `SHALLOWEST`: beneath
/// a microradian, rounding in the evaluated normal can no longer tell a
/// crossing from a touch.
const GRAZING: f64 = 1e-6;

/// How many of a face's mesh triangles, nearest the probe first, offer
/// their middles for a segment to aim at when the face's own nearest
/// point lies on or past its trim.
const AIMS_PER_FACE: usize = 3;

/// Directions to cast rays along, tried in order.
///
/// Deterministic, not random: a classifier that gives different answers on
/// different runs is worse than one that fails, because the failure can be
/// handled and the inconsistency cannot. They are deliberately not axis-aligned
/// and share no common plane, so a mesh built on a regular grid (where an
/// axis-aligned ray runs along a whole row of edges) does not defeat all of
/// them at once.
const RAY_DIRECTIONS: [[f64; 3]; 6] = [
    [0.577_35, 0.577_35, 0.577_35],
    [-0.301_5, 0.904_5, 0.301_5],
    [0.727_6, -0.485_1, 0.485_1],
    [0.259_5, 0.259_5, -0.930_0],
    [-0.816_5, -0.408_2, 0.408_2],
    [0.132_5, -0.662_3, -0.737_5],
];

/// Count how many triangles a ray from `from` crosses, or `None` if any hit was
/// too close to an edge or vertex to count reliably.
fn count_crossings(
    triangles: &[[Point; 3]],
    from: Point,
    along: Direction,
    tol: Tolerances,
) -> Option<usize> {
    let mut crossings = 0;
    for t in triangles {
        match ray_hits_triangle(from, along, *t, tol) {
            Hit::Crosses => crossings += 1,
            Hit::Misses => {}
            Hit::Ambiguous => return None,
        }
    }
    Some(crossings)
}

/// What a ray did to a triangle.
enum Hit {
    /// Passed through its interior, ahead of the start.
    Crosses,
    /// Did not meet it.
    Misses,
    /// Met an edge, a vertex, or the plane edge-on, where counting it once is
    /// as defensible as counting it twice or not at all.
    Ambiguous,
}

/// Möller-Trumbore, with the degenerate cases separated out rather than
/// rounded away.
fn ray_hits_triangle(from: Point, along: Direction, t: [Point; 3], tol: Tolerances) -> Hit {
    let direction = along.vector();
    let (e1, e2) = (t[1] - t[0], t[2] - t[0]);
    let h = direction.cross(e2);
    let determinant = e1.dot(h);

    // Scale the comparison by the triangle: a determinant is a volume, so a
    // fixed threshold rejects small triangles and accepts edge-on hits on
    // large ones.
    let scale = e1.magnitude() * e2.magnitude();
    let flat = tol.confusion() * scale;
    if determinant.abs() <= flat {
        // Edge-on. It cannot cross cleanly, but it may lie in the plane and
        // touch, which no crossing count expresses.
        let normal = e1.cross(e2);
        let reach = tol.confusion() * scale;
        return if normal.dot(from - t[0]).abs() <= reach {
            Hit::Ambiguous
        } else {
            Hit::Misses
        };
    }

    let inverse = 1.0 / determinant;
    let s = from - t[0];
    let u = inverse * s.dot(h);
    let q = s.cross(e1);
    let v = inverse * direction.dot(q);
    let w = 1.0 - u - v;

    // Barycentric coordinates near zero mean the ray passed along an edge, and
    // near one that it went through a vertex.
    let edge = tol.confusion();
    if [u, v, w].iter().any(|c| c.abs() <= edge) {
        // Only ambiguous if the ray would otherwise have hit: a grazing miss
        // well outside the triangle is a miss.
        return if u >= -edge && v >= -edge && w >= -edge {
            Hit::Ambiguous
        } else {
            Hit::Misses
        };
    }
    if u < 0.0 || v < 0.0 || w < 0.0 {
        return Hit::Misses;
    }

    let distance = inverse * e2.dot(q);
    if distance <= tol.confusion() {
        // Behind the start, or right at it, and right at it was already ruled
        // out by the on-boundary test before any ray was cast.
        return Hit::Misses;
    }
    Hit::Crosses
}

/// The distance from a point to a triangle.
pub(crate) fn distance_to_triangle(p: Point, t: [Point; 3]) -> f64 {
    // Clamp the projection onto the triangle's plane into the triangle, by
    // checking the three edge regions and the interior. Solving the 2×2 normal
    // equations directly and clamping is shorter than a region case analysis
    // and gives the same closest point.
    let (e1, e2) = (t[1] - t[0], t[2] - t[0]);
    let d = t[0] - p;
    let (a, b, c) = (e1.dot(e1), e1.dot(e2), e2.dot(e2));
    let (dd, e) = (e1.dot(d), e2.dot(d));
    let determinant = b.mul_add(-b, a * c);

    if determinant.abs() <= f64::MIN_POSITIVE {
        // A degenerate triangle is a segment; its edges still answer.
        return edge_distance(p, t);
    }
    let mut s = b.mul_add(e, -(c * dd)) / determinant;
    let mut u = b.mul_add(dd, -(a * e)) / determinant;

    if s >= 0.0 && u >= 0.0 && s + u <= 1.0 {
        let closest = t[0] + e1 * s + e2 * u;
        return p.distance(closest);
    }
    // Outside: the closest point is on an edge.
    s = s.clamp(0.0, 1.0);
    u = u.clamp(0.0, 1.0);
    let _ = (s, u);
    edge_distance(p, t)
}

/// The distance from a point to the nearest of a triangle's three edges.
fn edge_distance(p: Point, t: [Point; 3]) -> f64 {
    let mut best = f64::INFINITY;
    for i in 0..3 {
        best = best.min(segment_distance(p, t[i], t[(i + 1) % 3]));
    }
    best
}

/// The distance from a point to a segment.
pub(crate) fn segment_distance(p: Point, a: Point, b: Point) -> f64 {
    let d = b - a;
    let squared = d.dot(d);
    if squared <= f64::MIN_POSITIVE {
        return p.distance(a);
    }
    let t = ((p - a).dot(d) / squared).clamp(0.0, 1.0);
    p.distance(a + d * t)
}

/// The projection uses `a + (b - a) * t` with `t` clamped to [0, 1].
/// Rounding is monotone, so its coordinates lie between `a` and the
/// reconstructed endpoint, which can differ from `b` after cancellation.
fn segment_meets_band(a: Point2, b: Point2, reach: f64, limit: f64) -> bool {
    let d = b - a;
    let outside =
        |x: f64, dx: f64| (x > limit && x + dx > limit) || (x < -limit && x + dx < -limit);
    if outside(a.x, d.x) || outside(a.y, d.y) {
        return false;
    }
    let origin = Point2::new(0.0, 0.0);
    let squared = d.dot(d);
    if squared <= f64::MIN_POSITIVE {
        return origin.distance(a) <= reach;
    }
    let t = ((origin - a).dot(d) / squared).clamp(0.0, 1.0);
    origin.distance(a + d * t) <= reach
}

/// What repeats in a surface's chart: the canonical surfaces' angles, a
/// whole turn of a revolution, a periodic patch, and a patch that closes on
/// itself without repeating, as the ring walk wraps across its join
/// ([`chart_periods`](ogeom_mesh::chart_periods)).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Periods {
    u: Option<f64>,
    v: Option<f64>,
}

impl Periods {
    const NONE: Self = Self { u: None, v: None };

    /// The periods of `surface`'s chart. Closure on a spline is a walk
    /// down its control net, so a reader asking about many points of one
    /// face reads this once.
    pub(crate) fn of(surface: &ogeom_geom::SurfaceGeometry, tol: Tolerances) -> Self {
        let (u, v) = ogeom_mesh::chart_periods(surface, tol);
        Self { u, v }
    }

    /// Whether each chart direction wraps.
    pub(crate) const fn wraps(self) -> (bool, bool) {
        (self.u.is_some(), self.v.is_some())
    }

    /// Carry each periodic coordinate toward the trim's chart extent.
    fn fold(self, mut at: Point2, low: Point2, high: Point2) -> Point2 {
        let fold = |x: f64, lo: f64, hi: f64, period: f64| -> f64 {
            let mut x = x;
            while x < lo && x + period <= hi + period {
                x += period;
                if x >= lo {
                    break;
                }
            }
            while x > hi && x - period >= lo - period {
                x -= period;
                if x <= hi {
                    break;
                }
            }
            x
        };
        if let Some(period) = self.u
            && low.x.is_finite()
        {
            at.x = fold(at.x, low.x, high.x, period);
        }
        if let Some(period) = self.v
            && low.y.is_finite()
        {
            at.y = fold(at.y, low.y, high.y, period);
        }
        at
    }
}

/// Fold a chart point toward the rings' own window, one period at a time.
///
/// Projection and intersection answer parameters in a surface's principal
/// range, but a face's trim may live in any window of a periodic chart: a
/// band anchored where its rings happened to start. The trim tests compare
/// against the rings, so the point folds to them, not the other way round.
pub(crate) fn fold_toward_rings(periods: Periods, rings: &[Vec<Point2>], at: Point2) -> Point2 {
    if periods.u.is_none() && periods.v.is_none() {
        return at;
    }
    let (mut low, mut high) = (
        Point2::new(f64::INFINITY, f64::INFINITY),
        Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for q in rings.iter().flatten() {
        low = Point2::new(low.x.min(q.x), low.y.min(q.y));
        high = Point2::new(high.x.max(q.x), high.y.max(q.y));
    }
    let at = periods.fold(at, low, high);
    // The window alone cannot say which side of a seam a point is on when
    // the seam runs diagonally round (a band opened along the widest gap
    // its mesh left): both a point and its copy a period over lie within
    // the rings' extent, only one inside them. Nor which turn of a strip
    // winding round many times (a thread's flank on its drum): every copy
    // of the point a whole period over within the strip's extent is a
    // candidate, and one of them lies on the strip. The one inside is the
    // face's, the nearest first.
    if !inside_boundary(rings, at) {
        // The whole periods that carry `x` into [lo, hi], and one further
        // either way, nearest first; none where the extent is not finite.
        let turns = |x: f64, lo: f64, hi: f64, period: f64| -> Vec<f64> {
            if !(lo.is_finite() && hi.is_finite()) {
                return Vec::new();
            }
            let first = ((lo - x) / period).ceil() - 1.0;
            let last = ((hi - x) / period).floor() + 1.0;
            if !(first.is_finite() && last.is_finite()) || last - first > 4096.0 {
                return vec![-1.0, 1.0];
            }
            #[allow(clippy::cast_possible_truncation, reason = "at most 4096 turns")]
            let (first, last) = (first as i64, last as i64);
            #[allow(clippy::cast_precision_loss, reason = "at most 4096 turns")]
            let mut all: Vec<f64> = (first..=last)
                .filter(|k| *k != 0)
                .map(|k| k as f64)
                .collect();
            all.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
            all
        };
        // Both coordinates at once too: a trim lying a turn over in both
        // directions (a patch drawn diagonally across both seams) holds
        // the point only shifted along both.
        let along = |period: Option<f64>, x: f64, lo: f64, hi: f64| -> Vec<f64> {
            let mut all = vec![0.0];
            if let Some(p) = period {
                all.extend(turns(x, lo, hi, p).into_iter().map(|k| k * p));
            }
            all
        };
        let (us, vs) = (
            along(periods.u, at.x, low.x, high.x),
            along(periods.v, at.y, low.y, high.y),
        );
        let mut shifts: Vec<(f64, f64)> = if us.len().saturating_mul(vs.len()) <= 4096 {
            us.iter()
                .flat_map(|du| vs.iter().map(move |dv| (*du, *dv)))
                .filter(|(du, dv)| *du != 0.0 || *dv != 0.0)
                .collect()
        } else {
            us.iter()
                .map(|du| (*du, 0.0))
                .chain(vs.iter().map(|dv| (0.0, *dv)))
                .filter(|(du, dv)| *du != 0.0 || *dv != 0.0)
                .collect()
        };
        let turns_of = |(du, dv): (f64, f64)| {
            let k = |d: f64, period: Option<f64>| period.map_or(0.0, |p| (d / p).abs());
            k(du, periods.u) + k(dv, periods.v)
        };
        shifts.sort_by(|a, b| turns_of(*a).total_cmp(&turns_of(*b)));
        if let Some(inside) = shifts
            .into_iter()
            .map(|(du, dv)| Point2::new(at.x + du, at.y + dv))
            .find(|q| inside_boundary(rings, *q))
        {
            return inside;
        }
    }
    at
}

/// The chart point `at` carried by whole periods toward `rings`, a face's
/// trim as [`ogeom_mesh::face_boundary`] draws it, as classification
/// carries the points it places: `periods` are what the chart comes back
/// on itself by, as [`ogeom_mesh::chart_periods`] reads its surface's.
///
/// A projection or a pcurve answers a parameter where its surface or the
/// file states it, and a face's rings may stand any whole number of
/// periods from there: across the join of a band, or of a patch closing on
/// itself without repeating. The point is carried into the rings' extent,
/// and where it is not inside them there, to the nearest copy a whole
/// period over in either direction or both that is; where none is, it is
/// left in the extent.
#[must_use]
pub fn carried_to_rings(
    periods: (Option<f64>, Option<f64>),
    rings: &[Vec<Point2>],
    at: Point2,
) -> Point2 {
    fold_toward_rings(
        Periods {
            u: periods.0,
            v: periods.1,
        },
        rings,
        at,
    )
}

/// [`fold_toward_rings`], and where the point folds outside them on a
/// revolution, its other place in the chart.
///
/// A profile crossing the axis (a whole circle revolved) covers its surface
/// twice: the point at `(u, v)` is also at `u` a half turn over, on the
/// profile's far side. A projection or a crossing answers either, and a face
/// using one half of the profile holds only one of them.
fn place_on_rings(
    surface: &ogeom_geom::SurfaceGeometry,
    periods: Periods,
    rings: &[Vec<Point2>],
    at: Point2,
    tol: Tolerances,
) -> Point2 {
    let folded = fold_toward_rings(periods, rings, at);
    if !matches!(surface, ogeom_geom::SurfaceGeometry::Revolution(_))
        || inside_boundary(rings, folded)
    {
        return folded;
    }
    revolution_twin(surface, at, tol)
        .map(|q| fold_toward_rings(periods, rings, q))
        .filter(|q| inside_boundary(rings, *q))
        .unwrap_or(folded)
}

/// The other chart place of the point at `at` on a revolution whose
/// profile passes through it twice: `u` a half turn over, on the profile's
/// far side. `None` on any other surface, or where the profile does not
/// reach the point there.
fn revolution_twin(
    surface: &ogeom_geom::SurfaceGeometry,
    at: Point2,
    tol: Tolerances,
) -> Option<Point2> {
    use ogeom_geom::Surface as _;
    let ogeom_geom::SurfaceGeometry::Revolution(revolution) = surface else {
        return None;
    };
    let point = surface.point_at(at.x, at.y, tol).ok()?;
    let ((u0, u1), _) = surface.domain();
    let half = core::f64::consts::PI;
    // A whole turn's chart takes the half turn over in whichever period
    // the point was given in.
    let u = if surface.is_periodic_u() {
        at.x + half
    } else {
        [at.x + half, at.x - half]
            .into_iter()
            .find(|u| *u >= u0 - tol.angular() && *u <= u1 + tol.angular())?
    };
    let back = ogeom_math::Transform::rotation(revolution.axis(), -u).apply(point);
    let found = crate::measure::project_on_curve(revolution.curve(), back, 64, tol).ok()?;
    (found.distance <= tol.confusion()).then(|| Point2::new(u, found.parameter))
}

/// A distance of `reach` in space about a chart point, read in the chart.
///
/// Each chart direction keeps its own scale, the length of the surface's
/// tangent along it: near a sphere's pole a step in `u` covers a sliver of
/// the space a step in `v` does, and one scale for both would either miss
/// rings along `v` or reach far past them across it. A chart step
/// `(du, dv)` is within the band when `(du * su, dv * sv)` is within
/// `reach`. Where both tangents vanish (a cone's apex) no chart distance
/// corresponds to a spatial one, and the band covers the whole
/// neighbourhood rather than closing to nothing.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ChartBand {
    reach: f64,
    su: f64,
    sv: f64,
}

impl ChartBand {
    /// The widest the band reaches along any chart direction, in chart
    /// units.
    pub(crate) fn radius(self) -> f64 {
        let scale = self.su.min(self.sv);
        if scale <= 0.0 {
            f64::INFINITY
        } else {
            self.reach / scale
        }
    }

    /// Whether a ring passes within the band about `p`.
    pub(crate) fn meets_ring(self, ring: &[Point2], p: Point2) -> bool {
        if self.su <= 0.0 && self.sv <= 0.0 {
            return true;
        }
        let scaled = |q: Point2| Point2::new((q.x - p.x) * self.su, (q.y - p.y) * self.sv);
        // Reject only beyond twice the reach, where squaring a coordinate
        // cannot underflow or round the distance back into the band.
        let limit = (2.0 * self.reach).max(f64::MIN_POSITIVE.sqrt());
        let Some(&first) = ring.first() else {
            return false;
        };
        let mut a = scaled(first);
        for &q in ring[1..].iter().chain([&first]) {
            let b = scaled(q);
            if segment_meets_band(a, b, self.reach, limit) {
                return true;
            }
            a = b;
        }
        false
    }

    /// Whether any of the rings passes within the band about `p`.
    pub(crate) fn meets_rings(self, rings: &[Vec<Point2>], p: Point2) -> bool {
        rings.iter().any(|ring| self.meets_ring(ring, p))
    }
}

/// The band a distance of `reach` in space makes about `(u, v)` in the
/// chart, scaled by the surface's tangents there.
pub(crate) fn parametric_band(
    surface: &ogeom_geom::SurfaceGeometry,
    at: (f64, f64),
    reach: f64,
    tol: Tolerances,
) -> ChartBand {
    use ogeom_geom::Surface;
    let Ok((du, dv)) = surface.d1_at(at.0, at.1, tol) else {
        return ChartBand {
            reach,
            su: 1.0,
            sv: 1.0,
        };
    };
    // A tangent shorter than the confusion distance is a collapsed one.
    let scale = |t: ogeom_math::Vector| {
        let m = t.magnitude();
        if m <= tol.confusion() { 0.0 } else { m }
    };
    ChartBand {
        reach,
        su: scale(du),
        sv: scale(dv),
    }
}

/// Whether the box kept for a face on `surface` is found exactly, not
/// from a mesh.
fn closed_form(surface: &ogeom_geom::SurfaceGeometry) -> bool {
    use ogeom_geom::SurfaceGeometry as S;
    matches!(
        surface,
        S::Plane(_) | S::Cylinder(_) | S::Cone(_) | S::Sphere(_) | S::Torus(_)
    )
}

/// Whether the segment from `a` to `b` passes through the box, by slabs.
/// Faces' bounds in a tree, for the faces a segment or a point may meet
/// without asking each face's bound.
///
/// Each node's box is the union of its children's. [`segment_meets`] and
/// [`Aabb::contains`] are monotone in the box: a box inside another gives
/// a slab interval inside the other's, rounded alike, and passes every
/// comparison the larger passes. So a node whose box a segment or point
/// does not meet holds no face's bound that it meets, and every face the
/// test would pass is among the candidates; a bound with a coordinate that
/// is not finite, outside that ordering, is always a candidate. Callers
/// still ask each candidate's own bound, in the faces' order, so they ask
/// exactly what they asked of every face, of the same faces, in the same
/// order.
#[derive(Debug)]
struct FaceBoxes {
    nodes: Vec<BoxNode>,
    /// The faces with a bound, ordered so that each leaf holds a run.
    order: Vec<u32>,
    /// The faces whose bound has a coordinate that is not finite.
    always: Vec<u32>,
}

/// A node of [`FaceBoxes`]: its box, and either its two children or the
/// run of `order` it holds.
#[derive(Debug, Clone, Copy)]
struct BoxNode {
    bound: Aabb,
    children: Option<(u32, u32)>,
    run: (u32, u32),
}

/// The most faces a leaf of [`FaceBoxes`] holds.
const LEAF_FACES: usize = 8;

impl FaceBoxes {
    fn of(bounds: &[Aabb]) -> Self {
        let finite = |b: &Aabb| {
            b.low()
                .zip(b.high())
                .is_some_and(|(l, h)| [l.x, l.y, l.z, h.x, h.y, h.z].iter().all(|c| c.is_finite()))
        };
        let mut order = Vec::new();
        let mut always = Vec::new();
        for (k, b) in bounds.iter().enumerate() {
            let k = u32::try_from(k).unwrap_or(u32::MAX);
            if finite(b) {
                order.push(k);
            } else if !b.is_empty() {
                always.push(k);
            }
        }
        let mut tree = Self {
            nodes: Vec::new(),
            order,
            always,
        };
        if !tree.order.is_empty() {
            tree.split(bounds, 0, tree.order.len());
        }
        tree
    }

    /// The node over `order[from..to]`, split at the median of the boxes'
    /// middles along their widest spread; its index.
    fn split(&mut self, bounds: &[Aabb], from: usize, to: usize) -> u32 {
        let middle = |k: u32| bounds[k as usize].centre().unwrap_or(Point::ORIGIN);
        let bound = self.order[from..to]
            .iter()
            .fold(Aabb::EMPTY, |b, &k| b.union(&bounds[k as usize]));
        let at = u32::try_from(self.nodes.len()).unwrap_or(u32::MAX);
        let run = (
            u32::try_from(from).unwrap_or(u32::MAX),
            u32::try_from(to).unwrap_or(u32::MAX),
        );
        self.nodes.push(BoxNode {
            bound,
            children: None,
            run,
        });
        if to - from <= LEAF_FACES {
            return at;
        }
        let spread = self.order[from..to]
            .iter()
            .fold(Aabb::EMPTY, |b, &k| b.with_point(middle(k)))
            .size();
        let axis = if spread.x >= spread.y && spread.x >= spread.z {
            0
        } else if spread.y >= spread.z {
            1
        } else {
            2
        };
        let key = |k: u32| {
            let m = middle(k);
            [m.x, m.y, m.z][axis]
        };
        let half = from + (to - from) / 2;
        self.order[from..to].select_nth_unstable_by(half - from, |&a, &b| {
            key(a).total_cmp(&key(b)).then(a.cmp(&b))
        });
        let left = self.split(bounds, from, half);
        let right = self.split(bounds, half, to);
        self.nodes[at as usize].children = Some((left, right));
        at
    }

    /// The faces whose bound the test may pass, in the faces' order.
    fn candidates(&self, meets: impl Fn(&Aabb) -> bool) -> Vec<usize> {
        let mut out: Vec<usize> = self.always.iter().map(|&k| k as usize).collect();
        if !self.nodes.is_empty() {
            let mut stack = vec![0_u32];
            while let Some(n) = stack.pop() {
                let node = &self.nodes[n as usize];
                if !meets(&node.bound) {
                    continue;
                }
                match node.children {
                    Some((left, right)) => {
                        stack.push(right);
                        stack.push(left);
                    }
                    None => out.extend(
                        self.order[node.run.0 as usize..node.run.1 as usize]
                            .iter()
                            .map(|&k| k as usize),
                    ),
                }
            }
        }
        out.sort_unstable();
        out
    }

    /// The faces whose bound the segment from `a` to `b` may meet.
    fn meeting(&self, a: Point, b: Point) -> Vec<usize> {
        self.candidates(|bound| segment_meets(bound, a, b))
    }

    /// The faces whose bound may hold `point`.
    fn holding(&self, point: Point) -> Vec<usize> {
        self.candidates(|bound| bound.contains(point))
    }
}

fn segment_meets(bound: &Aabb, a: Point, b: Point) -> bool {
    let (Some(low), Some(high)) = (bound.low(), bound.high()) else {
        return false;
    };
    let (mut enter, mut leave) = (0.0_f64, 1.0_f64);
    for (from, to, lo, hi) in [
        (a.x, b.x, low.x, high.x),
        (a.y, b.y, low.y, high.y),
        (a.z, b.z, low.z, high.z),
    ] {
        let d = to - from;
        if d.abs() <= f64::EPSILON * (from.abs() + to.abs() + 1.0) {
            if from < lo || from > hi {
                return false;
            }
            continue;
        }
        let (t0, t1) = ((lo - from) / d, (hi - from) / d);
        let (t0, t1) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
        enter = enter.max(t0);
        leave = leave.min(t1);
        if enter > leave {
            return false;
        }
    }
    true
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;

    /// The chord `solid` is classified at under `tol`.
    fn sized_chord_of(model: &Model, solid: &Shape, tol: Tolerances) -> f64 {
        SolidBoundary::at_its_size(
            model,
            |chord| SolidBoundary::of_kept(model, solid, chord, false, tol),
            tol,
        )
        .unwrap()
        .prepared
        .ring_chord
    }

    /// A torus built at radii 30 and 10 and shrunk a hundred thousand
    /// times by its placement is classified at the chord it is unshrunk:
    /// its rings are drawn in its own frame, where it is as large as ever.
    /// One built at radii 3e-4 and 1e-4 is classified at a finer chord, and
    /// grown a hundred thousand times by its placement, at that chord to a
    /// thousandth: the grown faces' boxes are found again from the
    /// geometry, a little wider than the boxes the model keeps.
    #[test]
    fn the_sized_chord_is_read_in_the_faces_own_frames() {
        let t = Tolerances::millimetres();
        let scaled = |model: &mut Model, solid: &Shape, by: f64| {
            let by = ogeom_math::Transform::scaling(Point::ORIGIN, by, t).unwrap();
            crate::transformed(model, solid, by).unwrap().shape
        };
        let mut model = Model::new();
        let large = crate::make_torus(&mut model, ogeom_math::Frame::WORLD, 30.0, 10.0, t)
            .unwrap()
            .shape;
        let shrunk = scaled(&mut model, &large, 1e-5);
        assert_eq!(sized_chord_of(&model, &large, t), exact_ring_chord(t));
        assert_eq!(sized_chord_of(&model, &shrunk, t), exact_ring_chord(t));
        let small = crate::make_torus(&mut model, ogeom_math::Frame::WORLD, 3e-4, 1e-4, t)
            .unwrap()
            .shape;
        let grown = scaled(&mut model, &small, 1e5);
        let fine = sized_chord_of(&model, &small, t);
        assert!(fine < 2e-2 * exact_ring_chord(t), "{fine}");
        let grown = sized_chord_of(&model, &grown, t);
        assert!(
            (grown - fine).abs() <= 1e-3 * fine,
            "{grown} against {fine}"
        );
    }

    /// A ball of radius 1 is classified at ten thousand confusion distances
    /// of the tolerances it is asked at, read at the model's scale or
    /// loosened a thousand times: its size is a length in the model's
    /// unit, not a count of confusion distances.
    #[test]
    fn an_ordinary_ball_keeps_the_ordinary_chord_at_loosened_tolerances() {
        let t = Tolerances::millimetres();
        let mut model = Model::new();
        let ball = crate::make_sphere(&mut model, ogeom_math::Frame::WORLD, 1.0, t)
            .unwrap()
            .shape;
        for tol in [t, t.read_at(1e-3).unwrap()] {
            assert_eq!(sized_chord_of(&model, &ball, tol), exact_ring_chord(tol));
        }
    }

    #[test]
    fn the_closing_segment_counts_at_the_scaled_band_limit() {
        let ring = [
            Point2::new(1.0, -4.0),
            Point2::new(8.0, 0.0),
            Point2::new(1.0, 4.0),
        ];
        let band = ChartBand {
            reach: 0.5,
            su: 0.5,
            sv: 2.0,
        };
        // Only the last-to-first segment comes within half a unit.
        let origin = Point2::new(0.0, 0.0);
        assert!(band.meets_ring(&ring, origin));
        assert!(
            !ChartBand {
                reach: 0.5_f64.next_down(),
                ..band
            }
            .meets_ring(&ring, origin)
        );
    }

    /// The tree's candidates hold every face whose bound a segment or a
    /// point meets, in the faces' order: on boxes of every size scattered
    /// by a fixed generator, among them empty ones, flat ones and one with
    /// a coordinate that is not finite, against segments short and long,
    /// along an axis and not, and points on box faces.
    #[test]
    fn face_boxes_hold_every_bound_a_probe_meets() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut step = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            u32::try_from(state >> 40).unwrap()
        };
        let unit = |n: u32| f64::from(n) / f64::from(1_u32 << 24);
        let mut bounds = Vec::new();
        for k in 0..600 {
            let low = Point::new(
                unit(step()) * 100.0,
                unit(step()) * 100.0,
                unit(step()) * 100.0,
            );
            let size = if k % 50 == 0 {
                0.0
            } else {
                unit(step()) * 20.0
            };
            let high = Point::new(low.x + size, low.y + unit(step()) * 20.0, low.z);
            bounds.push(if k % 97 == 0 {
                Aabb::EMPTY
            } else {
                Aabb::of_corners(low, high)
            });
        }
        bounds.push(Aabb::of_corners(
            Point::new(f64::NAN, 0.0, 0.0),
            Point::new(1.0, 1.0, 1.0),
        ));
        let tree = FaceBoxes::of(&bounds);
        for _ in 0..400 {
            let a = Point::new(
                unit(step()) * 120.0 - 10.0,
                unit(step()) * 120.0 - 10.0,
                unit(step()) * 120.0 - 10.0,
            );
            let b = if unit(step()) < 0.3 {
                Point::new(a.x, a.y, unit(step()) * 120.0 - 10.0)
            } else {
                Point::new(
                    unit(step()) * 120.0 - 10.0,
                    unit(step()) * 120.0 - 10.0,
                    unit(step()) * 120.0 - 10.0,
                )
            };
            let along = tree.meeting(a, b);
            assert!(along.windows(2).all(|w| w[0] < w[1]));
            for (k, bound) in bounds.iter().enumerate() {
                if segment_meets(bound, a, b) {
                    assert!(
                        along.binary_search(&k).is_ok(),
                        "face {k} missed by {a:?}-{b:?}"
                    );
                }
            }
            let pick = usize::try_from(step() % 600).unwrap();
            let at = bounds[pick].high().unwrap_or(a);
            let held = tree.holding(at);
            assert!(held.windows(2).all(|w| w[0] < w[1]));
            for (k, bound) in bounds.iter().enumerate() {
                if bound.contains(at) {
                    assert!(held.binary_search(&k).is_ok(), "face {k} missed at {at:?}");
                }
            }
        }
    }

    /// A strip winding fourteen turns up a drum, as a thread's flank does,
    /// unrolled in the drum's chart: a parallelogram rising 0.7 a turn,
    /// 0.2 high. A point on the strip near its top, named in the chart's
    /// first turn, is the same point thirteen turns over, and that copy is
    /// the one inside the ring.
    #[test]
    fn a_point_on_a_strip_winding_many_turns_folds_onto_its_own_turn() {
        use core::f64::consts::TAU;
        use ogeom_geom::{CylinderSurface, SurfaceGeometry};
        use ogeom_math::{Cylinder, Frame};
        let t = Tolerances::millimetres();
        let drum: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 1.6, t).unwrap(), (-10.0, 10.0))
                .unwrap()
                .into();
        let (turns, rise, height) = (14.0, 0.7, 0.2);
        let (u0, u1) = (0.3, 0.3 + turns * TAU);
        let v = |u: f64| -5.0 + (u - u0) / TAU * rise;
        let ring = vec![
            Point2::new(u0, v(u0)),
            Point2::new(u1, v(u1)),
            Point2::new(u1, v(u1) + height),
            Point2::new(u0, v(u0) + height),
        ];
        let rings = vec![ring];
        // On the strip in its thirteenth turn, a tenth of its height up.
        let on = 0.3 + 13.5 * TAU;
        let here = Point2::new(on, v(on) + height * 0.1);
        assert!(inside_boundary(&rings, here));
        let named = Point2::new(here.x - 13.0 * TAU, here.y);
        let folded = fold_toward_rings(Periods::of(&drum, T), &rings, named);
        assert!(inside_boundary(&rings, folded), "{folded:?}");
        assert!(
            (folded.x - here.x).abs() < 1e-9,
            "{folded:?} against {here:?}"
        );
        // Off the strip at that height in every turn: no copy is inside,
        // and the point comes back as it was asked.
        let off = Point2::new(named.x + 0.5 * TAU, named.y);
        let kept = fold_toward_rings(Periods::of(&drum, T), &rings, off);
        assert!(!inside_boundary(&rings, kept));
    }

    /// A thin strip on a torus's chart rising 1.5 along `v` for each unit
    /// along `u`, a turn and one more long in `u`, so over 2 turns in `v`:
    /// no two of its points are one point of the torus (that would take a
    /// shift of two turns in `u`). A point near its top end, named two
    /// periods lower (a turn less in both directions), lies inside the
    /// strip's extent but off the strip, and so does every copy of it a
    /// whole number of turns over in one direction alone: only the copy a
    /// turn over in both lies on the strip.
    #[test]
    fn a_point_a_turn_over_in_both_directions_folds_onto_its_strip() {
        use core::f64::consts::TAU;
        use ogeom_geom::{SurfaceGeometry, TorusSurface};
        use ogeom_math::{Frame, Torus};
        let t = Tolerances::millimetres();
        let torus: SurfaceGeometry =
            TorusSurface::new(Torus::new(Frame::WORLD, 10.0, 3.0, t).unwrap()).into();
        let (a, c, slope, half) = (0.4, 0.2, 1.5, 0.1);
        let length = TAU + 1.0;
        let v = |u: f64| slope * u + c;
        let rings = vec![vec![
            Point2::new(a, v(a) - half),
            Point2::new(a + length, v(a + length) - half),
            Point2::new(a + length, v(a + length) + half),
            Point2::new(a, v(a) + half),
        ]];
        let on = a + length - 0.3;
        let here = Point2::new(on, v(on));
        assert!(inside_boundary(&rings, here));
        let named = Point2::new(here.x - TAU, here.y - TAU);
        for (du, dv) in [(0.0, 0.0), (TAU, 0.0), (0.0, TAU), (2.0 * TAU, 0.0)] {
            let q = Point2::new(named.x + du, named.y + dv);
            assert!(!inside_boundary(&rings, q), "{q:?}");
        }
        let folded = fold_toward_rings(Periods::of(&torus, T), &rings, named);
        assert!(
            (folded.x - here.x).abs() < 1e-9 && (folded.y - here.y).abs() < 1e-9,
            "{folded:?} against {here:?}"
        );
    }

    /// A drum converted to a B-spline closes in `u` without repeating, and
    /// the ring walk wraps across that join as it does a periodic one: a
    /// quarter of the wall drawn a turn over, at `u` in [1, 1.25] of the
    /// patch's [0, 1]. A projection names the point at `u` = 0.1, which is
    /// the ring's at 1.1.
    #[test]
    fn a_point_on_a_closed_patch_is_placed_a_turn_over_onto_its_ring() {
        use ogeom_geom::{CylinderSurface, Surface as _, SurfaceGeometry};
        use ogeom_math::{Cylinder, Frame};
        let drum: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 2.0, T).unwrap(), (0.0, 5.0))
                .unwrap()
                .into();
        let patch: SurfaceGeometry = drum.to_bspline(T).unwrap().into();
        assert_eq!(patch.domain(), ((0.0, 1.0), (0.0, 1.0)));
        assert!(!patch.is_periodic_u() && patch.is_closed_u(T));
        let rings = vec![vec![
            Point2::new(1.0, 0.2),
            Point2::new(1.25, 0.2),
            Point2::new(1.25, 0.8),
            Point2::new(1.0, 0.8),
        ]];
        let placed = place_on_rings(
            &patch,
            Periods::of(&patch, T),
            &rings,
            Point2::new(0.1, 0.5),
            T,
        );
        assert!(
            (placed.x - 1.1).abs() < 1e-12 && (placed.y - 0.5).abs() < 1e-12,
            "{placed:?}"
        );
        assert!(inside_boundary(&rings, placed));
    }
    use crate::make_box;
    use ogeom_math::Frame;
    use ogeom_topo::{ShapeType, explore_unique};

    const T: Tolerances = Tolerances::millimetres();

    fn fine() -> Deflection {
        Deflection {
            chord: 1e-3,
            angular: 0.05,
            ..Deflection::default()
        }
    }

    #[test]
    fn a_point_inside_a_box_is_inside_it() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();

        for p in [
            Point::new(1.0, 1.0, 1.0),
            Point::new(0.1, 0.1, 0.1),
            Point::new(1.9, 1.9, 1.9),
        ] {
            assert_eq!(
                classify_in_solid(&model, &built.shape, p, fine(), T).unwrap(),
                Containment::In,
                "{p:?} should be inside"
            );
        }
    }

    /// A box with a spherical void bounded by a sphere's face turned inside
    /// out: a point in the void is out of the material, exactly and by mesh.
    #[test]
    fn a_point_in_a_spherical_void_is_outside_the_material() {
        let mut model = Model::new();
        let corner = Frame::new(
            Point::new(-20.0, -20.0, -20.0),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let block = make_box(&mut model, corner, (40.0, 40.0, 40.0), T).unwrap();
        let ball = crate::make_sphere(&mut model, Frame::WORLD, 10.0, T).unwrap();
        let outer = explore_unique(&model, &block.shape, ShapeType::Shell).unwrap()[0].clone();
        let skin = explore_unique(&model, &ball.shape, ShapeType::Face).unwrap()[0].clone();
        let void = model.add_shell(&[skin.reversed()]).unwrap();
        let holed = crate::make_solid(&mut model, &[outer, void]).unwrap().shape;
        for (p, want) in [
            (Point::new(0.0, 0.0, 0.0), Containment::Out),
            (Point::new(3.0, 3.0, 3.0), Containment::Out),
            (Point::new(-3.0, -3.0, -3.0), Containment::Out),
            (Point::new(15.0, 0.0, 0.0), Containment::In),
        ] {
            assert_eq!(
                classify_in_solid_exact(&model, &holed, p, T).unwrap(),
                want,
                "{p:?}"
            );
            assert_eq!(
                classify_in_solid(&model, &holed, p, fine(), T).unwrap(),
                want,
                "{p:?}"
            );
        }
    }

    /// A sphere's cap whose rim runs half a millimetre from the pole: near
    /// the pole a step round the chart covers a twentieth of the space a
    /// step toward it does, and the boundary band is read in space along
    /// each, so points a tenth of a millimetre either side of the rim are in
    /// and out, and only a point within the band is on it.
    #[test]
    fn points_beside_a_rim_near_a_sphere_s_pole_are_in_or_out() {
        use core::f64::consts::TAU;
        let mut model = Model::new();
        let radius = 10.0;
        let sphere = ogeom_math::Sphere::new(Frame::WORLD, radius, T).unwrap();
        let surface: ogeom_geom::SurfaceGeometry = ogeom_geom::SphereSurface::new(sphere).into();
        // The rim: the parallel at a polar distance of 0.5.
        let height = |off: f64| (radius * radius - off * off).sqrt();
        let rim_frame = Frame::new(
            Point::new(0.0, 0.0, height(0.5)),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let circle = ogeom_math::Circle::new(rim_frame, 0.5, T).unwrap();
        let start = crate::make_vertex(&mut model, Point::new(0.5, 0.0, height(0.5))).shape;
        let rim = crate::make_edge_between(
            &mut model,
            ogeom_geom::CircleCurve::new(circle).into(),
            (0.0, TAU),
            &start,
            &start,
            T,
        )
        .unwrap()
        .shape;
        let top = crate::make_vertex(&mut model, Point::new(0.0, 0.0, radius)).shape;
        let mut data = ogeom_topo::EdgeData::new();
        data.degenerate = true;
        let pole = model.add_edge(data, &[top.clone(), top]).unwrap();
        let cap = crate::make_revolution_band(&mut model, &surface, &rim, &pole, T).unwrap();
        // The side probe's own resolution: a chord of a hundredth.
        let deflection = Deflection {
            chord: 1e-2,
            ..Deflection::default()
        };
        // Across the rim, on the side away from the seam.
        let at = |off: f64| Point::new(-off, 0.0, height(off));
        for (off, want) in [
            (0.4, Containment::In),
            (0.45, Containment::In),
            (0.5, Containment::On),
            (0.505, Containment::On),
            (0.55, Containment::Out),
            (0.6, Containment::Out),
        ] {
            assert_eq!(
                classify_on_face(&model, &cap, at(off), deflection, T).unwrap(),
                want,
                "{off} from the pole"
            );
        }
    }

    #[test]
    fn a_point_outside_a_box_is_outside_it() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();

        for p in [
            Point::new(3.0, 1.0, 1.0),
            Point::new(-1.0, 1.0, 1.0),
            Point::new(1.0, 1.0, -0.5),
            Point::new(-5.0, -5.0, -5.0),
        ] {
            assert_eq!(
                classify_in_solid(&model, &built.shape, p, fine(), T).unwrap(),
                Containment::Out,
                "{p:?} should be outside"
            );
        }
    }

    #[test]
    fn a_point_on_a_boxs_face_is_on_it_rather_than_forced_to_a_side() {
        // The case a two-valued classifier has to guess at, and the case a
        // boolean spends all its time in.
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();

        for p in [
            Point::new(1.0, 1.0, 0.0), // face centre
            Point::new(0.0, 1.0, 1.0), // another face
            Point::new(2.0, 2.0, 1.0), // an edge
            Point::ORIGIN,             // a vertex
            Point::new(2.0, 2.0, 2.0), // the far vertex
        ] {
            assert_eq!(
                classify_in_solid(&model, &built.shape, p, fine(), T).unwrap(),
                Containment::On,
                "{p:?} should be on the boundary"
            );
        }
    }

    #[test]
    fn a_ray_along_a_grid_of_edges_does_not_defeat_the_classifier() {
        // A box tessellated into two triangles per face has a diagonal across
        // every face and an edge along every side. An axis-aligned ray from the
        // centre runs straight into a face centre; a diagonal one can run along
        // a triangle edge. The retry is what makes either survivable.
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();

        // The centre of a cube: every axis-aligned ray hits a face centre, and
        // the main diagonal goes through a vertex.
        assert_eq!(
            classify_in_solid(&model, &built.shape, Point::new(1.0, 1.0, 1.0), fine(), T).unwrap(),
            Containment::In
        );
    }

    #[test]
    fn an_open_shell_has_no_inside() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
        let face = explore_unique(&model, &built.shape, ShapeType::Face).unwrap()[0].clone();
        assert!(classify_in_solid(&model, &face, Point::ORIGIN, fine(), T).is_err());
    }

    #[test]
    fn a_probe_redraws_a_resized_face_even_when_its_handles_match() {
        let kept = ProbeCache::new();
        let point = Point::new(1.5, 0.5, 0.0);
        // The first insert assigns the arena's scope. Branch after it so
        // both boxes reuse the same handles for different trims.
        let mut base = Model::new();
        let _ = base.add_point(Point::ORIGIN);
        let probe = |width| {
            let mut model = base.clone();
            let solid = make_box(&mut model, Frame::WORLD, (width, 1.0, 1.0), T)
                .unwrap()
                .shape;
            let face = explore_unique(&model, &solid, ShapeType::Face)
                .unwrap()
                .into_iter()
                .find(|f| {
                    model
                        .provenance_of(f)
                        .and_then(ogeom_core::Provenance::role)
                        == Some(crate::primitive::roles::FACE_MIN_Z)
                })
                .unwrap();
            let boundary = crate::check::probe_boundary(&model, &solid, T)
                .unwrap()
                .keeping(&model, &kept)
                .unwrap();
            let id = model.node(&face).unwrap().data().as_face().unwrap().surface;
            let surface = model.geometry().surface(id).unwrap();
            let uv = ogeom_geom::project_on_surface(surface, point, 16, T)
                .unwrap()
                .parameters;
            let trim = boundary
                .probe_trim(&model, &face, surface, fine(), T)
                .unwrap();
            let at = trim.holds(&model, uv, T.confusion(), T).unwrap();
            boundary.keep_probe_trim(trim);
            (face, at)
        };
        let (face, at) = probe(2.0);
        assert_eq!(at, Containment::In);
        assert_eq!(probe(1.0), (face.clone(), Containment::Out));
        assert_eq!(probe(2.0), (face, Containment::In));
    }

    #[test]
    fn a_point_on_a_face_is_inside_its_trimming_or_not() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T).unwrap();
        // The face at z = 0, spanning x in [0, 2] and y in [0, 3]. Found by
        // the role make_box gave it, which is what provenance is for.
        let bottom = explore_unique(&model, &built.shape, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| {
                model
                    .provenance_of(f)
                    .and_then(ogeom_core::Provenance::role)
                    == Some(crate::primitive::roles::FACE_MIN_Z)
            })
            .expect("the box has a face at z = 0");

        assert_eq!(
            classify_on_face(&model, &bottom, Point::new(1.0, 1.5, 0.0), fine(), T).unwrap(),
            Containment::In
        );
        assert_eq!(
            classify_on_face(&model, &bottom, Point::new(5.0, 1.5, 0.0), fine(), T).unwrap(),
            Containment::Out,
            "on the surface's plane but outside the trimming"
        );
        assert_eq!(
            classify_on_face(&model, &bottom, Point::new(1.0, 1.5, 1.0), fine(), T).unwrap(),
            Containment::Out,
            "off the surface entirely"
        );
        assert_eq!(
            classify_on_face(&model, &bottom, Point::new(0.0, 1.5, 0.0), fine(), T).unwrap(),
            Containment::On,
            "on the trimming boundary"
        );
    }

    #[test]
    fn the_answers_invert_the_way_a_complement_does() {
        assert_eq!(Containment::In.inverted(), Containment::Out);
        assert_eq!(Containment::Out.inverted(), Containment::In);
        // A boundary belongs to both sides, so complementing leaves it alone.
        assert_eq!(Containment::On.inverted(), Containment::On);

        assert!(Containment::In.is_inside_or_on());
        assert!(Containment::On.is_inside_or_on());
        assert!(!Containment::Out.is_inside_or_on());
    }

    #[test]
    fn a_translated_box_classifies_the_same_way_translated_points() {
        let offset = Vector::new(10.0, -20.0, 30.0);
        let mut model = Model::new();
        let frame = Frame::new(Point::ORIGIN + offset, Direction::Z, Direction::X, T).unwrap();
        let built = make_box(&mut model, frame, (2.0, 2.0, 2.0), T).unwrap();

        assert_eq!(
            classify_in_solid(
                &model,
                &built.shape,
                Point::new(1.0, 1.0, 1.0) + offset,
                fine(),
                T
            )
            .unwrap(),
            Containment::In
        );
        assert_eq!(
            classify_in_solid(&model, &built.shape, Point::new(1.0, 1.0, 1.0), fine(), T).unwrap(),
            Containment::Out,
            "the untranslated point is nowhere near the translated box"
        );
    }

    #[test]
    fn the_exact_classifier_agrees_with_the_tessellated_one_on_a_box() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();

        for (p, want) in [
            (Point::new(1.0, 1.0, 1.0), Containment::In),
            (Point::new(0.1, 0.1, 0.1), Containment::In),
            (Point::new(3.0, 1.0, 1.0), Containment::Out),
            (Point::new(1.0, 1.0, -0.5), Containment::Out),
            (Point::new(-50.0, -50.0, -50.0), Containment::Out),
            (Point::new(1.0, 1.0, 0.0), Containment::On),
            (Point::new(2.0, 2.0, 1.0), Containment::On),
            (Point::ORIGIN, Containment::On),
        ] {
            assert_eq!(
                classify_in_solid_exact(&model, &built.shape, p, T).unwrap(),
                want,
                "{p:?}"
            );
        }
    }

    #[test]
    fn the_exact_classifier_resolves_what_the_deflection_band_cannot() {
        // The reason this function exists. A point a micron off a sphere's
        // wall is far inside any practical deflection band; the tessellated
        // classifier must say On, because against a mesh it genuinely cannot
        // tell. Against the true sphere the side is knowable, and known.
        let mut model = Model::new();
        let built = crate::make_sphere(&mut model, Frame::WORLD, 2.0, T).unwrap();

        let barely_in = Point::new(0.0, 0.0, 2.0 - 1e-5);
        let barely_out = Point::new(0.0, 0.0, 2.0 + 1e-5);

        assert_eq!(
            classify_in_solid(&model, &built.shape, barely_in, fine(), T).unwrap(),
            Containment::On,
            "the mesh cannot tell a micron from the wall"
        );
        assert_eq!(
            classify_in_solid_exact(&model, &built.shape, barely_in, T).unwrap(),
            Containment::In
        );
        assert_eq!(
            classify_in_solid_exact(&model, &built.shape, barely_out, T).unwrap(),
            Containment::Out
        );
        // Exactly on the wall: On, decided by projection, not by a ray.
        assert_eq!(
            classify_in_solid_exact(&model, &built.shape, Point::new(0.0, 0.0, 2.0), T).unwrap(),
            Containment::On
        );
    }

    #[test]
    fn the_exact_classifier_handles_a_cylinder_wall_and_caps() {
        let mut model = Model::new();
        let built = crate::make_cylinder(&mut model, Frame::WORLD, 1.5, 4.0, T).unwrap();

        for (p, want) in [
            (Point::new(0.0, 0.0, 2.0), Containment::In),
            (Point::new(1.5 - 1e-5, 0.0, 2.0), Containment::In),
            (Point::new(1.5 + 1e-5, 0.0, 2.0), Containment::Out),
            (Point::new(0.3, 0.4, 4.0 - 1e-5), Containment::In),
            (Point::new(0.3, 0.4, 4.0 + 1e-5), Containment::Out),
            (Point::new(1.5, 0.0, 2.0), Containment::On),
            (Point::new(0.3, 0.4, 0.0), Containment::On),
        ] {
            assert_eq!(
                classify_in_solid_exact(&model, &built.shape, p, T).unwrap(),
                want,
                "{p:?}"
            );
        }
    }

    #[test]
    fn the_exact_classifier_walks_the_general_path_through_a_torus() {
        // No analytic ray/torus case exists, so every crossing here came from
        // the seeded Newton path, and a torus also puts the hole in the
        // middle, where a ray to the outside crosses the tube wall twice.
        let mut model = Model::new();
        let built = crate::make_torus(&mut model, Frame::WORLD, 3.0, 1.0, T).unwrap();

        for (p, want) in [
            (Point::new(3.0, 0.0, 0.0), Containment::In),
            (Point::new(3.0, 0.0, 0.9), Containment::In),
            (Point::ORIGIN, Containment::Out),
            (Point::new(3.0, 0.0, 1.5), Containment::Out),
            (Point::new(5.0, 5.0, 0.0), Containment::Out),
            (Point::new(3.0, 0.0, 1.0), Containment::On),
        ] {
            assert_eq!(
                classify_in_solid_exact(&model, &built.shape, p, T).unwrap(),
                want,
                "{p:?}"
            );
        }
    }

    #[test]
    fn the_exact_classifier_respects_a_placed_solid() {
        let offset = Vector::new(10.0, -20.0, 30.0);
        let mut model = Model::new();
        let frame = Frame::new(Point::ORIGIN + offset, Direction::Z, Direction::X, T).unwrap();
        let built = make_box(&mut model, frame, (2.0, 2.0, 2.0), T).unwrap();

        assert_eq!(
            classify_in_solid_exact(&model, &built.shape, Point::new(1.0, 1.0, 1.0) + offset, T)
                .unwrap(),
            Containment::In
        );
        assert_eq!(
            classify_in_solid_exact(&model, &built.shape, Point::new(1.0, 1.0, 1.0), T).unwrap(),
            Containment::Out
        );
    }

    #[test]
    fn the_exact_classifier_refuses_an_open_boundary() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
        let face = explore_unique(&model, &built.shape, ShapeType::Face).unwrap()[0].clone();
        assert!(classify_in_solid_exact(&model, &face, Point::ORIGIN, T).is_err());
    }

    #[test]
    fn distance_to_a_triangle_is_measured_from_the_nearest_part_of_it() {
        let t = [
            Point::ORIGIN,
            Point::new(1.0, 0.0, 0.0),
            Point::new(0.0, 1.0, 0.0),
        ];
        // Above the interior: the plane distance.
        assert!((distance_to_triangle(Point::new(0.25, 0.25, 2.0), t) - 2.0).abs() < 1e-12);
        // Beyond a vertex: the distance to that vertex.
        assert!((distance_to_triangle(Point::new(-3.0, 0.0, 0.0), t) - 3.0).abs() < 1e-12);
        // On it: nothing.
        assert!(distance_to_triangle(Point::new(0.25, 0.25, 0.0), t) < 1e-12);
    }

    /// A solid whose vertices stand one along each of the six ray
    /// directions from `apex`, about which it is convex: every ray from
    /// `apex` leaves through a vertex.
    fn every_ray_through_a_vertex(model: &mut Model, apex: Point) -> Shape {
        let positions: Vec<Point> = RAY_DIRECTIONS
            .iter()
            .map(|d| apex + Vector::new(d[0], d[1], d[2]))
            .collect();
        // The convex hull of the six directions, which the builder winds
        // outward.
        let hull: Vec<Vec<usize>> = [
            [3, 1, 4],
            [5, 2, 4],
            [5, 3, 4],
            [5, 3, 2],
            [0, 2, 4],
            [0, 1, 4],
            [0, 3, 2],
            [0, 3, 1],
        ]
        .map(Vec::from)
        .into();
        crate::make_polyhedron(model, &positions, &hull, T)
            .unwrap()
            .shape
    }

    /// No ray from a point inside a solid counts, each meeting a vertex;
    /// the winding number answers instead. The point is inside by
    /// construction, a third of a unit from every facet of the convex
    /// solid.
    #[test]
    fn a_point_every_ray_from_which_meets_a_vertex_is_read_by_its_winding_number() {
        let mut model = Model::new();
        let apex = Point::new(0.3, 0.2, 0.1);
        let solid = every_ray_through_a_vertex(&mut model, apex);

        let boundary = SolidBoundary::of(&model, &solid, T.confusion() * 1e4, T).unwrap();
        assert_eq!(boundary.cast(&model, apex, T).unwrap(), None);
        assert_eq!(boundary.holds(&model, apex, T).unwrap(), Containment::In);

        let meshed = SolidMesh::of(&model, &solid, fine(), T).unwrap();
        for d in RAY_DIRECTIONS {
            let ray = Direction::new(Vector::new(d[0], d[1], d[2]), T).unwrap();
            assert_eq!(count_crossings(&meshed.triangles, apex, ray, T), None);
        }
        assert_eq!(meshed.holds(apex, T).unwrap(), Containment::In);

        // A facet's centroid is on the boundary, whatever its rays meet.
        let [a, b, c] = [0, 1, 3].map(|i| {
            let d = RAY_DIRECTIONS[i];
            apex + Vector::new(d[0], d[1], d[2])
        });
        let on = Point::new(
            (a.x + b.x + c.x) / 3.0,
            (a.y + b.y + c.y) / 3.0,
            (a.z + b.z + c.z) / 3.0,
        );
        assert_eq!(boundary.holds(&model, on, T).unwrap(), Containment::On);
        assert_eq!(meshed.holds(on, T).unwrap(), Containment::On);
    }

    /// A winding mesh cancelled part way is not taken for a solid that
    /// will not mesh: the kept boundary reads the point once asked again.
    #[test]
    fn a_kept_boundary_asked_again_after_a_cancelled_winding_mesh_reads_the_point() {
        let mut model = Model::new();
        let apex = Point::new(0.3, 0.2, 0.1);
        let solid = every_ray_through_a_vertex(&mut model, apex);
        let chord = T.confusion() * 1e4;
        let boundary = SolidBoundary::of_kept(&model, &solid, chord, true, T).unwrap();

        let watch = ogeom_core::progress::Watch::new();
        watch.canceller().cancel();
        let read = ogeom_core::progress::watched(&watch, || boundary.wound(&model, apex, T));
        assert_eq!(read, None);

        let again = SolidBoundary::of_kept(&model, &solid, chord, true, T).unwrap();
        assert!(std::sync::Arc::ptr_eq(&again.prepared, &boundary.prepared));
        assert_eq!(again.wound(&model, apex, T), Some(Containment::In));
    }

    /// What a cancelled question was drawing of a kept boundary's faces is
    /// not kept: asked again, each face draws its rings, its holes' rings
    /// and its mesh's middles as a boundary never cancelled does.
    #[test]
    fn a_kept_boundary_asked_while_cancelled_draws_its_faces_again() {
        let mut model = Model::new();
        let rims = [(3.0, Direction::Z), (1.0, -Direction::Z)].map(|(r, z)| {
            let frame = ogeom_math::Frame::about(Point::new(0.0, 0.0, 0.0), z);
            let circle =
                ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, r, T).unwrap());
            let turn = (0.0, std::f64::consts::TAU);
            let edge = crate::make_edge(&mut model, circle.into(), turn, T).unwrap();
            crate::make_wire(&mut model, &[edge.shape], T)
                .unwrap()
                .shape
        });
        let floor = ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(ogeom_math::Frame::WORLD));
        let floor = crate::make_face(&mut model, floor.into(), &rims, T).unwrap();
        let up = Vector::new(0.0, 0.0, 2.0);
        let tube = crate::make_prism(&mut model, &floor.shape, up, T)
            .unwrap()
            .shape;
        let chord = T.confusion() * 1e4;
        let deflection = Deflection {
            chord,
            angular: 0.05,
            ..Deflection::default()
        };
        let watch = ogeom_core::progress::Watch::new();
        watch.canceller().cancel();
        let kept = || SolidBoundary::of_kept(&model, &tube, chord, true, T).unwrap();
        let cancelled = |e: Option<ogeom_core::OgeomError>| {
            assert!(
                matches!(e, Some(ogeom_core::OgeomError::Cancelled)),
                "{e:?}"
            );
        };

        let first = kept();
        // In the wall, halfway up.
        let inside = Point::new(2.0, 0.1, 1.0);
        ogeom_core::progress::watched(&watch, || {
            cancelled(first.holds(&model, inside, T).err());
            for face in &first.prepared.faces {
                cancelled(face.rings(&model, deflection, T).err());
                cancelled(face.fine_rings(&model, deflection, T).err());
                cancelled(face.middles(&model, deflection, T).err());
            }
        });

        let again = kept();
        assert!(std::sync::Arc::ptr_eq(&again.prepared, &first.prepared));
        let fresh = SolidBoundary::of(&model, &tube, chord, T).unwrap();
        let mut holes = 0;
        for (face, never) in again.prepared.faces.iter().zip(&fresh.prepared.faces) {
            if let Rings::Open { holes: drawn, .. } = face.rings(&model, deflection, T).unwrap() {
                for hole in drawn {
                    holes += 1;
                    ogeom_core::progress::watched(&watch, || {
                        cancelled(hole.ring(&model, &face.face, deflection, T).err());
                    });
                    let ring = hole.ring(&model, &face.face, deflection, T).unwrap();
                    assert!(ring.is_some_and(|ring| ring.len() > 3));
                }
            }
            never.fine_rings(&model, deflection, T).unwrap();
            face.fine_rings(&model, deflection, T).unwrap();
            let middles = face.middles(&model, deflection, T).unwrap();
            assert!(!middles.is_empty());
            assert_eq!(middles, never.middles(&model, deflection, T).unwrap());
        }
        assert_eq!(holes, 2, "each end of the tube has one hole");
        for (at, side) in [
            (inside, Containment::In),
            (Point::new(0.1, 0.2, 1.0), Containment::Out),
        ] {
            assert_eq!(again.holds(&model, at, T).unwrap(), side);
        }
    }

    /// A boundary kept for a solid whose faces had no kept box is prepared
    /// again once one of them has one, as a fresh one would be.
    #[test]
    fn a_boundary_kept_before_its_faces_boxes_is_prepared_again_after_them() {
        let mut model = Model::new();
        let solid = crate::make_cylinder(&mut model, ogeom_math::Frame::WORLD, 1.0, 2.0, T)
            .unwrap()
            .shape;
        let faces = ogeom_topo::explore_unique(&model, &solid, ShapeType::Face).unwrap();
        assert!(faces.iter().all(|f| model.face_bounds(f).is_none()));
        let chord = T.confusion() * 1e4;
        let kept = |model: &Model| SolidBoundary::of_kept(model, &solid, chord, false, T).unwrap();

        let before = kept(&model);
        assert!(std::sync::Arc::ptr_eq(
            &before.prepared,
            &kept(&model).prepared
        ));
        for face in &faces {
            crate::face_bounds(&model, face).unwrap();
        }
        let after = kept(&model);
        assert!(!std::sync::Arc::ptr_eq(&before.prepared, &after.prepared));
        let fresh = SolidBoundary::of(&model, &solid, chord, T).unwrap();
        assert!(after.prepared.same(&fresh.prepared));
        assert!(std::sync::Arc::ptr_eq(
            &after.prepared,
            &kept(&model).prepared
        ));
    }

    /// A boundary with a face missing winds a fraction of a turn about a
    /// point it half encloses, and two solids overlapping wind twice about
    /// their common part: neither is read as a side.
    #[test]
    fn an_open_or_doubled_boundary_is_not_read_by_its_winding_number() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
        let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
        let open = crate::make_shell(&mut model, &faces[1..]).unwrap().shape;
        let boundary = SolidBoundary::of_closed(&model, &open, T.confusion() * 1e4, T).unwrap();
        assert_eq!(boundary.wound(&model, Point::new(1.0, 1.0, 1.0), T), None);

        let moved = Frame::WORLD.with_origin(Point::new(1.0, 1.0, 1.0));
        let other = make_box(&mut model, moved, (2.0, 2.0, 2.0), T).unwrap();
        let both = crate::make_compound(&mut model, &[built.shape.clone(), other.shape])
            .unwrap()
            .shape;
        let boundary = SolidBoundary::of(&model, &both, T.confusion() * 1e4, T).unwrap();
        assert_eq!(boundary.wound(&model, Point::new(1.5, 1.5, 1.5), T), None);
        // Inside one of the two only, it winds once.
        assert_eq!(
            boundary.wound(&model, Point::new(0.5, 0.5, 0.5), T),
            Some(Containment::In)
        );
        assert_eq!(
            boundary.wound(&model, Point::new(3.5, 0.5, 0.5), T),
            Some(Containment::Out)
        );
    }

    #[test]
    fn an_unusable_deflection_is_refused() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
        let bad = Deflection {
            chord: f64::NAN,
            ..Deflection::default()
        };
        assert!(classify_in_solid(&model, &built.shape, Point::ORIGIN, bad, T).is_err());
    }

    /// A trim that is its chart box's sides answers every point as its rings
    /// do, and in space at the same chart place: on a turned spheroid (a
    /// surface of revolution, one ring, the chart window), a drum's side and
    /// a sphere's, against the same trim
    /// with the box left out, over a grid across three periods each way, a
    /// band of chart points hugging each side at the band's edge, and reaches
    /// from nothing to a tenth.
    #[test]
    fn a_trim_that_is_its_chart_box_answers_as_its_rings_do() {
        use ogeom_geom::{Curve, EllipseCurve};
        use ogeom_math::{Axis, Direction, Ellipse};
        let mut model = Model::new();
        // A half ellipse from pole to pole, 4 out and 3 up: no canonical
        // surface's profile, so its turn stays a surface of revolution.
        let frame = Frame::new(Point::ORIGIN, -Direction::Y, Direction::X, T).unwrap();
        let arc = Curve::Ellipse(EllipseCurve::new(Ellipse::new(frame, 4.0, 3.0, T).unwrap()));
        let half = core::f64::consts::FRAC_PI_2;
        let edge = crate::make_edge(&mut model, arc, (-half, half), T)
            .unwrap()
            .shape;
        let axis = Axis {
            location: Point::ORIGIN,
            direction: Direction::Z,
        };
        let ball = crate::make_revolution(&mut model, &edge, axis, core::f64::consts::TAU, T)
            .unwrap()
            .shape;
        assert!(
            ogeom_topo::explore_unique(&model, &ball, ShapeType::Face)
                .unwrap()
                .iter()
                .all(|f| matches!(
                    model.node(f).map(|n| n.data()),
                    Some(NodeData::Face(d)) if matches!(
                        model.geometry().surface(d.surface),
                        Some(ogeom_geom::SurfaceGeometry::Revolution(_))
                    )
                )),
            "the spheroid is a surface of revolution"
        );
        let drum = crate::make_cylinder(&mut model, Frame::WORLD, 3.0, 5.0, T)
            .unwrap()
            .shape;
        let sphere = crate::make_sphere(&mut model, Frame::WORLD, 2.0, T)
            .unwrap()
            .shape;
        let mut faces = ogeom_topo::explore_unique(&model, &ball, ShapeType::Face).unwrap();
        faces.extend(
            ogeom_topo::explore_unique(&model, &drum, ShapeType::Face)
                .unwrap()
                .into_iter()
                .filter(|f| {
                    matches!(
                        model.node(f).map(|n| n.data()),
                        Some(NodeData::Face(d)) if matches!(
                            model.geometry().surface(d.surface),
                            Some(ogeom_geom::SurfaceGeometry::Cylinder(_))
                        )
                    )
                }),
        );
        faces.extend(ogeom_topo::explore_unique(&model, &sphere, ShapeType::Face).unwrap());
        let mut windows = 0;
        let mut quick = 0_usize;
        for face in &faces {
            for chord in [0.1, 1e-3] {
                let deflection = Deflection {
                    chord,
                    ..Deflection::default()
                };
                let trim = FaceTrim::of(&model, face, deflection, T).unwrap();
                let Some(window) = trim.window else {
                    continue;
                };
                windows += 1;
                let full = FaceTrim {
                    window: None,
                    ..FaceTrim::of(&model, face, deflection, T).unwrap()
                };
                let (lo, hi) = (window.low, window.high);
                let (w, h) = (hi.x - lo.x, hi.y - lo.y);
                let mut points = Vec::new();
                for i in 0..=90 {
                    for j in 0..=90 {
                        points.push((
                            lo.x - w + 3.0 * w * f64::from(i) / 90.0,
                            lo.y - h + 3.0 * h * f64::from(j) / 90.0,
                        ));
                    }
                }
                // Hugging each side, from well in to a hair out, where the
                // band's edge falls.
                for k in 0..=400 {
                    let t = f64::from(k) / 400.0;
                    for d in [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 1e-4, 1e-6, 0.0, -1e-6] {
                        points.push((lo.x + d, lo.y + h * t));
                        points.push((hi.x - d, lo.y + h * t));
                        points.push((lo.x + w * t, lo.y + d));
                        points.push((lo.x + w * t, hi.y - d));
                    }
                }
                for reach in [0.0, 1e-7, 1e-3, 0.1] {
                    for &at in &points {
                        let fast = trim.holds(&model, at, reach, T).unwrap();
                        let slow = full.holds(&model, at, reach, T).unwrap();
                        assert_eq!(fast, slow, "{at:?} reach {reach}");
                        let fast = trim.holds_in_space(&model, at, reach, T).unwrap();
                        let slow = full.holds_in_space(&model, at, reach, T).unwrap();
                        assert_eq!(fast, slow, "{at:?} reach {reach} in space");
                        let folded = trim.rings.periods().fold(Point2::new(at.0, at.1), lo, hi);
                        let band =
                            parametric_band(trim.surface, at, reach + trim.deflection.chord, T);
                        quick += usize::from(window.clearly_inside(folded, band));
                    }
                }
            }
        }
        assert!(windows >= 4, "{windows} trims are their chart box");
        assert!(quick > 10_000, "{quick} answered from the box");
    }
}
