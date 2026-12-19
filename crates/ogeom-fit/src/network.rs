//! A network of B-spline patches fitted to a scan at once.
//!
//! The caller lays out the network: four-sided patches, each bounded by
//! curves drawn on the scan (a polyline, or a curve), a curve between two
//! patches shared by both. [`fit_network`] fits every patch to the points
//! in one least-squares system, in which:
//!
//! - **a shared curve is one set of poles.** Both patches' boundary rows
//!   are the same unknowns, and the corners where curves meet are one
//!   unknown each, so the patches meet exactly, with no gap to report but
//!   rounding.
//! - **a curve that is not a crease is held tangent, pole by pole.** Each
//!   pole of the curve and the poles beside it in the two patches are
//!   held on one line, at a ratio fixed along the curve:
//!   `B − L = λ (R − B)`. The cross derivatives of the two patches along
//!   the curve are then parallel everywhere, the same tangent plane on
//!   either side. The ratio is read off a fit without the constraints, as
//!   the ratio of the pole spacings either side, and is shared by every
//!   curve that runs straight on through a corner of four patches, which
//!   is what lets the constraints of the curves crossing there agree.
//! - **a corner of other than four patches is held tangent where it
//!   can be.** The triples hold the parameter lines that cross a curve to
//!   one direction on both sides of it. At a corner of three patches (or
//!   five, or six, or the point a three-sided patch's missing side shrinks
//!   to) the lines crossing a curve there lean one way on one side and the
//!   other way on the other, and no triple holds; tangency there needs the
//!   cross derivatives to differ by a multiple of the curve's own tangent,
//!   `D₁ + λ D₂ + γ T = 0`. At the corner that puts the curves' first poles
//!   in one plane, at ratios read off the fit without the constraints. A
//!   corner of an odd number of patches whose curves all run on to the
//!   network's border is first held with `λ` constant and `γ` linear along
//!   each whole curve: a cubic spline on the curve's knots, nought where it
//!   is nought at as many points as it has coefficients, an exact linear
//!   condition though not a pole-by-pole one. It binds each curve to a
//!   single cubic where `γ` is not nought at its knots. Otherwise, or
//!   where that misses the points, a corner is held by its spans: the knot
//!   past each curve's span next to the corner is doubled, that span is a
//!   quadratic, and `γ` is a quadratic over it with a double root at its
//!   far end and nought past it. Past that span the curve is held by the
//!   pole triples at its corner's ratio, so its far end may be on the
//!   border, a corner of four patches (an edge's fillet attached to a
//!   rounded box corner) or a junction, and spans raised there shrink the
//!   quadratic span. A junction pins the curve to its patch's knot
//!   spacings; the line through the junction is then held at the corner's
//!   ratio instead, tangent but not `C¹`. A curve may also run on to
//!   another corner held by its spans, which pins it to a second ratio:
//!   the first poles round a corner may be scaled to give its curves other
//!   ratios, so both corners are scaled to the geometric mean of the two,
//!   moved as little as closes every cycle of a corner's scales all of
//!   whose curves are asked a ratio. Where neither way meets the points, a
//!   corner of an odd number of patches, or an even number above four,
//!   whose curves each run on to the border or to another such corner has
//!   its gluing spread along its curves: `λ` constant and `γ` linear along
//!   each whole curve, from the corner's `g` to a value read off the fit
//!   at the border or to the other corner's, every knot inside the curve's
//!   strip doubled and the curves along it held `C²` across each. The
//!   curve is then as free to refine as any, its patches only `C¹` across
//!   those knots. At an even corner the twists round it close in a cycle
//!   that is always singular, which leaves one condition on the curves'
//!   second poles, held with the rest. This is the gluing
//!   a Coons patch's parameters carry, `γ` falling along the whole curve,
//!   which the points at their seed's parameters admit where `γ` nought
//!   past one span does not. So a corner of three patches or more,
//!   other than four, whose curves each run on to the border, a corner of
//!   four patches, a junction or another such corner is held, every curve
//!   into it tangent to rounding, as long as the fit still comes within
//!   the tolerance: the one ratio along each curve these conditions allow
//!   is a restriction the points at their seed's parameters need not
//!   admit. Where no way of holding it does, and at any other corner of
//!   other than four patches (an apex, or a junction), a curve with such a
//!   corner at an end is fitted without the triples: near tangent as the
//!   points are smooth, its angle measured into [`Network::worst_tangent`].
//!   Every such corner's widest angle between the patches' normals is
//!   reported in [`Network::corners`].
//! - **a fan is held tangent where it can be.** At a point every patch
//!   there shrinks its missing side to, both patches beside each curve
//!   into it shrink, so the parameter lines crossing the curve turn
//!   neither way and its pole triples hold it from end to end. Each
//!   patch's normal at the point is the limit `S_d × S_dw`, `d` across
//!   its missing side and `w` along it: from the point to the row of poles
//!   one in from that side, crossed with the row's own derivative. The
//!   patches share one tangent plane there where every patch's such row
//!   lies in one plane through the point; the rows are held to the layout
//!   they take in the fit without the constraints, projected on a plane
//!   through the point, its orientation, scale and shear left free. A fit
//!   holding a fan is kept only where every patch's normal at the point is
//!   defined all along its missing side and points one way, which the
//!   Bernstein coefficients of `(R − V) × R'` bound, `R` the row and `V`
//!   the point. Each way of holding the corners is first tried with the
//!   fans held, and only where none of them comes within the tolerance are
//!   the fans left near tangent.
//! - **at a mixed point the two fits compete.** Where three-sided and
//!   four-sided patches alternate round a point, each smooth spoke running
//!   in one strip to the border, only the three-sided patch's cross
//!   derivative vanishes at the point. Its weight in the gluing is linear,
//!   the other's linear and zero at the point, the spoke tangent's quadratic
//!   and zero there too. The spoke is held `C²` on doubled knots, its
//!   patches `C¹` across them. The gluing is a quartic on each span, held
//!   identically zero. The first rows round the point share a plane as at
//!   a fan. This fit competes at the ordinary fit's spans, with up to eight
//!   steps re-taking the same points at their nearest parameters, including
//!   across shared sides. It must meet the tolerance, be tangent to rounding
//!   and increase neither the worst distance nor the root mean square.
//!   Otherwise the ordinary fit stands, the angle at a near-tangent join
//!   measured into [`Network::worst_tangent`].
//! - **a side may be a chain of curves.** A curve may end on the middle of
//!   a patch's side (a T-junction), the side then a chain of curves meeting
//!   there ([`ChainedPatch`]). The patch takes a knot of multiplicity three
//!   at the junction, so its boundary row is the chain's poles, shared
//!   exactly, and the side opposite crosses the same junction: it is
//!   split alike, or is one curve whose knots carry the junction too. The
//!   patch is held `C¹` across the parameter line between the two, pole by
//!   pole, at the ratio of the knot spacings either side, or tangent at a
//!   corner's ratio where a curve from a corner held by its spans ends
//!   there. That line runs straight on from the curve ending at the
//!   junction, so that curve is held tangent at that same ratio, and the
//!   chain's curves either side of the junction share theirs, as at a
//!   corner of four patches.
//! - **spans are raised per strip.** The curves opposite each other in a
//!   patch share knots, and so do all the curves of a strip of patches
//!   joined through their opposite sides. Where a patch misses the points
//!   by more than the tolerance its strips gain spans, the way
//!   [`fit_surface_scattered_over`](ogeom_geom::fit::fit_surface_scattered_over)
//!   refines a single patch.
//! - **points may be reparameterised.** Once refinement ends,
//!   [`fit_network_chained`] can move every point's parameters to its
//!   nearest point on its patch and fit the patches again, a fit kept only
//!   where it comes nearer the points. Where every way of holding the
//!   corners misses, and so does the fit near tangent, each held fit that
//!   missed is finished that way from its spans before the near-tangent
//!   one is kept: a point whose nearest point lies on a side its patch
//!   shares is taken by the patch across that side where that one is
//!   nearer, as the seeds take each point by the nearest. A step is kept
//!   only while it holds the corners, takes off more of the squared
//!   distances than twice the noise's variance, read once off the fit at
//!   the seed's parameters, and leaves neither the worst miss that is not
//!   a stray nor the worst of all no worse; after each, the fit is refined
//!   on with that variance held, every patch a point misses, strays and
//!   all, tried at more spans, for at most eight steps. The first that
//!   comes within the tolerance is the network.
//!
//! The constraints are solved for exactly, by elimination, before the
//! least squares: what is held tangent is tangent to rounding.

mod build;
mod corner_rows;
mod fans;
mod finish;
mod holding;
mod layout;
mod mixed;
mod problem;
mod relation;
mod round;
mod seeds;
mod solve;
mod tangency;
mod topology;

use std::collections::BTreeMap;

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::fit::Ended;
use ogeom_geom::{BSplineSurface, Curve, SurfaceGeometry, SurfaceSeeds, project_on_surface_from};
use ogeom_math::{ControlGrid, KnotVector, Point, Vector};
use ogeom_mesh::PointIndex;
use ogeom_topo::{Model, Shape};

use layout::{
    Doubled, Layout, corner_chart, corner_points, drawn_curves, greville, median, piece_at,
    precise, run_knots, side_parts, side_pole, solve_dense, strip_weights, walk_share,
};
use problem::{Corners, Fit, GAUSS, HeldCurve, Local, Round, derivative_grams};
use relation::{
    Asked, Keyed, Lines, Members, Pinned, Related, Relation, Row, Settled, Tangency, Weighted,
    along_points, close_cycles, end_gamma, gamma_row, least_far, plane_weights, smooth_rows,
};
use seeds::{Seeds, Taken};
use solve::{Basis, Lower, null_space, null_space_known, solve_spd};
use topology::Topology;

/// The degree of every patch and curve: the least that is curvature
/// continuous within a patch and carries the thin-plate fairing.
const DEGREE: usize = 3;

/// The upper quartile of the standard normal distribution, `Φ⁻¹(3/4)`: the
/// median of the absolute value of a normal deviate, in deviations.
const NORMAL_QUARTILE: f64 = 0.674_489_750_196_081_7;

/// How many points a worker projects at a time.
const POINT_BATCH: usize = 2048;

/// The most steps a held fit that missed is finished by. Re-taking the
/// points fixes the few a seed took by the wrong patch within a step or
/// two; past that, each step is a correction converging linearly, which
/// creeps the points under the tolerance while the patches' corners and
/// free borders, which no point beyond them holds, drift off the shape.
const FINISH_STEPS: usize = 8;

/// One side of a patch: the curve along it and which way it runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PatchSide {
    /// The curve's index in the network's curves.
    pub curve: usize,
    /// Whether the curve runs against the patch's walk round its sides.
    pub reversed: bool,
}

/// A patch of the network: its four sides, walked round it.
///
/// Side 0 runs along `u` at `v = 0`, side 1 up `v` at `u = 1`, side 2 back
/// along `u` at `v = 1`, side 3 back down `v` at `u = 0`, so the walk turns
/// counter-clockwise seen from the side the patch's normal `S_u × S_v`
/// faces. Two patches sharing a curve walk it in opposite directions, as
/// the faces of a shell do. One side may be missing: a three-sided patch,
/// that side shrunk to the point where its neighbours meet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PatchDef {
    /// The sides, in walking order.
    pub sides: [Option<PatchSide>; 4],
}

impl PatchDef {
    /// A four-sided patch from its curves in walking order, each with
    /// whether it runs against the walk.
    #[must_use]
    pub fn four(sides: [(usize, bool); 4]) -> Self {
        Self {
            sides: sides.map(|(curve, reversed)| Some(PatchSide { curve, reversed })),
        }
    }
}

/// A patch of the network whose sides may each be a chain of curves.
///
/// The sides are walked as a [`PatchDef`]'s, each side's curves in walking
/// order, each meeting the next at a junction, where a curve of a
/// neighbouring patch may end (a T-junction). An empty side is missing, as
/// a [`PatchDef`]'s `None`.
///
/// A side split into several curves has its patch cross the same
/// junctions from the side opposite: that side is split too, or is one
/// curve, which then carries the junctions to the patch beyond it. A curve
/// so carrying junctions may itself be one of the curves of a split side
/// (nested junctions): every side then crosses as many strips as the
/// curves along it carry between them, and the side opposite as many, the
/// `i`-th along one direction opposite the `i`-th along it on the other.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChainedPatch {
    /// The sides, in walking order, each its curves in walking order.
    pub sides: [Vec<PatchSide>; 4],
}

impl ChainedPatch {
    /// A four-sided patch from its sides' curves in walking order, each
    /// with whether it runs against the walk.
    #[must_use]
    pub fn four(sides: [Vec<(usize, bool)>; 4]) -> Self {
        Self {
            sides: sides.map(|side| {
                side.into_iter()
                    .map(|(curve, reversed)| PatchSide { curve, reversed })
                    .collect()
            }),
        }
    }
}

impl From<PatchDef> for ChainedPatch {
    fn from(patch: PatchDef) -> Self {
        Self {
            sides: patch.sides.map(|side| side.into_iter().collect()),
        }
    }
}

/// A curve of the network, as the caller draws it on the scan.
#[derive(Debug, Clone, PartialEq)]
pub enum CurveDef {
    /// Points along the curve, in order, the first and last at its ends.
    Polyline(Vec<Point>),
    /// A curve over a range of its parameter, read within the tolerance.
    Curve {
        /// The curve.
        curve: Curve,
        /// The range it is used over.
        range: (f64, f64),
    },
}

/// How [`fit_network`] fits.
#[derive(Debug, Clone, PartialEq)]
pub struct NetworkOptions {
    /// The distance every point is to come within; also how far the
    /// curves meeting at a corner may stand apart there, and the chord a
    /// [`CurveDef::Curve`] is read to.
    pub tolerance: f64,
    /// The thin-plate fairing weight of each patch, over the unit square
    /// its parameters run over, against the mean squared distance of its
    /// points, as
    /// [`ScatteredOptions::fairing`](ogeom_geom::fit::ScatteredOptions::fairing)
    /// weighs a single patch. It settles the poles no point reaches: a
    /// patch with no points needs it above nought.
    pub smoothing: f64,
    /// The curves left creased: their patches share the curve but not a
    /// tangent plane across it.
    pub creases: Vec<usize>,
    /// The knot spans every strip starts with.
    pub spans: usize,
    /// The most knot spans a strip may reach.
    pub most: usize,
    /// The curves held to the caller's own: each one's poles are the
    /// least-squares projection of the caller's curve on the curve's knots
    /// at that round, its ends at the corners, and the fit moves them no
    /// further. A [`CurveDef::Curve`] is read at its own parameter scaled
    /// over the unit interval, so a curve the knots can carry (a cubic, a
    /// spline on fewer knots) is the held curve exactly; a polyline is read
    /// at its chord parameters.
    pub held: Vec<usize>,
    /// Held curves on the network's border whose patch leaves them as a
    /// support asks: the poles one row in from each such curve are moved,
    /// at every round, to the nearest point that steps off each pole of the
    /// curve as [`Across`] says, and held there. The patch then meets the
    /// support tangent along the curve exactly, up to the held curve's own
    /// projection.
    pub across: Vec<(usize, Across)>,
}

/// How a patch leaves a held border curve: the direction every step from a
/// pole of the curve to the pole one row in may take.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Across {
    /// Within the plane square to this normal: a planar face the patch
    /// meets tangent along the curve.
    Plane(Vector),
    /// Along this direction: a ruled support, a cylinder say, whose rulings
    /// run this way across the curve.
    Along(Vector),
}

/// How one patch fits its points.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PatchFit {
    /// The root mean square distance from its points to it; nought with
    /// no points.
    pub sigma: f64,
    /// The farthest of its points from it.
    pub worst: f64,
    /// How many points it fits.
    pub points: usize,
    /// Its knot spans, `u` then `v`.
    pub spans: (usize, usize),
}

/// A corner inside the network where other than four patches meet, every
/// curve at it smooth (a patch whose side runs straight through it counts
/// twice): held tangent to rounding, or near tangent, as the [module
/// documentation](self) describes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IrregularCorner {
    /// Where it is.
    pub point: Point,
    /// How many patches meet there.
    pub valence: usize,
    /// The widest angle between two of their normals there, in radians.
    pub angle: f64,
}

/// What [`fit_network`] produced.
#[derive(Debug, Clone)]
pub struct Network {
    /// A face per patch, in the patches' order, sharing an edge per shared
    /// curve.
    pub faces: Vec<Shape>,
    /// The faces as one shell.
    pub shell: Shape,
    /// An edge per curve, in the curves' order.
    pub edges: Vec<Shape>,
    /// Each patch's surface, over the unit square.
    pub surfaces: Vec<BSplineSurface>,
    /// The widest angle, in radians, between the two patches' normals
    /// across a curve between two patches that is not a crease, read at
    /// both ends and the Gauss nodes of every span (an end at a missing
    /// side's point left out, where a normal is not defined), and at the
    /// irregular corners.
    pub worst_tangent: f64,
    /// The widest distance between a curve's edge and the boundary of a
    /// patch it bounds, read at the same nodes.
    pub worst_gap: f64,
    /// How each patch fits its points.
    pub per_patch: Vec<PatchFit>,
    /// The corners inside the network where other than four patches meet,
    /// no curve there a crease, and their angles.
    pub corners: Vec<IrregularCorner>,
    /// How many points lie past the network's border, nearest a side no
    /// other patch shares, and were left out.
    pub outside: usize,
    /// Why refinement stopped; never [`Ended::Fixed`].
    pub ended: Ended,
}

/// Fit a network of patches to a scan's points, all at once.
///
/// Each patch is first seeded: every curve is drawn as a B-spline with its
/// poles on the caller's curve (at the Greville abscissae of its chord
/// parameters), its spans doubled from [`NetworkOptions::spans`] until it
/// passes within the tolerance of the caller's points or reaches
/// [`NetworkOptions::most`], and each patch is the Coons patch of its four
/// seeds. Each point is taken by the seed nearest it, at the parameters
/// of its nearest point there; a point whose nearest point lies on a side
/// no other patch shares lies past the network and is left out. The points
/// are those of the region the network covers: a point of the scan beyond
/// it is fitted by the nearest patch unless it lies past a free side.
///
/// The patches are then fitted as the [module documentation](self)
/// describes, each weighing the mean squared distance of its points plus
/// [`NetworkOptions::smoothing`] times its thin-plate energy, and every
/// distance reported is from a point to its nearest point on its patch.
/// While a point misses by more than the tolerance, each strip of a patch
/// that misses is tried at twice its spans, and the try Mallows' criterion
/// scores best is kept if it scores below the fit so far, as
/// [`fit_surface_scattered_over`](ogeom_geom::fit::fit_surface_scattered_over)
/// refines, the controls counted after the constraints. Every such strip is
/// tried, not the worst patch's alone: a patch held tangent to a neighbour
/// too coarse for the shape misses for its neighbour. A patch misses only
/// in a cell holding as many points as the sixteen poles that bear on it,
/// and a point farther off than the noise of its cell reaches is a stray
/// rather than a miss. Where corners of other than four patches can be
/// held tangent, the network is refined from the start with each way of
/// holding them the [module documentation](self) describes in turn, until
/// one comes within the tolerance; failing that, with those corners near
/// tangent. Where that misses too, each held way is finished from its
/// spans, its points re-taken at their nearest points on it and the fit
/// refined on, as the module documentation describes, and the first to
/// come within the tolerance is kept. At a mixed point the fit holding
/// it tangent competes with that result as the module documentation
/// describes. [`PatchFit::points`] counts the points taken by each patch
/// in the selected fit.
///
/// The faces are built in `model` on the fitted patches, every curve an
/// edge on the poles the patches share, with the parameter lines of the
/// patches as its pcurves, and sewn by those shared edges into one shell.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// the tolerance is not a distance, the smoothing is not finite and
/// non-negative, the spans are nought or above their bound, there is no
/// patch, a patch has more than one side missing, names a curve that does
/// not exist or is bounded twice by one curve or meets itself at a
/// corner, a curve bounds no patch or more than two, two patches walk a
/// shared curve the same way, a curve closes on itself, a crease names no
/// curve, a curve has fewer than two points or a point that is not
/// finite, or curves meeting at a corner stand farther apart there than
/// the tolerance; [`OgeomError::Numeric`](ogeom_core::OgeomError::Numeric)
/// if the points and the fairing cannot settle every pole (raise the
/// smoothing); as [`project_on_surface`](ogeom_geom::project_on_surface)
/// and the face builders otherwise.
pub fn fit_network(
    model: &mut Model,
    patches: &[PatchDef],
    curves: &[CurveDef],
    points: &PointIndex,
    options: &NetworkOptions,
    tol: Tolerances,
) -> OgeomResult<Network> {
    let chained: Vec<ChainedPatch> = patches.iter().copied().map(ChainedPatch::from).collect();
    fit_network_chained(model, &chained, curves, points, options, 0, tol)
}

/// [`fit_network`] over patches whose sides may be chains of curves, a
/// curve ending on the middle of another's side at a T-junction, with
/// parameter correction.
///
/// Every curve of a chained side is shared pole for pole as a whole side
/// is, and a T-junction is held tangent as the [module
/// documentation](self) describes; a curve that runs between two
/// junctions whose ratios differ is left near tangent, its angle measured
/// into [`Network::worst_tangent`].
///
/// Once refinement ends, every point's parameters move to its nearest
/// point on its patch and the patches are fitted again at the same spans,
/// up to `corrections` times. A fit is kept only where its root mean
/// square distance to the points is below the one before, and, where every
/// point was within the tolerance, every point stays within it; the first
/// that is not ends the corrections. [`fit_network`] requests none.
/// The mixed-point comparison follows these corrections, so a held fit
/// must compete with the corrected result. A correction fits the points,
/// not the shape they sample: where the points
/// leave a pole unsettled (the point a three-sided patch shrinks its
/// missing side to, which only the points round it place), it can move that
/// pole as freely as the seed's parameters did.
///
/// # Errors
///
/// As [`fit_network`], and
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if two
/// opposite sides of a patch, one of them split, cross different numbers
/// of strips, the split sides carry their junctions round a loop back to
/// themselves, or the curves of a split side meet one another, or the
/// patch's corners, other than at their junctions.
pub fn fit_network_chained(
    model: &mut Model,
    patches: &[ChainedPatch],
    curves: &[CurveDef],
    points: &PointIndex,
    options: &NetworkOptions,
    corrections: usize,
    tol: Tolerances,
) -> OgeomResult<Network> {
    let tolerance = options.tolerance;
    if !(tolerance > 0.0 && tolerance.is_finite()) {
        ogeom_bail!(Construction, "a tolerance of {tolerance} is not a distance");
    }
    if !(options.smoothing.is_finite() && options.smoothing >= 0.0) {
        ogeom_bail!(
            Construction,
            "a smoothing weight of {} is not a weight",
            options.smoothing
        );
    }
    if options.spans == 0 || options.most < options.spans {
        ogeom_bail!(
            Construction,
            "{} starting spans within {} is not a span budget",
            options.spans,
            options.most
        );
    }
    let topo = Topology::of(patches, curves.len(), &options.creases)?;
    let mut drawn = drawn_curves(curves, tolerance, tol)?;
    let mut held: Vec<Option<HeldCurve<'_>>> = vec![None; curves.len()];
    for &c in &options.held {
        let Some(def) = curves.get(c) else {
            ogeom_bail!(Construction, "held curve {c} is not a curve of the network");
        };
        held[c] = Some(match def {
            CurveDef::Curve { curve, range } => HeldCurve::Curve(curve, *range),
            CurveDef::Polyline(points) => {
                let mut at = vec![0.0];
                for w in points.windows(2) {
                    at.push(at[at.len() - 1] + w[0].distance(w[1]));
                }
                let total = at[at.len() - 1];
                let at = at
                    .iter()
                    .map(|t| if total > 0.0 { t / total } else { 0.0 })
                    .collect();
                HeldCurve::Polyline(points, at)
            }
        });
    }
    let mut across: Vec<Option<Across>> = vec![None; curves.len()];
    for &(c, how) in &options.across {
        if held.get(c).is_none_or(Option::is_none) {
            ogeom_bail!(
                Construction,
                "curve {c} is held across but not held; its poles must stand still for \
                 the step across them to be held"
            );
        }
        let bounding = patches
            .iter()
            .flat_map(|patch| patch.sides.iter().flatten())
            .filter(|side| side.curve == c)
            .count();
        if bounding != 1 {
            ogeom_bail!(
                Construction,
                "curve {c} is held across but bounds {bounding} patches; only a border \
                 curve has a side to be held across"
            );
        }
        let (Across::Plane(v) | Across::Along(v)) = how;
        if !(v.magnitude() > tol.confusion()
            && v.x.is_finite()
            && v.y.is_finite()
            && v.z.is_finite())
        {
            ogeom_bail!(
                Construction,
                "curve {c} is held across a direction of no length"
            );
        }
        across[c] = Some(how);
    }
    // A held curve is seeded at the parameter it is held at, so the points
    // take their parameters along it as the held poles place them: a
    // curve's own, drawn at as many even steps as it has points.
    let mut params: Vec<Option<Vec<f64>>> = vec![None; curves.len()];
    for (c, held) in held.iter().enumerate() {
        if let Some(curve @ HeldCurve::Curve(..)) = held {
            let n = drawn[c].len().max(2) - 1;
            let at: Vec<f64> = (0..=n).map(|i| precise(i) / precise(n)).collect();
            drawn[c] = at
                .iter()
                .map(|&t| curve.at(t, tol))
                .collect::<OgeomResult<_>>()?;
            params[c] = Some(at);
        }
    }
    let corners = corner_points(&topo, &drawn, tolerance)?;
    let weights = strip_weights(&topo, &drawn);
    let seeds = Seeds::new(
        &topo, patches, &drawn, &corners, &weights, options, &params, tol,
    )?;
    let cloud = points.points();
    let taken = seeds.take(&topo, patches, &cloud, tol)?;

    let mut fit = Fit {
        topo: &topo,
        patches,
        taken: &taken,
        weights: &weights,
        smoothing: options.smoothing,
        corners: Corners::Loose,
        fans: false,
        mixed: false,
        held: &held,
        across: &across,
        vertex_points: &corners,
        tol,
    };
    // A corner held exactly tangent binds its curves' cross derivatives to
    // a relation with one ratio along each, which the points at the seed's
    // parameters need not admit within the tolerance. Each way of holding
    // the corners is refined in turn until one comes within it, the corners
    // left near tangent last. Holding a corner by its spans holds every
    // corner held whole and more besides; where it holds no more, the
    // corners are held whole first.
    let mut tries = Vec::with_capacity(4);
    let whole = !topo.odd_corners.is_empty();
    let spanned = !topo.span_corners.is_empty();
    let more = topo
        .span_corners
        .iter()
        .any(|(v, _)| !topo.odd_corners.iter().any(|(w, _)| w == v));
    if spanned && more {
        tries.push(Corners::Spans);
    }
    if whole {
        tries.push(Corners::Whole);
    }
    if spanned && !more {
        tries.push(Corners::Spans);
    }
    if !topo.spread_corners.is_empty() {
        tries.push(Corners::Spread);
    }
    tries.push(Corners::Loose);
    // Where there are fans, each way is first tried with them held too,
    // the near-tangent corners' way only kept where it comes within the
    // tolerance with them held.
    let mut tries: Vec<(Corners, bool)> = tries.into_iter().map(|c| (c, false)).collect();
    if !topo.fans.is_empty() {
        let fanned: Vec<(Corners, bool)> = tries.iter().map(|&(c, _)| (c, true)).collect();
        tries.splice(0..0, fanned);
    }
    let mut settled = None;
    let mut missed = Vec::new();
    for (corners, fans) in tries {
        fit.corners = corners;
        fit.fans = fans;
        let (spans, current, ended) = fit.refine(options)?;
        if (ended == Ended::Met && current.held) || (corners == Corners::Loose && !fans) {
            settled = Some((spans, current, ended));
            break;
        }
        if current.held {
            missed.push((corners, fans, spans, current));
        }
    }
    let Some((mut spans, mut current, mut ended)) = settled else {
        ogeom_bail!(Numeric, "no way of holding the corners was tried");
    };
    // Where the corners near tangent miss too, each held try that missed
    // is finished at its spans, in the order they were tried: the points
    // re-taken at their nearest points on the fit.
    let mut retaken = None;
    if ended != Ended::Met {
        for (corners, fans, at, round) in missed {
            let held = Fit {
                corners,
                fans,
                ..fit
            };
            if let Some((at, round, again)) = held.finish(options, &at, round)? {
                fit.corners = corners;
                fit.fans = fans;
                (spans, current, ended) = (at, round, Ended::Met);
                retaken = Some(again);
                break;
            }
        }
    }
    let fit = Fit {
        taken: retaken.as_ref().unwrap_or(&taken),
        ..fit
    };
    // Parameter correction, at the spans refinement settled on. Refinement
    // fits every try at the seed's parameters, so that tries compare as
    // fits of the same points at the same parameters rather than as
    // corrections that have run further or less far.
    for _ in 0..corrections {
        let next = fit.round(&spans, &current.feet)?;
        let kept_within = ended != Ended::Met || next.distances.iter().all(|d| *d <= tolerance);
        if next.square() < current.square() && kept_within && next.held {
            current = next;
        } else {
            break;
        }
    }

    // A singular gluing, incompatible held curves or an unbuildable
    // candidate cannot invalidate the independently fitted network.
    let candidate = if topo.mixed.is_empty() {
        None
    } else {
        use ogeom_core::OgeomError;
        match fit.mixed_fit(&spans, &current, tolerance, model.tolerances()) {
            Ok(trial) => trial,
            Err(
                OgeomError::Construction(_)
                | OgeomError::Domain(_)
                | OgeomError::Numeric(_)
                | OgeomError::NotDone(_),
            ) => None,
            Err(error) => return Err(error),
        }
    };
    let mut mixed_points = None;
    let measured = if let Some(candidate) = candidate {
        current = candidate.round;
        mixed_points = candidate.taken;
        ended = Ended::Met;
        candidate.measured
    } else {
        build::measure(&topo, patches, &current, tol)?
    };
    let built = build::faces(model, &topo, patches, &current, tol)?;
    let mut per_patch = vec![
        PatchFit {
            sigma: 0.0,
            worst: 0.0,
            points: 0,
            spans: (0, 0),
        };
        patches.len()
    ];
    for (p, fit) in per_patch.iter_mut().enumerate() {
        let [su, sv] = &topo.patch_strips[p];
        fit.spans = (
            su.iter().map(|&s| spans[s]).sum(),
            sv.iter().map(|&s| spans[s]).sum(),
        );
    }
    let assigned = mixed_points.as_ref().unwrap_or(fit.taken);
    for (&p, &d) in assigned.patch.iter().zip(&current.distances) {
        let fit = &mut per_patch[p];
        fit.points += 1;
        fit.sigma += d * d;
        fit.worst = fit.worst.max(d);
    }
    for fit in &mut per_patch {
        if fit.points > 0 {
            fit.sigma = (fit.sigma / precise(fit.points)).sqrt();
        }
    }
    Ok(Network {
        faces: built.faces,
        shell: built.shell,
        edges: built.edges,
        surfaces: current.surfaces,
        worst_tangent: measured.worst_tangent,
        worst_gap: measured.worst_gap,
        per_patch,
        corners: measured.corners,
        outside: taken.outside,
        ended,
    })
}

/// One side of a loop [`fit_loop_quads`] fills: its curve over a range,
/// and how the fill leaves it.
#[derive(Debug, Clone)]
pub struct LoopSide {
    /// The side's curve.
    pub curve: Curve,
    /// The range of it the side runs over, in the loop's direction.
    pub range: (f64, f64),
    /// How the fill leaves the side.
    pub across: Across,
}

/// Fill a closed loop of sides with one four-sided patch per corner of the
/// loop, every side held exactly and held across as it says.
///
/// Each side is split at the middle of its range; a spoke runs from each
/// side's middle to a centre, every spoke ending there (`spokes[i]` from
/// side `i`'s middle to the centre, drawn on the shape the points sample).
/// The patch at the corner between side `i` and side `i + 1` is bounded by
/// the second half of side `i`, the first half of side `i + 1` and the two
/// spokes from their middles: the n-sided fill as quads round a centre. The
/// halves are held to the sides' curves ([`NetworkOptions::held`]) and held
/// across them ([`NetworkOptions::across`]), so every patch meets its
/// sides' supports tangent exactly, up to the halves' own projection; the
/// spokes and the centre are fitted and held tangent as any network's
/// curves and corners are. The caller's `held` and `across` are replaced.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) for
/// fewer than three sides, a spoke count other than the sides', or a range
/// that runs nowhere; as [`fit_network`] otherwise.
pub fn fit_loop_quads(
    model: &mut Model,
    sides: &[LoopSide],
    spokes: &[Vec<Point>],
    points: &PointIndex,
    options: &NetworkOptions,
    tol: Tolerances,
) -> OgeomResult<Network> {
    let n = sides.len();
    if n < 3 {
        ogeom_bail!(Construction, "a loop of {n} sides bounds no fill");
    }
    if spokes.len() != n {
        ogeom_bail!(
            Construction,
            "a loop of {n} sides needs {n} spokes, one from each side's middle; got {}",
            spokes.len()
        );
    }
    let mut curves: Vec<CurveDef> = Vec::with_capacity(3 * n);
    for (i, side) in sides.iter().enumerate() {
        let (lo, hi) = side.range;
        if !(lo.is_finite() && hi.is_finite()) || lo == hi {
            ogeom_bail!(Construction, "side {i}'s range runs nowhere");
        }
        let mid = f64::midpoint(lo, hi);
        curves.push(CurveDef::Curve {
            curve: side.curve.clone(),
            range: (lo, mid),
        });
        curves.push(CurveDef::Curve {
            curve: side.curve.clone(),
            range: (mid, hi),
        });
    }
    curves.extend(spokes.iter().map(|s| CurveDef::Polyline(s.clone())));
    let patches: Vec<PatchDef> = (0..n)
        .map(|i| {
            let next = (i + 1) % n;
            PatchDef::four([
                (2 * i + 1, false),
                (2 * next, false),
                (2 * n + next, false),
                (2 * n + i, true),
            ])
        })
        .collect();
    let held_options = NetworkOptions {
        held: (0..2 * n).collect(),
        across: (0..2 * n).map(|h| (h, sides[h / 2].across)).collect(),
        ..options.clone()
    };
    fit_network(model, &patches, &curves, points, &held_options, tol)
}
