//! The fitting problem, fixed across rounds, and one round of it.

use super::*;

/// The integrals over a knot vector's domain of the products of its basis
/// functions' derivatives, for orders nought to two: `grams[k][i][d]` is
/// the integral of `N_i^(k) N_(i+d)^(k)`, for `d` up to the degree.
pub(super) fn derivative_grams(knots: &KnotVector) -> [Vec<Vec<f64>>; 3] {
    let p = knots.degree();
    let n = knots.control_point_count();
    let mut grams: [Vec<Vec<f64>>; 3] = core::array::from_fn(|_| vec![vec![0.0; p + 1]; n]);
    let distinct = knots.distinct();
    for w in distinct.windows(2) {
        for (t, weight) in ogeom_math::gauss_legendre_rule(w[0].0, w[1].0) {
            let span = knots.span_unchecked(t);
            let rows = knots.basis_derivatives(span, t, 2);
            for (k, gram) in grams.iter_mut().enumerate() {
                let Some(row) = rows.get(k) else { continue };
                for i in 0..=p {
                    for j in i..=p {
                        gram[span - p + i][j - i] += weight * row[i] * row[j];
                    }
                }
            }
        }
    }
    grams
}

/// One patch's own normal equations over its net, `u` outer: the lower
/// band of its points' Gram matrix and thin-plate energy, and the
/// right-hand sides.
pub(super) struct Local {
    pub(super) nv: usize,
    pub(super) band: usize,
    pub(super) lower: Vec<Vec<f64>>,
    pub(super) rhs: Vec<[f64; 3]>,
}

/// Which corners of other than four patches are held exactly tangent.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Corners {
    /// None: every curve into one is fitted near tangent.
    Loose,
    /// The corners of an odd number of patches whose curves all run on to
    /// the border, `γ` linear along each whole curve.
    Whole,
    /// The corners of an odd number of patches, or an even number above
    /// four, held by the span of each curve next to them: that span a
    /// quadratic, `γ` quadratic over it and nought past it, so that past it
    /// the curve is held by the pole triples and may run on to a corner of
    /// four patches, a junction or another such corner.
    Spans,
    /// The corners of an odd number of patches, or an even number above
    /// four, whose curves all run on to the border or to another such
    /// corner, `γ` linear along each whole curve, every knot inside the
    /// curve's strip doubled and the curve held `C²` across each.
    Spread,
}

/// A curve the caller holds, read at a parameter over the unit interval.
#[derive(Debug, Clone)]
pub(super) enum HeldCurve<'a> {
    /// A curve over its range.
    Curve(&'a Curve, (f64, f64)),
    /// A polyline at its chord parameters.
    Polyline(&'a [Point], Vec<f64>),
}

impl HeldCurve<'_> {
    /// The derivative at `t` over the unit interval: the curve's own,
    /// scaled to it, or a polyline's chord at that end.
    pub(super) fn d1(&self, t: f64, tol: Tolerances) -> OgeomResult<Vector> {
        match self {
            Self::Curve(curve, (lo, hi)) => {
                use ogeom_geom::Curve3d as _;
                Ok(curve.d1_at((hi - lo).mul_add(t, *lo), tol)? * (hi - lo))
            }
            Self::Polyline(points, at) => {
                let k = at.partition_point(|x| *x <= t).clamp(1, points.len() - 1);
                let span = at[k] - at[k - 1];
                if span > 0.0 {
                    Ok((points[k] - points[k - 1]) / span)
                } else {
                    Ok(Vector::ZERO)
                }
            }
        }
    }

    /// The point at `t` over the unit interval.
    pub(super) fn at(&self, t: f64, tol: Tolerances) -> OgeomResult<Point> {
        match self {
            Self::Curve(curve, (lo, hi)) => {
                use ogeom_geom::Curve3d as _;
                curve.point_at((hi - lo).mul_add(t, *lo), tol)
            }
            Self::Polyline(points, at) => {
                let k = at.partition_point(|x| *x <= t).clamp(1, points.len() - 1);
                let (a, b) = (at[k - 1], at[k]);
                let f = if b > a {
                    ((t - a) / (b - a)).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                Ok(points[k - 1] + (points[k] - points[k - 1]) * f)
            }
        }
    }
}

/// Five-point Gauss-Legendre nodes and weights on `[-1, 1]`: exact over a
/// span for the products of two cubic pieces and more.
pub(super) const GAUSS: [(f64, f64); 5] = [
    (0.0, 0.568_888_888_888_888_9),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];

/// The fitting problem, fixed across rounds.
pub(super) struct Fit<'a> {
    pub(super) topo: &'a Topology,
    pub(super) patches: &'a [ChainedPatch],
    pub(super) taken: &'a Taken,
    pub(super) weights: &'a [f64],
    pub(super) smoothing: f64,
    /// Which corners of other than four patches are held exactly tangent,
    /// and how.
    pub(super) corners: Corners,
    /// Whether the fans are held exactly tangent.
    pub(super) fans: bool,
    /// Whether mixed points are held by their quartic gluing.
    pub(super) mixed: bool,
    /// Each curve the caller holds, by index.
    pub(super) held: &'a [Option<HeldCurve<'a>>],
    /// How the patch leaves each held border curve, where the caller says.
    pub(super) across: &'a [Option<Across>],
    /// Where each corner stands.
    pub(super) vertex_points: &'a [Point],
    pub(super) tol: Tolerances,
}

/// A fit over given spans, each point at its nearest point on it.
pub(super) struct Round {
    pub(super) layout: Layout,
    /// Each patch's knots along `u` and `v`.
    pub(super) patch_knots: Vec<[KnotVector; 2]>,
    /// The bounds of each patch's strips' shares along `u` and `v`.
    pub(super) patch_bounds: Vec<[Vec<f64>; 2]>,
    /// Each curve's knots.
    pub(super) curve_knots: Vec<KnotVector>,
    /// Each slot's pole.
    pub(super) poles: Vec<Point>,
    pub(super) surfaces: Vec<BSplineSurface>,
    /// How many unknowns the constraints leave free.
    pub(super) free: usize,
    pub(super) feet: Vec<(f64, f64)>,
    pub(super) distances: Vec<f64>,
    /// Whether every corner the way of holding them names is held.
    pub(super) held: bool,
}

impl Round {
    /// The sum of the squared distances.
    pub(super) fn square(&self) -> f64 {
        self.distances.iter().map(|d| d * d).sum()
    }
}
