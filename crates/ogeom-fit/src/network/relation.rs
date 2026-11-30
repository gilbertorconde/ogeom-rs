//! How the curves into a corner of other than four patches relate, the
//! classes of ratios corners settle, and the rows' small helpers.

use super::*;

/// Slots and their weights.
pub(super) type Weighted = Vec<(usize, f64)>;

/// A constraint row: slots and their coefficients, summing to nought.
pub(super) type Row = Vec<(usize, f64)>;

/// How the curves into a corner of other than four patches relate there.
pub(super) struct Relation {
    /// The corner's vertex.
    pub(super) vertex: usize,
    /// Each curve's pole next to the corner and the poles beside it there in
    /// its first and second patch.
    pub(super) near: Vec<(usize, usize, usize)>,
    /// The curves in turn round the corner.
    pub(super) order: Vec<usize>,
    /// Each curve's `λ` and `g` there.
    pub(super) weights: Vec<(f64, f64)>,
    /// Each curve's first pole off the corner, in the plane the relation
    /// is read in.
    pub(super) flat: Vec<(f64, f64)>,
    /// The curves either side of each: the one whose first pole lies in
    /// its first patch, and the one in its second.
    pub(super) sides: Vec<(usize, usize)>,
}

/// Each curve's `λ` and `g` at a corner, `e₁ + λ e₂ + g e = 0` among its
/// own first pole `e` and those of the curves either side in the plane;
/// `None` where a ratio is not positive.
pub(super) fn plane_weights(
    flat: &[(f64, f64)],
    sides: &[(usize, usize)],
) -> Option<Vec<(f64, f64)>> {
    let mut weights = Vec::with_capacity(flat.len());
    for (i, &(l, r)) in sides.iter().enumerate() {
        let ((lx, ly), (ox, oy), (rx, ry)) = (flat[l], flat[i], flat[r]);
        let det = rx.mul_add(oy, -(ry * ox));
        let lambda = (ly.mul_add(ox, -(lx * oy))) / det;
        let g = (lx.mul_add(ry, -(ly * rx))) / det;
        if !(lambda > 0.0 && lambda.is_finite() && g.is_finite()) {
            return None;
        }
        weights.push((lambda, g));
    }
    Some(weights)
}

impl Relation {
    /// Scale the curves' first poles so each curve of `wanted` takes its
    /// ratio there, then hold it to that ratio to the bit; false, the
    /// relation untouched, where a ratio is then not positive.
    ///
    /// Scaling the first pole of the curve on a curve's first side by `a`
    /// and that on its second by `b` scales its `λ` by `a / b`, and its own
    /// leaves `λ` alone: the ratios wanted are differences of the scales'
    /// logarithms along the curves either side of each, each run of them
    /// settled with the mean logarithm nought. Those pairs close in one
    /// cycle round an odd corner and two round an even one; where every
    /// curve of a cycle is wanted, the ratios wanted have been [closed
    /// round it](close_cycles), and its last pair follows from the others.
    pub(super) fn rescale(&mut self, wanted: &[(usize, f64)]) -> bool {
        let n = self.flat.len();
        // Each scale's logarithm against its run's first: a union-find
        // whose links carry the difference.
        let mut parent: Vec<usize> = (0..n).collect();
        let mut offset = vec![0.0; n];
        let root = |parent: &[usize], offset: &[f64], mut x: usize| {
            let mut sum = 0.0;
            while parent[x] != x {
                sum += offset[x];
                x = parent[x];
            }
            (x, sum)
        };
        for &(i, target) in wanted {
            let (l, r) = self.sides[i];
            // `log a_l − log a_r = log(target / λ)`.
            let step = (target / self.weights[i].0).ln();
            let ((rl, ol), (rr, or)) = (root(&parent, &offset, l), root(&parent, &offset, r));
            if rl == rr {
                continue;
            }
            parent[rr] = rl;
            offset[rr] = ol - step - or;
        }
        let logs: Vec<(usize, f64)> = (0..n).map(|x| root(&parent, &offset, x)).collect();
        let mut means = vec![(0.0, 0usize); n];
        for &(r, log) in &logs {
            means[r].0 += log;
            means[r].1 += 1;
        }
        let flat: Vec<(f64, f64)> = self
            .flat
            .iter()
            .zip(&logs)
            .map(|(&(x, y), &(r, log))| {
                let scale = (log - means[r].0 / precise(means[r].1)).exp();
                (x * scale, y * scale)
            })
            .collect();
        let Some(mut weights) = plane_weights(&flat, &self.sides) else {
            return false;
        };
        for &(i, target) in wanted {
            weights[i].0 = target;
        }
        self.flat = flat;
        self.weights = weights;
        true
    }

    /// The rows holding the relation: `n − 2` consecutive curves' own, the
    /// other two following from them.
    pub(super) fn rows(&self) -> Vec<Vec<(usize, f64)>> {
        self.order[..self.order.len() - 2]
            .iter()
            .map(|&i| {
                let (left, own, right) = self.near[i];
                let (lambda, g) = self.weights[i];
                vec![
                    (left, 1.0),
                    (right, lambda),
                    (own, g),
                    (self.vertex, -(1.0 + lambda + g)),
                ]
            })
            .collect()
    }
}

/// A corner held by its spans, with its relation where it has one.
pub(super) struct Related {
    pub(super) vertex: usize,
    pub(super) curves: Vec<usize>,
    pub(super) relation: Option<Relation>,
}

/// A constraint row keyed by its slots: the middle one, then the other two
/// in order.
pub(super) type Keyed = BTreeMap<(usize, usize, usize), Vec<(usize, f64)>>;

/// The parameter lines through the junctions: each a patch's rows across
/// one junction, joined with the rows of the patches beyond the curves
/// that carry the junction on.
pub(super) struct Lines {
    /// Each junction row's line, and whether the row as kept runs against
    /// the line's direction.
    pub(super) of: BTreeMap<(usize, usize, usize), (usize, bool)>,
    /// The number of lines.
    pub(super) count: usize,
    /// The lines met both ways, which hold their patches' own ratio alone.
    pub(super) torn: Vec<bool>,
}

/// What the tangency rows come to: the rows, which chains are left untied,
/// the junction rows held at a ratio of their own in place of their
/// patches' knot spacings, and the triples held.
pub(super) struct Tangency {
    pub(super) rows: Vec<Row>,
    pub(super) untied: Vec<bool>,
    pub(super) relaxed: Keyed,
    /// Each triple held, by its curve's pole: the poles beside it in the
    /// curve's first and second patch, and `λ`.
    pub(super) held: BTreeMap<usize, (usize, usize, f64)>,
}

/// The members of a class of chains or of junction lines, each with
/// whether its ratio is the inverse of the class's root's.
pub(super) type Members = Vec<(usize, bool)>;

/// A class of chains and junction lines that corners pin: each corner's
/// pin (the corner, its curve, and the ratio it pins the root to), and its
/// members.
pub(super) struct Pinned {
    pub(super) pins: Vec<(usize, usize, f64)>,
    pub(super) chains: Members,
    pub(super) lines: Members,
}

/// A class of chains and junction lines a corner settles on one ratio:
/// the ratio of the class's root, and each chain and line with whether its
/// own is the inverse.
pub(super) struct Settled {
    pub(super) ratio: f64,
    pub(super) chains: Members,
    pub(super) lines: Members,
}

/// A curve of a corner asked the ratio of a settled class: the curve's
/// place round the corner, the class, whether the chain's ratio is the
/// class's inverse, and whether the curve's is its chain's.
#[derive(Debug, Clone, Copy)]
pub(super) struct Asked {
    pub(super) curve: usize,
    pub(super) class: usize,
    pub(super) odd: bool,
    pub(super) inverse: bool,
}

/// A combination of the classes' log ratios with integer coefficients,
/// and a constant.
type Potential = (BTreeMap<usize, i64>, f64);

/// `a + sign b`.
fn potential_add(a: &Potential, b: &Potential, sign: i64) -> Potential {
    let mut out = a.0.clone();
    for (&f, &x) in &b.0 {
        *out.entry(f).or_insert(0) += sign * x;
    }
    out.retain(|_, x| *x != 0);
    (out, precise_signed(sign).mul_add(b.1, a.1))
}

/// Move the log ratios `logs` of the settled classes as little as lets
/// every corner meet every ratio asked of it; the classes that cannot be
/// met so.
///
/// A corner [rescaled](Relation::rescale) meets the ratios asked of its
/// curves through the differences of its scales' logarithms, one per
/// curve between the scales of the curves either side. Those pairs close
/// in one cycle round an odd corner and two round an even one, and where
/// every curve of a cycle is asked a ratio, the differences round it sum
/// to nought: the ratios asked, signed as the cycle meets each curve, sum
/// to the sum of the curves' own log ratios. Round an odd corner that sum
/// is nought, as the ratios multiply to one; round an even one it is the
/// cycle's own. Each such cycle is a linear condition with integer
/// coefficients on the classes' log ratios, so the ratios are moved to
/// the nearest that meet them all, by least squares over independent
/// ones. Conditions that depend on one another are met where all of them
/// are an odd corner's, their sums all nought; otherwise, or where the
/// integers outgrow their type, every class in a condition fails.
pub(super) fn close_cycles(
    corners: &[Related],
    asked: &BTreeMap<usize, Vec<Asked>>,
    logs: &mut [Option<f64>],
) -> Vec<bool> {
    let mut failed = vec![false; logs.len()];
    // Each cycle's condition: the coefficients, the value they sum to,
    // and whether it is an even corner's.
    let mut conditions: Vec<(BTreeMap<usize, i64>, f64, bool)> = Vec::new();
    for (&k, links) in asked {
        let Some(relation) = &corners[k].relation else {
            continue;
        };
        let n = relation.flat.len();
        let even = n.is_multiple_of(2);
        // Each scale's log against its run's root: a union-find whose
        // links carry the difference.
        let mut parent: Vec<usize> = (0..n).collect();
        let mut offset: Vec<Potential> = vec![(BTreeMap::new(), 0.0); n];
        let root = |parent: &[usize], offset: &[Potential], mut x: usize| {
            let mut sum: Potential = (BTreeMap::new(), 0.0);
            while parent[x] != x {
                sum = potential_add(&sum, &offset[x], 1);
                x = parent[x];
            }
            (x, sum)
        };
        for a in links {
            let (l, r) = relation.sides[a.curve];
            // `log a_l − log a_r = ±x − log λ`, `x` the class's log ratio.
            let sign = if a.odd ^ a.inverse { -1 } else { 1 };
            let step: Potential = (
                BTreeMap::from([(a.class, sign)]),
                -relation.weights[a.curve].0.ln(),
            );
            let ((rl, ol), (rr, or)) = (root(&parent, &offset, l), root(&parent, &offset, r));
            let gap = potential_add(&potential_add(&ol, &step, -1), &or, -1);
            if rl == rr {
                // `ol − or − step` is nought: its coefficients against
                // minus its constant, nought round an odd corner.
                conditions.push((gap.0, if even { -gap.1 } else { 0.0 }, even));
            } else {
                parent[rr] = rl;
                offset[rr] = gap;
            }
        }
    }
    if conditions.is_empty() {
        return failed;
    }
    let fail_all = |failed: &mut Vec<bool>| {
        for (row, _, _) in &conditions {
            for &f in row.keys() {
                failed[f] = true;
            }
        }
    };
    // The independent conditions, by fraction-free elimination over the
    // integers: each kept row with its pivot column, zero in the pivot
    // columns of the rows kept before it.
    let columns = logs.len();
    let mut kept: Vec<(usize, Vec<i128>)> = Vec::new();
    let mut independent = Vec::new();
    let mut dependent = false;
    for (index, (row, _, _)) in conditions.iter().enumerate() {
        let mut dense = vec![0i128; columns];
        for (&f, &c) in row {
            dense[f] = i128::from(c);
        }
        for (pivot, base) in &kept {
            let x = dense[*pivot];
            if x == 0 {
                continue;
            }
            let y = base[*pivot];
            let mut divisor = 0i128;
            for (d, &b) in dense.iter_mut().zip(base) {
                let Some(v) = d
                    .checked_mul(y)
                    .and_then(|v| v.checked_sub(b.checked_mul(x)?))
                else {
                    fail_all(&mut failed);
                    return failed;
                };
                *d = v;
                divisor = gcd(divisor, v);
            }
            if divisor > 1 {
                for d in &mut dense {
                    *d /= divisor;
                }
            }
        }
        match dense.iter().position(|&d| d != 0) {
            Some(pivot) => {
                kept.push((pivot, dense));
                independent.push(index);
            }
            None => dependent = true,
        }
    }
    if dependent && conditions.iter().any(|c| c.2) {
        fail_all(&mut failed);
        return failed;
    }
    // The nearest log ratios meeting the independent conditions `C x = d`:
    // `x − Cᵀ (C Cᵀ)⁻¹ (C x − d)`.
    let rows: Vec<&(BTreeMap<usize, i64>, f64, bool)> =
        independent.iter().map(|&i| &conditions[i]).collect();
    let value = |f: usize| logs[f].unwrap_or(0.0);
    let mut gram = Lower::default();
    for (i, a) in rows.iter().enumerate() {
        for (j, b) in rows.iter().enumerate().take(i + 1) {
            let dot: i64 =
                a.0.iter()
                    .filter_map(|(f, x)| b.0.get(f).map(|y| x * y))
                    .sum();
            gram.add(i, j, precise_signed(dot));
        }
    }
    let residual: Vec<f64> = rows
        .iter()
        .map(|(row, d, _)| {
            row.iter()
                .map(|(&f, &x)| precise_signed(x) * value(f))
                .sum::<f64>()
                - d
        })
        .collect();
    let Some(solved) = solve_spd(rows.len(), &gram, &[residual]) else {
        fail_all(&mut failed);
        return failed;
    };
    let mut shift: BTreeMap<usize, f64> = BTreeMap::new();
    for ((row, _, _), y) in rows.iter().zip(&solved[0]) {
        for (&f, &x) in row {
            *shift.entry(f).or_insert(0.0) += precise_signed(x) * y;
        }
    }
    for (f, moved) in shift {
        if let Some(log) = logs[f].as_mut() {
            *log -= moved;
        }
    }
    failed
}

/// The greatest common divisor of two integers' magnitudes.
fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// A small signed count as a float.
#[allow(clippy::cast_precision_loss, reason = "coefficients far below 2^52")]
fn precise_signed(n: i64) -> f64 {
    n as f64
}

/// `γ` at curve `c`'s start, where `starts`, or its end, for a corner
/// there whose relation gives the curve `g`: `T` there is `3 / h` times
/// the first pole's difference from the corner, `h` the knot span there,
/// and the other way about at the end.
pub(super) fn end_gamma(
    layout: &Layout,
    c: usize,
    g: f64,
    knots: &KnotVector,
    starts: bool,
) -> f64 {
    let t = knots.knots();
    let n = layout.along(c);
    if starts {
        g * (t[DEGREE + 1] - t[DEGREE]) / precise(DEGREE)
    } else {
        -g * (t[n] - t[n - 1]) / precise(DEGREE)
    }
}

/// Two points inside each span of `knots` and the end away from the
/// corner, at its start where `starts`.
pub(super) fn along_points(knots: &KnotVector, starts: bool) -> Vec<f64> {
    let mut at = Vec::new();
    for w in knots.distinct().windows(2) {
        let (a, b) = (w[0].0, w[1].0);
        at.push((b - a).mul_add(1.0 / 3.0, a));
        at.push((b - a).mul_add(2.0 / 3.0, a));
    }
    at.push(if starts { 1.0 } else { 0.0 });
    at
}

/// `γ₁` in `γ = (1 − s) γ₀ + s γ₁`, `γ₀` being `near`: the least squares
/// value over `terms`, read in the fit `loose`.
pub(super) fn least_far(loose: &[Point], terms: &[(Weighted, Weighted, f64)], near: f64) -> f64 {
    let sum = |row: &[(usize, f64)]| {
        row.iter()
            .fold(Vector::ZERO, |acc, &(s, w)| acc + loose[s].to_vector() * w)
    };
    let (mut num, mut den) = (0.0, 0.0);
    for (cross, slope, share) in terms {
        let tangent = sum(slope);
        let rest = sum(cross) + tangent * ((1.0 - share) * near);
        let along = tangent * *share;
        num -= rest.dot(along);
        den += along.dot(along);
    }
    if den > 0.0 { num / den } else { near }
}

/// The row `cross + gamma slope`, its slots merged.
pub(super) fn gamma_row(cross: &[(usize, f64)], slope: &[(usize, f64)], gamma: f64) -> Row {
    let mut row: BTreeMap<usize, f64> = BTreeMap::new();
    for &(s, w) in cross {
        *row.entry(s).or_insert(0.0) += w;
    }
    for &(s, w) in slope {
        *row.entry(s).or_insert(0.0) += gamma * w;
    }
    row.into_iter().filter(|t| t.1 != 0.0).collect()
}

/// The rows holding curve `c` `C²` across each doubled knot inside it,
/// `knots` its knots: its second derivative the same either side, scaled
/// by the square of the width of the span before.
pub(super) fn smooth_rows(
    layout: &Layout,
    topo: &Topology,
    c: usize,
    knots: &KnotVector,
) -> Vec<Row> {
    let t = knots.knots();
    let distinct = knots.distinct();
    let mut rows = Vec::new();
    let mut first = 0;
    for (k, &(x, m)) in distinct.iter().enumerate() {
        if k > 0 && k + 1 < distinct.len() && m == 2 {
            let (left, right) = (first - 1, first + 1);
            let width = x - t[left];
            let scale = width * width;
            let mut row: BTreeMap<usize, f64> = BTreeMap::new();
            for (span, sign) in [(left, scale), (right, -scale)] {
                let bend = knots.basis_derivatives(span, x, 2);
                for (i, d) in bend[2].iter().enumerate() {
                    *row.entry(layout.curve_slot(topo, c, span - DEGREE + i))
                        .or_insert(0.0) += sign * d;
                }
            }
            rows.push(row.into_iter().filter(|e| e.1 != 0.0).collect());
        }
        first += m;
    }
    rows
}
