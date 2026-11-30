//! The curves drawn as points, the corners, and where each strip's knots
//! and each pole's slot fall.

use super::*;

/// A count as a float.
#[allow(clippy::cast_precision_loss, reason = "counts far below 2^52")]
pub(super) fn precise(n: usize) -> f64 {
    n as f64
}

/// The median of non-empty `values`: the mean of the middle two of an even
/// count.
pub(super) fn median(values: &[f64]) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let k = sorted.len() / 2;
    if sorted.len().is_multiple_of(2) {
        f64::midpoint(sorted[k - 1], sorted[k])
    } else {
        sorted[k]
    }
}

/// Each curve as points along it.
pub(super) fn drawn_curves(
    curves: &[CurveDef],
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<Vec<Point>>> {
    let mut out = Vec::with_capacity(curves.len());
    for (c, def) in curves.iter().enumerate() {
        let points = match def {
            CurveDef::Polyline(points) => points.clone(),
            CurveDef::Curve { curve, range } => {
                let deflection = ogeom_mesh::Deflection {
                    chord: tolerance,
                    ..ogeom_mesh::Deflection::default()
                };
                ogeom_mesh::discretize(curve, *range, deflection, tol)?.points
            }
        };
        if points.len() < 2 {
            ogeom_bail!(Construction, "curve {c} has fewer than two points");
        }
        if let Some(p) = points
            .iter()
            .find(|p| !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()))
        {
            ogeom_bail!(Construction, "curve {c}'s point {p:?} is not finite");
        }
        out.push(points);
    }
    Ok(out)
}

/// `A x = b` for a small dense `A` and three right-hand sides, by Gaussian
/// elimination with partial pivoting; `None` where a pivot vanishes.
pub(super) fn solve_dense(mut a: Vec<Vec<f64>>, mut b: Vec<[f64; 3]>) -> Option<Vec<[f64; 3]>> {
    let n = a.len();
    for col in 0..n {
        let pivot = (col..n).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        if a[pivot][col] == 0.0 || !a[pivot][col].is_finite() {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        let (head, tail) = a.split_at_mut(col + 1);
        let (b_head, b_tail) = b.split_at_mut(col + 1);
        let (pivot_row, pivot_b) = (&head[col], b_head[col]);
        for (row, rhs) in tail.iter_mut().zip(b_tail.iter_mut()) {
            let f = row[col] / pivot_row[col];
            if f == 0.0 {
                continue;
            }
            for (entry, p) in row[col..].iter_mut().zip(&pivot_row[col..]) {
                *entry -= f * p;
            }
            for (entry, p) in rhs.iter_mut().zip(pivot_b) {
                *entry -= f * p;
            }
        }
    }
    let mut x = vec![[0.0; 3]; n];
    for row in (0..n).rev() {
        let mut sum = b[row];
        for (k, coefficient) in a[row].iter().enumerate().skip(row + 1) {
            for (s, known) in sum.iter_mut().zip(x[k]) {
                *s -= coefficient * known;
            }
        }
        x[row] = sum.map(|s| s / a[row][row]);
    }
    Some(x)
}

/// Each vertex: the mean of the curve ends that meet there, all within the
/// tolerance of it.
pub(super) fn corner_points(
    topo: &Topology,
    drawn: &[Vec<Point>],
    tolerance: f64,
) -> OgeomResult<Vec<Point>> {
    let mut sums = vec![(Vector::ZERO, 0usize); topo.vertices];
    let ends = |c: usize| {
        let d = &drawn[c];
        (d[0], d[d.len() - 1])
    };
    for (c, &(a, b)) in topo.curve_ends.iter().enumerate() {
        let (pa, pb) = ends(c);
        sums[a].0 += pa.to_vector();
        sums[a].1 += 1;
        sums[b].0 += pb.to_vector();
        sums[b].1 += 1;
    }
    let corners: Vec<Point> = sums
        .iter()
        .map(|(s, n)| Point::ORIGIN + *s / precise((*n).max(1)))
        .collect();
    for (c, &(a, b)) in topo.curve_ends.iter().enumerate() {
        let (pa, pb) = ends(c);
        for (v, p) in [(a, pa), (b, pb)] {
            let off = p.distance(corners[v]);
            if off > tolerance {
                ogeom_bail!(
                    Construction,
                    "curve {c} ends {off} from the corner it meets other curves at, \
                     beyond the tolerance"
                );
            }
        }
    }
    Ok(corners)
}

/// A knot vector of `spans` even spans over the unit interval.
fn even_knots(spans: usize) -> OgeomResult<KnotVector> {
    KnotVector::clamped_uniform(DEGREE, spans + DEGREE)
}

/// A knot vector's Greville abscissae: where each pole sits along it.
pub(super) fn greville(knots: &KnotVector) -> Vec<f64> {
    let t = knots.knots();
    (0..knots.control_point_count())
        .map(|i| t[i + 1..=i + DEGREE].iter().sum::<f64>() / precise(DEGREE))
        .collect()
}

/// Each strip's weight: the mean length of the curves that cross it alone,
/// which sets its share of a run of strips joined at junctions. One for a
/// strip no such curve crosses, which no junction then bounds.
pub(super) fn strip_weights(topo: &Topology, drawn: &[Vec<Point>]) -> Vec<f64> {
    let mut sums = vec![(0.0, 0usize); topo.strips];
    for (c, strips) in topo.curve_strip.iter().enumerate() {
        if let [s] = strips.as_slice() {
            sums[*s].0 += drawn[c]
                .windows(2)
                .map(|w| w[0].distance(w[1]))
                .sum::<f64>();
            sums[*s].1 += 1;
        }
    }
    sums.iter()
        .map(|&(sum, n)| if n > 0 { sum / precise(n) } else { 1.0 })
        .collect()
}

/// Which knots inside a strip are doubled.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(super) struct Doubled {
    /// Each end's first knot in, in the strip's own direction.
    pub(super) ends: [bool; 2],
    /// Every knot inside it.
    pub(super) every: bool,
}

/// How many knots each strip takes beyond one per span: one for each knot
/// inside it that is doubled.
fn extra_knots(spans: usize, doubled: Doubled) -> usize {
    let ends = doubled.ends;
    match spans {
        1 => 0,
        _ if doubled.every => spans - 1,
        2 => usize::from(ends[0] || ends[1]),
        _ => usize::from(ends[0]) + usize::from(ends[1]),
    }
}

/// The knots of a run of strips over the unit interval, and the bounds of
/// each strip's share of it: each strip's spans even over its share, the
/// shares in proportion to the strips' weights, and a knot of multiplicity
/// the degree at each junction between two strips, where the run's poles
/// pass through the junction's. `flips` says which strips the run crosses
/// against their own direction, and `doubled` which knots inside each
/// strip are doubled (none where it is empty).
pub(super) fn run_knots(
    strips: &[usize],
    flips: &[bool],
    spans: &[usize],
    weights: &[f64],
    doubled: &[Doubled],
) -> OgeomResult<(KnotVector, Vec<f64>)> {
    let ends = |s: usize| doubled.get(s).copied().unwrap_or_default();
    if let [one] = strips
        && extra_knots(spans[*one], ends(*one)) == 0
    {
        return Ok((even_knots(spans[*one])?, vec![0.0, 1.0]));
    }
    let total: f64 = strips.iter().map(|&s| weights[s]).sum();
    let mut bounds = vec![0.0];
    let mut run = 0.0;
    for (i, &s) in strips.iter().enumerate() {
        run += weights[s];
        bounds.push(if i + 1 == strips.len() {
            1.0
        } else {
            run / total
        });
    }
    let mut knots = vec![0.0; DEGREE + 1];
    for (i, &s) in strips.iter().enumerate() {
        let (a, b) = (bounds[i], bounds[i + 1]);
        let (
            n,
            Doubled {
                ends: [first, last],
                every,
            },
        ) = (spans[s], ends(s));
        let flip = flips.get(i).copied().unwrap_or(false);
        for k in 1..n {
            let x = if strips.len() == 1 {
                precise(k) / precise(n)
            } else {
                (b - a).mul_add(precise(k) / precise(n), a)
            };
            // The knot's place counted in the strip's own direction.
            let own = if flip { n - k } else { k };
            let twice = every || (own == 1 && first) || (own == n - 1 && last);
            knots.extend(core::iter::repeat_n(x, 1 + usize::from(twice)));
        }
        if i + 1 < strips.len() {
            knots.extend(core::iter::repeat_n(b, DEGREE));
        }
    }
    knots.extend(core::iter::repeat_n(1.0, DEGREE + 1));
    Ok((KnotVector::new(knots, DEGREE)?, bounds))
}

/// The poles of a run of strips of `controls` poles each, a junction's
/// pole shared by the strips either side.
fn run_poles(controls: &[usize], strips: &[usize]) -> usize {
    strips.iter().map(|&s| controls[s]).sum::<usize>() + 1 - strips.len()
}

/// Where the poles of the patches' nets stand among the unknowns: a slot
/// per vertex, per inner pole of each curve and per inner pole of each
/// patch.
pub(super) struct Layout {
    /// The poles along each strip.
    pub(super) controls: Vec<usize>,
    /// Each curve's poles.
    curve_poles: Vec<usize>,
    /// Each patch's net, `u` poles by `v` poles.
    dims: Vec<(usize, usize)>,
    /// Each curve's first inner pole's slot.
    pub(super) curve_base: Vec<usize>,
    /// Each patch's first inner pole's slot.
    patch_base: Vec<usize>,
    /// How many slots there are.
    pub(super) slots: usize,
}

impl Layout {
    /// The layout over `spans` per strip, the knots inside each strip
    /// `doubled` names doubled.
    pub(super) fn new(topo: &Topology, spans: &[usize], doubled: &[Doubled]) -> Self {
        let controls: Vec<usize> = spans
            .iter()
            .zip(doubled)
            .map(|(&s, &ends)| s + DEGREE + extra_knots(s, ends))
            .collect();
        let curve_poles: Vec<usize> = topo
            .curve_strip
            .iter()
            .map(|strips| run_poles(&controls, strips))
            .collect();
        let dims: Vec<(usize, usize)> = topo
            .patch_strips
            .iter()
            .map(|[u, v]| (run_poles(&controls, u), run_poles(&controls, v)))
            .collect();
        let mut next = topo.vertices;
        let curve_base = curve_poles
            .iter()
            .map(|&n| {
                let base = next;
                next += n - 2;
                base
            })
            .collect();
        let patch_base = dims
            .iter()
            .map(|&(nu, nv)| {
                let base = next;
                next += (nu - 2) * (nv - 2);
                base
            })
            .collect();
        Self {
            controls,
            curve_poles,
            dims,
            curve_base,
            patch_base,
            slots: next,
        }
    }

    /// A patch's net, `u` poles by `v` poles.
    pub(super) fn dims(&self, p: usize) -> (usize, usize) {
        self.dims[p]
    }

    /// A curve's poles.
    pub(super) fn along(&self, c: usize) -> usize {
        self.curve_poles[c]
    }

    /// The slot of a curve's pole `q`.
    pub(super) fn curve_slot(&self, topo: &Topology, c: usize, q: usize) -> usize {
        let n = self.along(c);
        let (a, b) = topo.curve_ends[c];
        if q == 0 {
            a
        } else if q == n - 1 {
            b
        } else {
            self.curve_base[c] + q - 1
        }
    }

    /// How many poles along side `k` of patch `p`'s walk curve `c`'s pole
    /// `q` stands.
    pub(super) fn walk_index(
        &self,
        patches: &[ChainedPatch],
        (p, k): (usize, usize),
        c: usize,
        q: usize,
    ) -> usize {
        let mut offset = 0;
        for piece in &patches[p].sides[k] {
            let n = self.along(piece.curve);
            if piece.curve == c {
                return offset + if piece.reversed { n - 1 - q } else { q };
            }
            offset += n - 1;
        }
        offset
    }

    /// The slot of pole `(i, j)` of patch `p`.
    pub(super) fn slot(
        &self,
        topo: &Topology,
        patches: &[ChainedPatch],
        p: usize,
        (i, j): (usize, usize),
    ) -> usize {
        let (nu, nv) = self.dims(p);
        let corners = topo.corner_vertex[p];
        let (k, w) = match (i, j) {
            (0, 0) => return corners[0],
            (x, 0) if x == nu - 1 => return corners[1],
            (x, y) if x == nu - 1 && y == nv - 1 => return corners[2],
            (0, y) if y == nv - 1 => return corners[3],
            (_, 0) => (0, i),
            (x, _) if x == nu - 1 => (1, j),
            (_, y) if y == nv - 1 => (2, nu - 1 - i),
            (0, _) => (3, nv - 1 - j),
            _ => return self.patch_base[p] + (i - 1) * (nv - 2) + (j - 1),
        };
        // The curve of the side the pole lies on, its curves' poles laid
        // end to end along the walk, a junction's pole shared.
        let mut offset = 0;
        for piece in &patches[p].sides[k] {
            let n = self.along(piece.curve);
            if w < offset + n {
                let q = w - offset;
                return self.curve_slot(
                    topo,
                    piece.curve,
                    if piece.reversed { n - 1 - q } else { q },
                );
            }
            offset += n - 1;
        }
        corners[k]
    }
}

/// The pole of side `k` of an `nu` by `nv` net at `w` poles along its
/// walk, and the pole one row in from it.
pub(super) fn side_pole(
    k: usize,
    w: usize,
    (nu, nv): (usize, usize),
) -> ((usize, usize), (usize, usize)) {
    match k {
        0 => ((w, 0), (w, 1)),
        1 => ((nu - 1, w), (nu - 2, w)),
        2 => ((nu - 1 - w, nv - 1), (nu - 1 - w, nv - 2)),
        _ => ((0, nv - 1 - w), (1, nv - 1 - w)),
    }
}

/// The chart point of a patch's corner `k`.
pub(super) fn corner_chart(k: usize) -> (f64, f64) {
    match k % 4 {
        0 => (0.0, 0.0),
        1 => (1.0, 0.0),
        2 => (1.0, 1.0),
        _ => (0.0, 1.0),
    }
}

/// The strips along the walk of each curve of side `k` of patch `p`.
pub(super) fn side_parts(
    topo: &Topology,
    patches: &[ChainedPatch],
    (p, k): (usize, usize),
) -> Vec<usize> {
    patches[p].sides[k]
        .iter()
        .map(|s| topo.curve_strip[s.curve].len())
        .collect()
}

/// The share of side `k`'s walk, from its start, that its `i`-th curve
/// covers, `parts` the strips each of its curves crosses in walking order
/// and `bounds` the bounds of the shares of the strips along the side's
/// direction.
pub(super) fn walk_share(k: usize, i: usize, parts: &[usize], bounds: &[f64]) -> (f64, f64) {
    if parts.len() < 2 {
        return (0.0, 1.0);
    }
    let m = bounds.len() - 1;
    let (from, to) = (
        parts[..i].iter().sum::<usize>(),
        parts[..=i].iter().sum::<usize>(),
    );
    if k < 2 {
        (bounds[from], bounds[to])
    } else {
        (1.0 - bounds[m - from], 1.0 - bounds[m - to])
    }
}

/// Which curve of side `k` holds the point at `x` along the side's
/// direction, `parts` the strips each of its curves crosses in walking
/// order and `bounds` the bounds of the shares of its strips.
pub(super) fn piece_at(k: usize, x: f64, parts: &[usize], bounds: &[f64]) -> usize {
    if parts.len() < 2 {
        return 0;
    }
    let m = bounds.len() - 1;
    let strip = bounds[1..m].iter().filter(|&&b| x > b).count();
    let walked = if k < 2 { strip } else { m - 1 - strip };
    let mut end = 0;
    for (i, n) in parts.iter().enumerate() {
        end += n;
        if walked < end {
            return i;
        }
    }
    parts.len() - 1
}
