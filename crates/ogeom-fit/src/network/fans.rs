//! The rows holding a fan's patches in one tangent plane at its point.

use super::*;

impl Fit<'_> {
    /// The slot of the pole one row into patch side `user` beside curve
    /// `c`'s pole `q`.
    /// The slots of the row of poles one in from the missing side of fan
    /// patch `p`, `k` that side, along the patch's knots in that side's
    /// direction: its ends the poles next to the fan's point of the curves
    /// either side.
    fn fan_ring(&self, layout: &Layout, (p, k): (usize, usize)) -> Vec<usize> {
        let (nu, nv) = layout.dims(p);
        let pole = |w: usize| match k {
            0 => (w, 1),
            1 => (nu - 2, w),
            2 => (w, nv - 2),
            _ => (1, w),
        };
        let along = if k % 2 == 0 { nu } else { nv };
        (0..along)
            .map(|w| layout.slot(self.topo, self.patches, p, pole(w)))
            .collect()
    }

    /// The rows holding each fan's patches to one tangent plane at its
    /// point; `None` where a curve into a fan is not held by its triple
    /// next to the point, or the poles round it are not spread over a
    /// plane in the fit `loose`.
    ///
    /// At a fan's point every patch's cross derivative along its missing
    /// side is nought, and its normal there is the limit `S_d × S_dw`, `d`
    /// across the side and `w` along it: from the point to the row of poles
    /// one in from the side, crossed with that row's own derivative. The
    /// patches share a tangent plane there where those rows, every patch's,
    /// lie in one plane through the point. That plane is an unknown
    /// direction, which rows on the poles cannot name, so the rows are laid
    /// out as they lie in the fit without the constraints, projected on
    /// the plane through the point that their consecutive poles' cross
    /// products, each row walked as its patch walks round, sum to the
    /// normal of: each pole is held to two of them, the
    /// anchors, as `P − (1 − α − β) V − α A − β B = 0`, `α` and `β` its
    /// coordinates there against theirs. The plane and the layout's scale
    /// and shear stay free through `A` and `B`. A pole next to the point on
    /// a curve into the fan is held instead by the curve's triple, which
    /// puts it on the line through the poles beside it.
    pub(super) fn fan_rows(
        &self,
        layout: &Layout,
        loose: &[Point],
        triples: &BTreeMap<usize, (usize, usize, f64)>,
    ) -> Option<Vec<Row>> {
        let topo = self.topo;
        let mut rows = Vec::new();
        for fan in &topo.fans {
            let v = fan.vertex;
            for &c in &fan.curves {
                let n = layout.along(c);
                let next = if topo.curve_ends[c].0 == v { 1 } else { n - 2 };
                triples.get(&layout.curve_slot(topo, c, next))?;
            }
            let rings: Vec<Vec<usize>> = fan
                .patches
                .iter()
                .map(|&side| self.fan_ring(layout, side))
                .collect();
            let e = |slot: usize| loose[slot] - loose[v];
            // Each row walked as its patch walks its missing side, which
            // turns every patch's one way round the point.
            let mut normal = Vector::ZERO;
            for (ring, &(_, k)) in rings.iter().zip(&fan.patches) {
                for w in ring.windows(2) {
                    let turn = e(w[0]).cross(e(w[1]));
                    normal += if k < 2 { turn } else { -turn };
                }
            }
            let inner: Vec<usize> = rings
                .iter()
                .flat_map(|ring| ring[1..ring.len() - 1].iter().copied())
                .collect();
            let first = e(inner[0]);
            let x = first - normal * (first.dot(normal) / normal.dot(normal));
            let x = x / x.magnitude();
            let y = (normal / normal.magnitude()).cross(x);
            let flat = |slot: usize| {
                let d = e(slot);
                (d.dot(x), d.dot(y))
            };
            let flats: Vec<(f64, f64)> = inner.iter().map(|&s| flat(s)).collect();
            let (ax, ay) = flats[0];
            let cross = |(bx, by): (f64, f64)| ax.mul_add(by, -(ay * bx));
            let b = (1..flats.len()).max_by(|&i, &j| {
                let sine = |k: usize| {
                    let (bx, by) = flats[k];
                    cross(flats[k]).abs() / bx.hypot(by)
                };
                sine(i).total_cmp(&sine(j))
            })?;
            let det = cross(flats[b]);
            if !(det.abs() > 0.0 && det.is_finite()) {
                return None;
            }
            let (bx, by) = flats[b];
            for (i, &(px, py)) in flats.iter().enumerate() {
                if i == 0 || i == b {
                    continue;
                }
                let alpha = px.mul_add(by, -(py * bx)) / det;
                let beta = ax.mul_add(py, -(ay * px)) / det;
                if !(alpha.is_finite() && beta.is_finite()) {
                    return None;
                }
                rows.push(vec![
                    (inner[i], 1.0),
                    (inner[0], -alpha),
                    (inner[b], -beta),
                    (v, alpha + beta - 1.0),
                ]);
            }
        }
        Some(rows)
    }

    /// Whether every fan patch's normal at its fan's point, held to one
    /// plane by [`fan_rows`](Self::fan_rows), is defined all along its
    /// missing side and points one way there: the limit normal is
    /// `(R − V) × R'` along the row `R` of poles one in from the side, a
    /// spline whose Bernstein coefficients, span by span, all on one side
    /// of the plane bound it off nought. Across each curve into the fan
    /// the triples hold the two patches' normals alike, and so up to the
    /// point, so every patch's normal there is the same.
    pub(super) fn fans_regular(
        &self,
        layout: &Layout,
        patch_knots: &[[KnotVector; 2]],
        poles: &[Point],
    ) -> OgeomResult<bool> {
        for fan in &self.topo.fans {
            let at = poles[fan.vertex];
            for &(p, k) in &fan.patches {
                let ring: Vec<Vector> = self
                    .fan_ring(layout, (p, k))
                    .iter()
                    .map(|&s| poles[s] - at)
                    .collect();
                let segments = ogeom_math::bspline::to_bezier_segments(
                    &patch_knots[p][k % 2],
                    &ring,
                    self.tol,
                )?;
                // `(R − V) × R'` over each span as a quintic, from the
                // cubic's poles `b` and its derivative's, `Δb`: each
                // coefficient the sum of `C(3,i) C(2,j) b_i × Δb_j` over
                // `i + j = k`, over `C(5,k)`, dropping the derivative's
                // positive scale.
                const CUBIC: [f64; 4] = [1.0, 3.0, 3.0, 1.0];
                const QUADRATIC: [f64; 3] = [1.0, 2.0, 1.0];
                const QUINTIC: [f64; 6] = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];
                let mut coefficients = Vec::new();
                for (_, b) in &segments {
                    let d: Vec<Vector> = b.windows(2).map(|w| w[1] - w[0]).collect();
                    for (n, &q) in QUINTIC.iter().enumerate() {
                        let mut sum = Vector::ZERO;
                        for (i, &ci) in CUBIC.iter().enumerate() {
                            if let Some(j) = n.checked_sub(i)
                                && j < 3
                            {
                                sum += b[i].cross(d[j]) * (ci * QUADRATIC[j]);
                            }
                        }
                        coefficients.push(sum / q);
                    }
                }
                let normal = coefficients.iter().fold(Vector::ZERO, |a, &c| a + c);
                if !coefficients.iter().all(|c| c.dot(normal) > 0.0) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}
