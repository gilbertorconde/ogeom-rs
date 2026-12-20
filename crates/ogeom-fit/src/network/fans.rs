//! The rows holding a fan's patches in one tangent plane at its point.

use super::*;

impl Fit<'_> {
    fn held_fans(&self) -> impl Iterator<Item = (&topology::Fan, bool)> {
        let fans = self
            .topo
            .fans
            .iter()
            .filter(|_| self.fans)
            .map(|f| (f, false));
        let mixed = self
            .topo
            .mixed
            .iter()
            .filter(|_| self.mixed)
            .map(|f| (f, true));
        fans.chain(mixed)
    }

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
        for (fan, mixed) in self.held_fans() {
            let v = fan.vertex;
            let mut inner = Vec::new();
            for &c in &fan.curves {
                let n = layout.along(c);
                let next = if topo.curve_ends[c].0 == v { 1 } else { n - 2 };
                let slot = layout.curve_slot(topo, c, next);
                if mixed {
                    inner.push(slot);
                } else {
                    triples.get(&slot)?;
                }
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
            // At a mixed point the spoke poles set the plane. The
            // gluing's derivative puts the pole beside each spoke in
            // it too, leaving only the middle of each ring to hold.
            let skip = if mixed { 2 } else { 1 };
            for ring in &rings {
                inner.extend_from_slice(&ring[skip..ring.len() - skip]);
            }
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
    /// of the plane bound it off nought. At a mixed point also check the
    /// coefficients and the ordinary corner normals against one direction.
    pub(super) fn fans_regular(
        &self,
        layout: &Layout,
        patch_knots: &[[KnotVector; 2]],
        poles: &[Point],
        surfaces: &[BSplineSurface],
    ) -> OgeomResult<bool> {
        for (fan, mixed) in self.held_fans() {
            let mut common = None;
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
                if mixed {
                    // The row runs along increasing u or v. Its cross
                    // product faces against S_u × S_v on sides 0 and 1.
                    let axis = *common.get_or_insert(if k < 2 { -normal } else { normal });
                    let axis = if k < 2 { -axis } else { axis };
                    if !coefficients
                        .iter()
                        .all(|c| c.cross(axis).magnitude().atan2(c.dot(axis)) <= self.tol.angular())
                    {
                        return Ok(false);
                    }
                }
            }
            if let Some(axis) = common {
                use ogeom_geom::Surface as _;
                for &(p, touch) in &self.topo.touching[fan.vertex] {
                    if self.patches[p].sides.iter().any(Vec::is_empty) {
                        continue;
                    }
                    let topology::Touch::Corner(k) = touch else {
                        return Ok(false);
                    };
                    let (u, v) = corner_chart(k);
                    let n = surfaces[p].normal_at(u, v, self.tol)?.vector();
                    if n.cross(axis).magnitude().atan2(n.dot(axis)) > self.tol.angular() {
                        return Ok(false);
                    }
                }
            }
        }
        Ok(true)
    }
}
