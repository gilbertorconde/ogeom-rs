//! Fitting over given spans and raising them while a point misses.

use super::*;

impl Fit<'_> {
    /// Fit from [`NetworkOptions::spans`] per strip, raising them while
    /// a point misses, as [`fit_network`] describes; the spans, the fit and
    /// why refinement stopped.
    pub(super) fn refine(
        &self,
        options: &NetworkOptions,
    ) -> OgeomResult<(Vec<usize>, Round, Ended)> {
        let spans = vec![options.spans; self.topo.strips];
        let current = self.round(&spans, &self.taken.at)?;
        self.refine_from(options, spans, current, None)
    }

    /// [`refine`](Self::refine) from the fit `current` at `spans`, the
    /// points where `self` takes them; the noise's variance in Mallows'
    /// criterion read off each fit's median distance, or held at `held`.
    pub(super) fn refine_from(
        &self,
        options: &NetworkOptions,
        mut spans: Vec<usize>,
        mut current: Round,
        held: Option<f64>,
    ) -> OgeomResult<(Vec<usize>, Round, Ended)> {
        let (topo, tolerance) = (self.topo, options.tolerance);
        let ended = loop {
            if current.distances.iter().all(|d| *d <= tolerance) {
                break Ended::Met;
            }
            // The patches that miss; where the variance is held, every
            // patch a point misses, strays and all.
            let patches: Vec<usize> = if held.is_some() {
                (0..self.patches.len())
                    .filter(|&p| {
                        self.taken.of_patch[p]
                            .iter()
                            .any(|&i| current.distances[i] > tolerance)
                    })
                    .collect()
            } else {
                let (missed, any, strays) =
                    self.missed(&current, tolerance, (DEGREE + 1) * (DEGREE + 1));
                if !any && strays {
                    break Ended::Strays;
                }
                missed.iter().map(|&(_, p)| p).collect()
            };
            // The strips of every patch that misses, each tried alone: a
            // patch can miss for a neighbour too coarse to follow the
            // shape, which its tangency binds it to.
            let mut tries: Vec<usize> = patches
                .iter()
                .flat_map(|&p| topo.patch_strips[p].iter().flatten().copied())
                .filter(|&s| spans[s] < options.most)
                .collect();
            tries.sort_unstable();
            tries.dedup();
            if tries.is_empty() {
                break Ended::Bounds;
            }
            // Mallows' criterion, as the single-patch refinement scores:
            // the squared distances plus twice the noise's variance per
            // free pole, the variance read off the median distance unless
            // held.
            let variance =
                held.unwrap_or_else(|| (median(&current.distances) / NORMAL_QUARTILE).powi(2));
            let score = |r: &Round| 2.0f64.mul_add(variance * precise(r.free), r.square());
            let mut best: Option<(f64, Vec<usize>, Round)> = None;
            for raised in tries {
                let mut next = spans.clone();
                next[raised] = (2 * next[raised]).min(options.most);
                let tried = self.round(&next, &self.taken.at)?;
                let scored = score(&tried);
                if best.as_ref().is_none_or(|(s, _, _)| scored < *s) {
                    best = Some((scored, next, tried));
                }
            }
            match best {
                Some((scored, next, tried)) if scored < score(&current) => {
                    spans = next;
                    current = tried;
                }
                _ => break Ended::Noise,
            }
        };
        Ok((spans, current, ended))
    }

    /// Fit over `spans` per strip, the points at `at`.
    pub(super) fn round(&self, spans: &[usize], at: &[(f64, f64)]) -> OgeomResult<Round> {
        let topo = self.topo;
        let doubled = self.doubled();
        let layout = Layout::new(topo, spans, &doubled);
        let mut patch_knots = Vec::with_capacity(self.patches.len());
        let mut patch_bounds = Vec::with_capacity(self.patches.len());
        for ([su, sv], [fu, fv]) in topo.patch_strips.iter().zip(&topo.patch_flip) {
            let (ku, bu) = run_knots(su, fu, spans, self.weights, &doubled)?;
            let (kv, bv) = run_knots(sv, fv, spans, self.weights, &doubled)?;
            patch_knots.push([ku, kv]);
            patch_bounds.push([bu, bv]);
        }
        let curve_knots: Vec<KnotVector> = topo
            .curve_strip
            .iter()
            .zip(&topo.curve_flip)
            .map(|(strips, flips)| {
                run_knots(strips, flips, spans, self.weights, &doubled).map(|k| k.0)
            })
            .collect::<OgeomResult<_>>()?;
        let locals: Vec<Local> = ogeom_core::parallel::map_ordered(
            &(0..self.patches.len()).collect::<Vec<_>>(),
            |_, &p| self.local(p, at, &patch_knots[p]),
        );

        // Without the tangency, for the ratios across each curve; the
        // patches held smooth across their junctions all the same.
        let (junctions, lines) = self.junction_rows(&layout, spans);
        let known = self.held_poles(&layout, &curve_knots)?;
        let loose_basis = if !known.is_empty() {
            self.basis_known(
                &layout,
                &junctions.values().cloned().collect::<Vec<_>>(),
                &known,
            )?
        } else if junctions.is_empty() {
            Basis::identity(layout.slots)
        } else {
            null_space(
                layout.slots,
                &junctions.values().cloned().collect::<Vec<_>>(),
            )
        };
        let loose = self.solve(&layout, &locals, &loose_basis)?;
        let junction_rows = |relaxed: &Keyed| -> Vec<Row> {
            junctions
                .iter()
                .map(|(key, row)| relaxed.get(key).unwrap_or(row).clone())
                .collect()
        };
        let mut rows: Vec<Row>;
        let mut held = true;
        let triples;
        match self.corners {
            Corners::Loose => {
                let held = self.tangency(&layout, &loose, &junctions, &lines, &mut [], &known)?;
                rows = junction_rows(&held.relaxed);
                rows.extend(held.rows);
                triples = held.held;
            }
            Corners::Whole => {
                let held = self.tangency(&layout, &loose, &junctions, &lines, &mut [], &known)?;
                rows = junction_rows(&held.relaxed);
                rows.extend(held.rows);
                triples = held.held;
                rows.extend(self.corner_rows(&layout, &loose, &curve_knots));
            }
            Corners::Spread => {
                let tangent =
                    self.tangency(&layout, &loose, &junctions, &lines, &mut [], &known)?;
                rows = junction_rows(&tangent.relaxed);
                rows.extend(tangent.rows);
                triples = tangent.held;
                match self.spread_rows(&layout, &loose, &curve_knots) {
                    Some(spread) => rows.extend(spread),
                    None => held = false,
                }
            }
            Corners::Spans => {
                let mut related: Vec<Related> = self
                    .topo
                    .span_corners
                    .iter()
                    .map(|(v, curves)| Related {
                        vertex: *v,
                        curves: curves.clone(),
                        relation: self.relate(&layout, &loose, *v, curves),
                    })
                    .collect();
                let held =
                    self.tangency(&layout, &loose, &junctions, &lines, &mut related, &known)?;
                rows = junction_rows(&held.relaxed);
                rows.extend(held.rows);
                triples = held.held;
                let untied = held.untied;
                let holding = &self.topo.spanned;
                for corner in &related {
                    let Some(relation) = &corner.relation else {
                        continue;
                    };
                    let tied = corner
                        .curves
                        .iter()
                        .all(|&c| holding.chain[c].is_some_and(|(chain, _)| !untied[chain]));
                    if !tied {
                        continue;
                    }
                    rows.extend(relation.rows());
                    for (i, &c) in corner.curves.iter().enumerate() {
                        rows.extend(self.span_rows(
                            &layout,
                            c,
                            corner.vertex,
                            relation.weights[i],
                            &curve_knots[c],
                        ));
                    }
                }
            }
        }
        if self.fans || self.mixed {
            match self.fan_rows(&layout, &loose, &triples) {
                Some(fan) => rows.extend(fan),
                None => held = false,
            }
        }
        if self.mixed {
            self.mixed_rows(&layout, &loose, &curve_knots, &mut rows)?;
        }
        let known = self.across_poles(&layout, &loose, known);
        let basis = if known.is_empty() {
            null_space(layout.slots, &rows)
        } else {
            self.basis_known(&layout, &rows, &known)?
        };
        let poles = self.solve(&layout, &locals, &basis)?;

        let mut surfaces = Vec::with_capacity(self.patches.len());
        for (p, [ku, kv]) in patch_knots.iter().enumerate() {
            let (nu, nv) = layout.dims(p);
            let mut net = Vec::with_capacity(nu * nv);
            for i in 0..nu {
                for j in 0..nv {
                    net.push(poles[layout.slot(topo, self.patches, p, (i, j))]);
                }
            }
            let grid = ControlGrid::new(net, nu, nv)?;
            surfaces.push(BSplineSurface::new(
                ku.clone(),
                kv.clone(),
                &grid,
                self.tol,
            )?);
        }
        if (self.fans || self.mixed) && held {
            held = self.fans_regular(&layout, &patch_knots, &poles, &surfaces)?;
        }
        let geometry: Vec<SurfaceGeometry> = surfaces
            .iter()
            .map(|s| SurfaceGeometry::BSpline(s.clone()))
            .collect();
        let taken = self.taken;
        let starts: Vec<usize> = (0..taken.point.len()).step_by(POINT_BATCH).collect();
        let found = ogeom_core::parallel::map_ordered(&starts, |_, &start| {
            (start..(start + POINT_BATCH).min(taken.point.len()))
                .map(|i| {
                    project_on_surface_from(
                        &geometry[taken.patch[i]],
                        taken.point[i],
                        at[i],
                        self.tol,
                    )
                })
                .collect::<OgeomResult<Vec<_>>>()
        });
        let mut feet = Vec::with_capacity(taken.point.len());
        let mut distances = Vec::with_capacity(taken.point.len());
        for batch in found {
            for foot in batch? {
                feet.push(foot.parameters);
                distances.push(foot.distance);
            }
        }
        Ok(Round {
            layout,
            patch_knots,
            patch_bounds,
            curve_knots,
            poles,
            surfaces,
            free: basis.free,
            feet,
            distances,
            held,
        })
    }

    /// The rows holding each patch `C¹` across the parameter line through
    /// the junctions of its split sides, along every row of poles across
    /// it: the pole at the junction's knot and its neighbours either side
    /// on one line, `(h₁ + h₂) J − h₂ P − h₁ Q = 0`, `h₁` and `h₂` the knot
    /// spacings either side. A row two patches hold alike (along the curve
    /// carrying the junction between them) is kept once: the spacings are
    /// each strip's weight over its spans, the same numbers from either
    /// patch.
    ///
    /// Also the lines the rows lie on: a patch's rows across one junction
    /// are one line, and lines sharing a row are one.
    fn junction_rows(&self, layout: &Layout, spans: &[usize]) -> (Keyed, Lines) {
        let topo = self.topo;
        let spacing = |s: usize| self.weights[s] / precise(spans[s]);
        let mut rows = Keyed::new();
        // Each row's first patch line and the pole before its middle there.
        let mut owner: BTreeMap<(usize, usize, usize), (usize, usize)> = BTreeMap::new();
        let mut joined = Vec::new();
        let mut patch_lines = 0;
        for p in 0..self.patches.len() {
            let (nu, nv) = layout.dims(p);
            for (dir, strips) in topo.patch_strips[p].iter().enumerate() {
                let across = if dir == 0 { nv } else { nu };
                let mut at = 0;
                for pair in strips.windows(2) {
                    at += layout.controls[pair[0]] - 1;
                    let (h1, h2) = (spacing(pair[0]), spacing(pair[1]));
                    let line = patch_lines;
                    patch_lines += 1;
                    for j in 0..across {
                        let slot = |i: usize| {
                            let pole = if dir == 0 { (i, j) } else { (j, i) };
                            layout.slot(topo, self.patches, p, pole)
                        };
                        let (mid, before, after) = (slot(at), slot(at - 1), slot(at + 1));
                        // A row shrunk to a missing side's point holds
                        // nothing.
                        if mid == before || mid == after || before == after {
                            continue;
                        }
                        let key = (mid, before.min(after), before.max(after));
                        match owner.get(&key) {
                            Some(&(first, first_before)) => {
                                joined.push((first, line, first_before != before));
                            }
                            None => {
                                owner.insert(key, (line, before));
                            }
                        }
                        rows.entry(key)
                            .or_insert_with(|| vec![(mid, h1 + h2), (before, -h2), (after, -h1)]);
                    }
                }
            }
        }
        let mut classes = topology::Classes::new(patch_lines);
        let mut torn_lines = Vec::new();
        for (a, b, odd) in joined {
            if !classes.join(a, b, odd) {
                torn_lines.push(a);
            }
        }
        let (named, count) = classes.numbered(0..patch_lines);
        let mut torn = vec![false; count];
        for line in torn_lines {
            if let Some(id) = named[line] {
                torn[id] = true;
            }
        }
        let of = owner
            .into_iter()
            .map(|(key, (line, _))| {
                let flip = classes.find(line).1;
                (key, (named[line].unwrap_or(0), flip))
            })
            .collect();
        (rows, Lines { of, count, torn })
    }

    /// Patch `p`'s normal equations over its own net.
    fn local(&self, p: usize, at: &[(f64, f64)], [ku, kv]: &[KnotVector; 2]) -> Local {
        let (nu, nv) = (ku.control_point_count(), kv.control_point_count());
        let band = DEGREE * nv + DEGREE;
        let mut lower = vec![vec![0.0; band + 1]; nu * nv];
        let mut rhs = vec![[0.0; 3]; nu * nv];
        let mine = &self.taken.of_patch[p];
        if !mine.is_empty() {
            let share = 1.0 / precise(mine.len());
            let mut terms: Vec<(usize, f64)> = Vec::with_capacity((DEGREE + 1) * (DEGREE + 1));
            for &i in mine {
                let (u, v) = at[i];
                let q = self.taken.point[i];
                let (us, vs) = (ku.span_unchecked(u), kv.span_unchecked(v));
                let (bu, bv) = (ku.basis(us, u), kv.basis(vs, v));
                terms.clear();
                for (a, x) in bu.iter().enumerate() {
                    for (b, y) in bv.iter().enumerate() {
                        terms.push(((us - DEGREE + a) * nv + vs - DEGREE + b, x * y));
                    }
                }
                for (k, &(r, x)) in terms.iter().enumerate() {
                    rhs[r][0] += share * x * q.x;
                    rhs[r][1] += share * x * q.y;
                    rhs[r][2] += share * x * q.z;
                    for &(c, y) in &terms[..=k] {
                        let (r, c) = if r >= c { (r, c) } else { (c, r) };
                        lower[r][r - c] += share * x * y;
                    }
                }
            }
        }
        if self.smoothing > 0.0 {
            let (gu, gv) = (derivative_grams(ku), derivative_grams(kv));
            for a in 0..nu {
                for b in 0..nv {
                    let r = a * nv + b;
                    for c in a.saturating_sub(DEGREE)..=a {
                        for d in b.saturating_sub(DEGREE)..(b + DEGREE + 1).min(nv) {
                            let col = c * nv + d;
                            if col > r {
                                continue;
                            }
                            let (f, x) = (a.min(c), a.abs_diff(c));
                            let (e, y) = (b.min(d), b.abs_diff(d));
                            let energy = gu[2][f][x] * gv[0][e][y]
                                + 2.0 * gu[1][f][x] * gv[1][e][y]
                                + gu[0][f][x] * gv[2][e][y];
                            lower[r][r - col] += self.smoothing * energy;
                        }
                    }
                }
            }
        }
        Local {
            nv,
            band,
            lower,
            rhs,
        }
    }

    /// Solve the patches' equations together over the free unknowns of
    /// `basis`; every slot's pole.
    fn solve(&self, layout: &Layout, locals: &[Local], basis: &Basis) -> OgeomResult<Vec<Point>> {
        let mut normal = Lower::default();
        let mut rhs = vec![vec![0.0; basis.free]; 3];
        for (p, local) in locals.iter().enumerate() {
            let slot_of =
                |r: usize| layout.slot(self.topo, self.patches, p, (r / local.nv, r % local.nv));
            // With prescribed slots the least squares is over the free part
            // alone: each patch's right-hand side less its normal matrix
            // times the prescribed constants.
            let shifted: Option<Vec<[f64; 3]>> = basis.offset.as_ref().map(|offset| {
                let mut shifted = local.rhs.clone();
                for (r, row) in local.lower.iter().enumerate() {
                    for (d, &value) in row.iter().enumerate().take(local.band.min(r) + 1) {
                        if value == 0.0 {
                            continue;
                        }
                        let (cr, cc) = (offset[slot_of(r)], offset[slot_of(r - d)]);
                        for axis in 0..3 {
                            shifted[r][axis] -= value * cc[axis];
                            if d > 0 {
                                shifted[r - d][axis] -= value * cr[axis];
                            }
                        }
                    }
                }
                shifted
            });
            let local_rhs = shifted.as_ref().unwrap_or(&local.rhs);
            for (r, row) in local.lower.iter().enumerate() {
                let sr = &basis.of_slot[slot_of(r)];
                for (y, z) in sr {
                    for (side, value) in rhs.iter_mut().zip(local_rhs[r]) {
                        side[*y] += z * value;
                    }
                }
                for (d, &value) in row.iter().enumerate().take(local.band.min(r) + 1) {
                    if value == 0.0 {
                        continue;
                    }
                    if d == 0 {
                        for &(y1, z1) in sr {
                            for &(y2, z2) in sr {
                                normal.add(y1, y2, z1 * z2 * value);
                            }
                        }
                    } else {
                        let sc = &basis.of_slot[slot_of(r - d)];
                        for &(y1, z1) in sr {
                            for &(y2, z2) in sc {
                                normal.add(y1, y2, z1 * z2 * value);
                                normal.add(y2, y1, z1 * z2 * value);
                            }
                        }
                    }
                }
            }
        }
        let Some(solved) = solve_spd(basis.free, &normal, &rhs) else {
            ogeom_bail!(
                Numeric,
                "the network's system is singular; raise the smoothing so the fairing settles \
                 the poles no point reaches"
            );
        };
        Ok(basis
            .of_slot
            .iter()
            .enumerate()
            .map(|(s, combo)| {
                let mut p = [0.0; 3];
                for &(y, z) in combo {
                    for (axis, value) in p.iter_mut().enumerate() {
                        *value += z * solved[axis][y];
                    }
                }
                if let Some(offset) = &basis.offset {
                    for (value, constant) in p.iter_mut().zip(offset[s]) {
                        *value += constant;
                    }
                }
                Point::new(p[0], p[1], p[2])
            })
            .collect())
    }
}
