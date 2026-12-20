//! The poles the held curves prescribe, and the knots doubled at corners.

use super::*;

impl Fit<'_> {
    /// The slots the held curves prescribe at this round's knots: each
    /// curve's end poles at the corners, the poles beside them set by the
    /// caller's curve's own derivative at its ends (so two held curves
    /// running on through a point leave it along one line), and the rest
    /// the least-squares projection of the caller's curve on `knots[c]`,
    /// read at the Gauss nodes of every span.
    pub(super) fn held_poles(
        &self,
        layout: &Layout,
        knots: &[KnotVector],
    ) -> OgeomResult<Vec<(usize, [f64; 3])>> {
        let mut known: Vec<(usize, [f64; 3])> = Vec::new();
        for (c, held) in self.held.iter().enumerate() {
            let Some(held) = held else {
                continue;
            };
            let k = &knots[c];
            let t = k.knots();
            let n = layout.along(c);
            let (a, b) = self.topo.curve_ends[c];
            let p = precise(DEGREE);
            // The fixed poles: the ends, and beside them the poles the
            // end derivatives set, `C'(0) = p (P₁ − P₀) / (t_{p+1} − t₁)`.
            let mut fixed: Vec<Option<Point>> = vec![None; n];
            let (start, end) = (self.vertex_points[a], self.vertex_points[b]);
            fixed[0] = Some(start);
            fixed[n - 1] = Some(end);
            fixed[1] = Some(start + held.d1(0.0, self.tol)? * ((t[DEGREE + 1] - t[1]) / p));
            fixed[n - 2] =
                Some(end - held.d1(1.0, self.tol)? * ((t[n - 1 + DEGREE] - t[n - 1]) / p));
            let free: Vec<usize> = (0..n).filter(|&q| fixed[q].is_none()).collect();
            let row_of = |q: usize| free.iter().position(|&f| f == q);
            let mut gram = vec![vec![0.0; free.len()]; free.len()];
            let mut rhs = vec![[0.0; 3]; free.len()];
            if !free.is_empty() {
                for span in DEGREE..t.len() - DEGREE - 1 {
                    let (lo, hi) = (t[span], t[span + 1]);
                    if hi <= lo {
                        continue;
                    }
                    let (mid, half) = (f64::midpoint(lo, hi), (hi - lo) / 2.0);
                    for (x, w) in GAUSS {
                        let u = half.mul_add(x, mid);
                        let basis = k.basis(span, u);
                        let mut residual = held.at(u, self.tol)?.to_vector();
                        for (i, value) in basis.iter().enumerate() {
                            if let Some(pole) = fixed[span - DEGREE + i] {
                                residual -= pole.to_vector() * *value;
                            }
                        }
                        let weight = w * half;
                        for (i, vi) in basis.iter().enumerate() {
                            let Some(row) = row_of(span - DEGREE + i) else {
                                continue;
                            };
                            rhs[row][0] += weight * vi * residual.x;
                            rhs[row][1] += weight * vi * residual.y;
                            rhs[row][2] += weight * vi * residual.z;
                            for (j, vj) in basis.iter().enumerate() {
                                if let Some(column) = row_of(span - DEGREE + j) {
                                    gram[row][column] += weight * vi * vj;
                                }
                            }
                        }
                    }
                }
            }
            let solved = solve_dense(gram, rhs).ok_or_else(|| {
                ogeom_core::ogeom_err!(
                    Numeric,
                    "held curve {c} does not settle its poles on its knots"
                )
            })?;
            for (q, pole) in fixed.iter().enumerate() {
                if let Some(pole) = pole {
                    known.push((layout.curve_slot(self.topo, c, q), [pole.x, pole.y, pole.z]));
                }
            }
            for (&q, pole) in free.iter().zip(solved) {
                known.push((layout.curve_slot(self.topo, c, q), pole));
            }
        }
        // A corner two held curves share is prescribed once.
        known.sort_by_key(|&(slot, _)| slot);
        known.dedup_by_key(|&mut (slot, _)| slot);
        Ok(known)
    }

    /// `known` with the poles one row in from each curve held across
    /// prescribed too: each moved from where the fit without them put it to
    /// the nearest point at which its step off every pole of a held curve
    /// beside it goes as that curve's [`Across`] says. A pole a held curve
    /// already prescribes stays as it is.
    pub(super) fn across_poles(
        &self,
        layout: &Layout,
        loose: &[Point],
        mut known: Vec<(usize, [f64; 3])>,
    ) -> Vec<(usize, [f64; 3])> {
        if self.across.iter().all(Option::is_none) {
            return known;
        }
        // Each inner slot's conditions: unit rows `a·P = a·B`.
        let mut asked: BTreeMap<usize, Vec<(Vector, Point)>> = BTreeMap::new();
        for (p, patch) in self.patches.iter().enumerate() {
            let dims = layout.dims(p);
            for (k, side) in patch.sides.iter().enumerate() {
                let mut offset = 0;
                for piece in side {
                    let n = layout.along(piece.curve);
                    if let Some(how) = self.across[piece.curve] {
                        for w in offset..offset + n {
                            let (base, inner) = side_pole(k, w, dims);
                            let (bs, is) = (
                                layout.slot(self.topo, self.patches, p, base),
                                layout.slot(self.topo, self.patches, p, inner),
                            );
                            let b = loose[bs];
                            let rows = asked.entry(is).or_default();
                            match how {
                                Across::Plane(normal) => {
                                    rows.push((normal / normal.magnitude(), b));
                                }
                                Across::Along(along) => {
                                    let d = along / along.magnitude();
                                    let pick = if d.x.abs() < 0.9 {
                                        Vector::new(1.0, 0.0, 0.0)
                                    } else {
                                        Vector::new(0.0, 1.0, 0.0)
                                    };
                                    let e1 = d.cross(pick);
                                    let e1 = e1 / e1.magnitude();
                                    rows.push((e1, b));
                                    rows.push((d.cross(e1), b));
                                }
                            }
                        }
                    }
                    offset += n - 1;
                }
            }
        }
        // A pole of a curve two patches share is placed by that curve's
        // pole triples, which keep it on the conditions its neighbours
        // meet; it is not held twice.
        let shared = |slot: usize| -> bool {
            (0..self.topo.users.len()).any(|c| {
                let base = layout.curve_base[c];
                self.topo.users[c].len() == 2 && (base..base + layout.along(c) - 2).contains(&slot)
            })
        };
        for (slot, rows) in asked {
            if known.iter().any(|&(s, _)| s == slot) || shared(slot) {
                continue;
            }
            // The nearest point meeting every row: each row made
            // orthogonal to those before it, a row that repeats them
            // dropped, and the point moved along each in turn.
            let mut p = loose[slot];
            let mut basis: Vec<(Vector, f64)> = Vec::new();
            for (a, b) in rows {
                let mut a = a;
                let mut target = a.dot(b.to_vector());
                for &(q, t) in &basis {
                    let along = a.dot(q);
                    a -= q * along;
                    target -= along * t;
                }
                let length = a.magnitude();
                if length <= self.tol.angular().sqrt() {
                    continue;
                }
                let (a, target) = (a / length, target / length);
                basis.push((a, target));
                p += a * (target - a.dot(p.to_vector()));
            }
            known.push((slot, [p.x, p.y, p.z]));
        }
        known.sort_by_key(|&(slot, _)| slot);
        known
    }

    /// The basis over `rows` with the held slots prescribed, refused by
    /// name where a row asks the held curves for what they do not hold.
    pub(super) fn basis_known(
        &self,
        layout: &Layout,
        rows: &[Row],
        known: &[(usize, [f64; 3])],
    ) -> OgeomResult<Basis> {
        null_space_known(layout.slots, rows, known).ok_or_else(|| {
            ogeom_core::ogeom_err!(
                Construction,
                "a held curve breaks a condition the network holds across it"
            )
        })
    }

    /// The curves held by the pole triples, as the corners and fans are
    /// held.
    pub(super) fn holding(&self) -> &topology::Holding {
        match (self.corners == Corners::Spans, self.fans) {
            (true, false) => &self.topo.spanned,
            (false, false) => &self.topo.plain,
            (true, true) => &self.topo.spanned_fans,
            (false, true) => &self.topo.plain_fans,
        }
    }

    /// Which knots inside each strip are doubled: the first knot in from
    /// the end at each corner held by its spans, of each curve into it, and
    /// every knot inside the strip of each curve into a corner whose gluing
    /// is spread along its curves.
    pub(super) fn doubled(&self) -> Vec<Doubled> {
        let topo = self.topo;
        let mut doubled = vec![Doubled::default(); topo.strips];
        if self.corners == Corners::Spans {
            for (v, curves) in &topo.span_corners {
                for &c in curves {
                    let starts = topo.curve_ends[c].0 == *v;
                    doubled[topo.curve_strip[c][0]].ends
                        [usize::from(starts == topo.curve_flip[c][0])] = true;
                }
            }
        }
        if self.corners == Corners::Spread {
            for (_, curves) in &topo.spread_corners {
                for &c in curves {
                    doubled[topo.curve_strip[c][0]].every = true;
                }
            }
        }
        if self.mixed {
            for fan in &topo.mixed {
                for &c in &fan.curves {
                    doubled[topo.curve_strip[c][0]].every = true;
                }
            }
        }
        doubled
    }
}
