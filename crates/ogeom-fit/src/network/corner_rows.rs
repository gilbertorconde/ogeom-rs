//! The rows holding tangent the curves into a corner of other than four
//! patches.

use super::*;

impl Fit<'_> {
    pub(super) fn beside(
        &self,
        layout: &Layout,
        user: (usize, usize),
        c: usize,
        q: usize,
    ) -> usize {
        let w = layout.walk_index(self.patches, user, c, q);
        let (_, inner) = side_pole(user.1, w, layout.dims(user.0));
        layout.slot(self.topo, self.patches, user.0, inner)
    }

    /// The rows holding tangent every curve into a corner of an odd number
    /// of patches whose curves all run on to the border.
    ///
    /// Across such a curve the cross derivatives of its two patches are
    /// `D₁(t)` and `D₂(t)` (the differences of the poles one row in from
    /// the curve's, on the curve's knots), and the patches share a tangent
    /// plane wherever `D₁ + λ D₂ + γ T = 0`, `T` the curve's own derivative
    /// and `λ > 0`. At the corner the condition is the corner's
    /// [relation](Self::relate). With `λ` constant and `γ` linear along the
    /// curve the left side is a cubic spline with double knots, `C¹` where
    /// the curve's knots are, so it is nought throughout where it is nought
    /// at the corner and at two points inside each span and the far end,
    /// which is as many points as it has coefficients: an exact, linear
    /// condition on the poles, though no pole-by-pole one.
    pub(super) fn corner_rows(
        &self,
        layout: &Layout,
        loose: &[Point],
        curve_knots: &[KnotVector],
    ) -> Vec<Vec<(usize, f64)>> {
        let mut rows = Vec::new();
        for (v, curves) in &self.topo.odd_corners {
            let Some(relation) = self.relate(layout, loose, *v, curves) else {
                continue;
            };
            rows.extend(relation.rows());
            for (i, &c) in curves.iter().enumerate() {
                rows.extend(self.along_rows(
                    layout,
                    loose,
                    c,
                    *v,
                    relation.weights[i],
                    &curve_knots[c],
                ));
            }
        }
        rows
    }

    /// The rows holding tangent every curve into a corner whose gluing is
    /// spread along its curves; `None` where a corner has no relation or the
    /// corners a curve joins cannot be scaled to one ratio for it.
    ///
    /// Each curve is held with `λ` constant and `γ` linear along it, as
    /// [`corner_rows`](Self::corner_rows) holds a curve, but every knot
    /// inside its strip is doubled, so its patches' cross derivatives are
    /// only `C¹` across those knots, and the curve is held `C²` across
    /// each, so `γ T` is `C¹` there too: the left side is a `C¹` cubic
    /// spline on the doubled knots, which [`spread_along_rows`](Self::spread_along_rows)
    /// holds nought. With single knots `γ T` would jump in its second
    /// derivative by `γ` times the jump of `T''` at each knot, binding the
    /// curve to a single cubic; with them doubled it is a `C²` cubic spline,
    /// refined as any. A curve joining two such corners is asked a ratio by
    /// each: they are scaled to the geometric mean of the two, moved as
    /// little as [closes](close_cycles) every cycle of a corner's scales,
    /// and `γ` runs from the one corner's `g` to the other's. The other
    /// curves along the doubled strips carry no gluing, and are held `C²`
    /// across the doubled knots as they are where the knots are single.
    pub(super) fn spread_rows(
        &self,
        layout: &Layout,
        loose: &[Point],
        curve_knots: &[KnotVector],
    ) -> Option<Vec<Row>> {
        let topo = self.topo;
        let mut corners = Vec::with_capacity(topo.spread_corners.len());
        for (v, curves) in &topo.spread_corners {
            let relation = self.relate(layout, loose, *v, curves)?;
            corners.push(Related {
                vertex: *v,
                curves: curves.clone(),
                relation: Some(relation),
            });
        }
        // Each curve's place round the corners it runs into.
        let mut ends: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
        for (k, corner) in corners.iter().enumerate() {
            for (i, &c) in corner.curves.iter().enumerate() {
                ends.entry(c).or_default().push((k, i));
            }
        }
        let mut logs = Vec::new();
        let mut asked: BTreeMap<usize, Vec<Asked>> = BTreeMap::new();
        for at in ends.values().filter(|at| at.len() == 2) {
            let class = logs.len();
            let mut sum = 0.0;
            for &(k, i) in at {
                sum += corners[k].relation.as_ref()?.weights[i].0.ln();
                asked.entry(k).or_default().push(Asked {
                    curve: i,
                    class,
                    odd: false,
                    inverse: false,
                });
            }
            logs.push(Some(sum / 2.0));
        }
        if close_cycles(&corners, &asked, &mut logs).contains(&true) {
            return None;
        }
        for (&k, asked) in &asked {
            let pairs = asked
                .iter()
                .map(|a| Some((a.curve, logs[a.class]?.exp())))
                .collect::<Option<Vec<_>>>()?;
            if !corners[k].relation.as_mut()?.rescale(&pairs) {
                return None;
            }
        }
        let mut rows = Vec::new();
        for corner in &corners {
            rows.extend(corner.relation.as_ref()?.rows());
        }
        for (&c, at) in &ends {
            let (k, i) = at[0];
            let relation = corners[k].relation.as_ref()?;
            let other = match at.get(1) {
                Some(&(m, j)) => Some(corners[m].relation.as_ref()?.weights[j].1),
                None => None,
            };
            rows.extend(self.spread_along_rows(
                layout,
                loose,
                c,
                corners[k].vertex,
                relation.weights[i],
                &curve_knots[c],
                other,
            ));
            rows.extend(smooth_rows(layout, topo, c, &curve_knots[c]));
        }
        let doubled = self.doubled();
        for (c, strips) in topo.curve_strip.iter().enumerate() {
            if !ends.contains_key(&c) && strips.iter().any(|&s| doubled[s].every) {
                rows.extend(smooth_rows(layout, topo, c, &curve_knots[c]));
            }
        }
        Some(rows)
    }

    /// How the curves into corner `v` of other than four patches relate
    /// there, read off the fit `loose`; `None` where they do not close
    /// round it or a curve's ratio is not positive.
    ///
    /// At the corner `D₁` and `D₂` run along the neighbouring curves, so
    /// there `D₁ + λ D₂ + γ T = 0` is a relation among the first poles of
    /// the curves along each of them: they lie in one plane through the
    /// corner. The relations come from `loose`: its first poles projected
    /// on the plane their consecutive cross products face, each curve's `λ`
    /// and `γ` the unique relation among its own first pole and the two
    /// beside it there. Those of `n` curves round a corner have `n − 2`
    /// independent ones, so `n − 2` consecutive ones are held and the other
    /// two follow.
    ///
    /// The cross derivatives at the corner differentiated along each curve
    /// bring in each patch's twist pole, once from either side, in a cycle.
    /// Each curve's ratio is that of the cross products of its first pole
    /// with those of the curves either side, so the ratios round the corner
    /// multiply to one: the cycle is never singular at an odd number of
    /// curves and always singular at an even one (the vertex enclosure
    /// condition), where it leaves one condition on the curves' own poles.
    /// Corners held whole are odd only; a corner held by its spans or with
    /// its gluing spread may be even, the condition then falling on the
    /// poles of the curves' spans next to it, or on their second poles.
    pub(super) fn relate(
        &self,
        layout: &Layout,
        loose: &[Point],
        v: usize,
        curves: &[usize],
    ) -> Option<Relation> {
        let topo = self.topo;
        // Each curve's pole next to the corner, and the poles beside it
        // there in its first and second patch: those of the curves either
        // side.
        let near: Vec<(usize, usize, usize)> = curves
            .iter()
            .map(|&c| {
                let n = layout.along(c);
                let (at, next) = if topo.curve_ends[c].0 == v {
                    (0, 1)
                } else {
                    (n - 1, n - 2)
                };
                let [first, second] = [topo.users[c][0], topo.users[c][1]];
                (
                    self.beside(layout, first, c, at),
                    layout.curve_slot(topo, c, next),
                    self.beside(layout, second, c, at),
                )
            })
            .collect();
        // The curves in turn round the corner.
        let mut order = vec![0];
        while order.len() < curves.len() {
            let last = near[order[order.len() - 1]];
            let next = (0..curves.len())
                .find(|&i| !order.contains(&i) && (near[i].1 == last.0 || near[i].1 == last.2))?;
            order.push(next);
        }
        let (first, last) = (near[order[0]], near[order[order.len() - 1]]);
        if !(first.0 == last.1 || first.2 == last.1) {
            return None;
        }
        let e = |slot: usize| loose[slot] - loose[v];
        let mut normal = Vector::ZERO;
        for (k, &i) in order.iter().enumerate() {
            let j = order[(k + 1) % order.len()];
            normal += e(near[i].1).cross(e(near[j].1));
        }
        let first = e(near[order[0]].1);
        let x = first - normal * (first.dot(normal) / normal.dot(normal));
        let y = normal.cross(x);
        let flat = |slot: usize| {
            let d = e(slot);
            (d.dot(x), d.dot(y))
        };
        let flat: Vec<(f64, f64)> = near.iter().map(|&(_, own, _)| flat(own)).collect();
        let curve_at = |slot: usize| near.iter().position(|n| n.1 == slot);
        let sides = near
            .iter()
            .map(|&(left, _, right)| Some((curve_at(left)?, curve_at(right)?)))
            .collect::<Option<Vec<_>>>()?;
        let weights = plane_weights(&flat, &sides)?;
        Some(Relation {
            vertex: v,
            near,
            order,
            weights,
            flat,
            sides,
        })
    }

    /// The rows holding `D₁ + λ D₂ + γ T` nought along the span of curve
    /// `c` next to its end at corner `v`, which the curve's other poles'
    /// triples leave free, and that span a quadratic; `weights` are `λ`
    /// and the relation's `g` at `v`.
    ///
    /// The knot past that span is doubled, so over it the two basis
    /// functions nearest the corner are the cubic Bernstein polynomials
    /// `(1 − x)³` and `3 x (1 − x)²`, `x` running across the span from the
    /// corner, and the patches are only `C¹` across its far end. With `γ`
    /// quadratic over the span, `γ(0) (1 − x)²`, and nought past it, and `T`
    /// linear over it, `γ T` is `γ(0) T(0)` times the first and `γ(0) T(1)
    /// / 3` times the second; the curve's triples past those two poles hold
    /// the rest nought. So the triple of the pole next to the corner is
    /// `−γ(0) T(0)`, which is the corner's relation, and that of the pole
    /// after it `−γ(0) T(1) / 3`, `T(1)` the curve's derivative at the far
    /// end of the span: the left side is then nought throughout, `C¹` across
    /// the span's far end on either side, as `γ` has a double root there.
    /// Past the span `γ` is nought, so the curve is held as a curve between
    /// corners of four patches is, and its far end may be one.
    pub(super) fn span_rows(
        &self,
        layout: &Layout,
        c: usize,
        v: usize,
        (lambda, g): (f64, f64),
        knots: &KnotVector,
    ) -> Vec<Vec<(usize, f64)>> {
        let topo = self.topo;
        let t = knots.knots();
        let n = layout.along(c);
        let starts = topo.curve_ends[c].0 == v;
        // The span next to the corner, its far end, its width, and the pole
        // after the corner's next one.
        let (span, far, width, next) = if starts {
            (DEGREE, t[DEGREE + 1], t[DEGREE + 1] - t[DEGREE], 1)
        } else {
            (n - 1, t[n - 1], t[n] - t[n - 1], n - 2)
        };
        // `γ(0) T` in the poles' differences: `T` at the corner is `3 / h`
        // times the first pole's difference from it, and the other way
        // about at the curve's end.
        let near = if starts {
            g * width / precise(DEGREE)
        } else {
            -g * width / precise(DEGREE)
        };
        let own = |i: usize| layout.curve_slot(topo, c, span - DEGREE + i);
        let [first, second] = [topo.users[c][0], topo.users[c][1]];
        let mut row: BTreeMap<usize, f64> = BTreeMap::new();
        *row.entry(self.beside(layout, first, c, next))
            .or_insert(0.0) += 1.0;
        *row.entry(self.beside(layout, second, c, next))
            .or_insert(0.0) += lambda;
        *row.entry(layout.curve_slot(topo, c, next)).or_insert(0.0) -= 1.0 + lambda;
        let slope = knots.basis_derivatives(span, far, 1);
        for (i, rate) in slope[1].iter().enumerate() {
            *row.entry(own(i)).or_insert(0.0) += near / precise(DEGREE) * rate;
        }
        // The span's third derivative, nought, scaled to its width.
        let middle = f64::midpoint(t[span], t[span + 1]);
        let jerk = knots.basis_derivatives(span, middle, DEGREE);
        let cube = width * width * width;
        vec![
            row.into_iter().filter(|e| e.1 != 0.0).collect(),
            jerk[DEGREE]
                .iter()
                .enumerate()
                .map(|(i, d)| (own(i), d * cube))
                .collect(),
        ]
    }

    /// The rows holding `D₁ + λ D₂ + γ T` nought along curve `c` past its
    /// end at `v`: at two points inside each span and at its other end.
    /// `weights` are `λ` and the relation's `g` at `v`, `γ T` there being
    /// `g` times the first pole's difference from `v`. `γ` runs linearly
    /// from there to the other end, which keeps `γ T` a cubic spline on the
    /// curve's knots; its value at the other end is the one that leaves the
    /// fit `loose` least out of tangency at the same points.
    fn along_rows(
        &self,
        layout: &Layout,
        loose: &[Point],
        c: usize,
        v: usize,
        (lambda, g): (f64, f64),
        knots: &KnotVector,
    ) -> Vec<Vec<(usize, f64)>> {
        let starts = self.topo.curve_ends[c].0 == v;
        let near = end_gamma(layout, c, g, knots, starts);
        let terms = self.along_terms(
            layout,
            c,
            lambda,
            knots,
            starts,
            &along_points(knots, starts),
        );
        let far = least_far(loose, &terms, near);
        terms
            .iter()
            .map(|(cross, slope, share)| {
                gamma_row(cross, slope, (1.0 - share).mul_add(near, share * far))
            })
            .collect()
    }

    /// At each of `at` along curve `c`, the slots and their weights in
    /// `D₁ + λ D₂` and in `T`, and the share of the way from the corner
    /// the rows hold it from, at its start where `starts`.
    fn along_terms(
        &self,
        layout: &Layout,
        c: usize,
        lambda: f64,
        knots: &KnotVector,
        starts: bool,
        at: &[f64],
    ) -> Vec<(Weighted, Weighted, f64)> {
        let topo = self.topo;
        let [first, second] = [topo.users[c][0], topo.users[c][1]];
        at.iter()
            .map(|&x| {
                let span = knots.span_unchecked(x);
                let basis = knots.basis_derivatives(span, x, 1);
                let mut cross = Vec::with_capacity(3 * (DEGREE + 1));
                let mut slope = Vec::with_capacity(DEGREE + 1);
                for i in 0..=DEGREE {
                    let q = span - DEGREE + i;
                    let (value, rate) = (basis[0][i], basis[1][i]);
                    let own = layout.curve_slot(topo, c, q);
                    cross.push((self.beside(layout, first, c, q), value));
                    cross.push((self.beside(layout, second, c, q), lambda * value));
                    cross.push((own, -(1.0 + lambda) * value));
                    slope.push((own, rate));
                }
                (cross, slope, if starts { x } else { 1.0 - x })
            })
            .collect()
    }

    /// The rows holding `D₁ + λ D₂ + γ T` nought along curve `c` from its
    /// end at corner `v`, every knot inside it doubled and the curve held
    /// `C²` across each by [`smooth_rows`]: the left side is then a `C¹`
    /// cubic spline on the doubled knots, nought where it and its
    /// derivative are nought at every knot. `weights` are `λ` and the
    /// relation's `g` at `v`, and `γ` runs linearly from there to the
    /// other end, its value there as [`along_rows`](Self::along_rows) reads
    /// it, or, where the other end is a corner whose relation gives the
    /// curve `g` there as `other`, that corner's. The value at a corner is
    /// its relation's to hold, so only the derivative is held there.
    ///
    /// Held at the knots, each row bears on the poles of the spans either
    /// side alone, however many spans the curve has; collocated inside the
    /// spans as [`along_rows`](Self::along_rows) holds them, the rows would
    /// tie each span to the last, and the far end's row would follow from
    /// the others ever more nearly as the spans multiply.
    #[allow(
        clippy::too_many_arguments,
        reason = "the curve, its corner's weights, and the other end's"
    )]
    fn spread_along_rows(
        &self,
        layout: &Layout,
        loose: &[Point],
        c: usize,
        v: usize,
        (lambda, g): (f64, f64),
        knots: &KnotVector,
        other: Option<f64>,
    ) -> Vec<Row> {
        let topo = self.topo;
        let starts = topo.curve_ends[c].0 == v;
        let near = end_gamma(layout, c, g, knots, starts);
        let far = match other {
            // The other corner's `g` at the curve's other end, read as
            // `near` reads its own.
            Some(other) => end_gamma(layout, c, other, knots, !starts),
            None => {
                let points = along_points(knots, starts);
                least_far(
                    loose,
                    &self.along_terms(layout, c, lambda, knots, starts, &points),
                    near,
                )
            }
        };
        // `γ` and its derivative along the curve's parameter.
        let gamma = |share: f64| (1.0 - share).mul_add(near, share * far);
        let rate = if starts { far - near } else { near - far };
        let [first, second] = [topo.users[c][0], topo.users[c][1]];
        let mut rows = Vec::new();
        let distinct = knots.distinct();
        let last = distinct.len() - 1;
        for (k, &(x, _)) in distinct.iter().enumerate() {
            let share = if starts { x } else { 1.0 - x };
            let (at_v, at_other) = if starts {
                (k == 0, k == last)
            } else {
                (k == last, k == 0)
            };
            if !(at_v || (at_other && other.is_some())) {
                let terms = self.along_terms(layout, c, lambda, knots, starts, &[x]);
                rows.extend(
                    terms
                        .iter()
                        .map(|(cross, slope, share)| gamma_row(cross, slope, gamma(*share))),
                );
            }
            // The derivative, scaled to the width of the span it is read
            // in, the one after the knot but at the curve's end.
            let span = knots.span_unchecked(x);
            let width = if k < last {
                distinct[k + 1].0 - x
            } else {
                x - distinct[k - 1].0
            };
            let basis = knots.basis_derivatives(span, x, 2);
            let mut row: BTreeMap<usize, f64> = BTreeMap::new();
            for i in 0..=DEGREE {
                let q = span - DEGREE + i;
                let (slope, bend) = (basis[1][i], basis[2][i]);
                let own = layout.curve_slot(topo, c, q);
                *row.entry(self.beside(layout, first, c, q)).or_insert(0.0) += width * slope;
                *row.entry(self.beside(layout, second, c, q)).or_insert(0.0) +=
                    width * lambda * slope;
                *row.entry(own).or_insert(0.0) +=
                    width * (rate.mul_add(slope, gamma(share) * bend) - (1.0 + lambda) * slope);
            }
            rows.push(row.into_iter().filter(|e| e.1 != 0.0).collect());
        }
        rows
    }
}
