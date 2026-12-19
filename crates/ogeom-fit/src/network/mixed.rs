//! Tangency along a spoke between a three- and a four-sided patch.

use super::*;

impl Fit<'_> {
    /// With `s` running from the point to the border, the three-sided
    /// patch's inward cross derivative D₃ vanishes at s = 0, the other's
    /// D₄ does not. Hold
    ///
    /// `(1 + a s) D₃ + b s D₄ + (c + d s) s T = 0`,
    ///
    /// where T is the spoke's derivative in its own direction. As in the
    /// pole triples, the spacing across the spoke is absorbed in the
    /// coefficients. Positive weights on both cross derivatives away from
    /// the point give the same oriented tangent plane. At the point the
    /// derivative of the relation puts the first ring's pole beside the
    /// spoke in the plane of the spokes.
    pub(super) fn mixed_rows(
        &self,
        layout: &Layout,
        loose: &[Point],
        knots: &[KnotVector],
        rows: &mut Vec<Row>,
    ) -> OgeomResult<()> {
        let topo = self.topo;
        for fan in &topo.mixed {
            for &curve in &fan.curves {
                let knots = &knots[curve];
                let starts = topo.curve_ends[curve].0 == fan.vertex;
                let share = |x: f64| if starts { x } else { 1.0 - x };
                let users = &topo.users[curve];
                let i = usize::from(!self.patches[users[0].0].sides.iter().any(Vec::is_empty));
                let terms = |x: f64| {
                    let span = knots.span_unchecked(x);
                    let basis = knots.basis_derivatives(span, x, 2);
                    core::array::from_fn::<_, { DEGREE + 1 }, _>(|j| {
                        let q = span - DEGREE + j;
                        (
                            layout.curve_slot(topo, curve, q),
                            self.beside(layout, users[i], curve, q),
                            self.beside(layout, users[1 - i], curve, q),
                            basis[0][j],
                            basis[1][j],
                            basis[2][j],
                        )
                    })
                };

                // Least squares on the unconstrained fit, sampled at
                // five points per quartic span, shared ends counted once.
                let mut distinct = knots.distinct();
                let mut gram = nalgebra::Matrix4::<f64>::zeros();
                let mut rhs = nalgebra::Vector4::<f64>::zeros();
                let samples = distinct.windows(2).flat_map(|w| {
                    [0.0, 0.25, 0.5, 0.75].map(|f| (w[1].0 - w[0].0).mul_add(f, w[0].0))
                });
                for x in samples.chain([1.0]) {
                    let s = share(x);
                    if s == 0.0 {
                        continue;
                    }
                    let (mut d3, mut d4, mut t) = (Vector::ZERO, Vector::ZERO, Vector::ZERO);
                    for (own, three, four, value, slope, _) in terms(x) {
                        d3 += (loose[three] - loose[own]) * value;
                        d4 += (loose[four] - loose[own]) * value;
                        t += (loose[own] - loose[fan.vertex]) * slope;
                    }
                    let columns = [d3 * s, d4 * s, t * s, t * (s * s)];
                    for (i, &p) in columns.iter().enumerate() {
                        rhs[i] -= p.dot(d3);
                        for (j, &q) in columns.iter().enumerate() {
                            gram[(i, j)] += p.dot(q);
                        }
                    }
                }
                let Some(weights) = gram.lu().solve(&rhs) else {
                    ogeom_bail!(Numeric, "indeterminate gluing on curve {curve}");
                };
                let [a, b, c, d]: [f64; 4] = weights.into();
                if !(a > -1.0 && b > 0.0 && weights.iter().all(|w| w.is_finite())) {
                    ogeom_bail!(Numeric, "no positive gluing on curve {curve}");
                }

                // Double knots leave D₃ and D₄ C¹. Holding the spoke C²
                // makes T C¹ too. The quartic is identically zero if its
                // value and slope vanish at both ends of each span and
                // its value vanishes at the midpoint. The value at the
                // mixed point is zero by construction.
                // Spread already smooths every curve in a doubled strip.
                if self.corners != Corners::Spread {
                    rows.extend(smooth_rows(layout, topo, curve, knots));
                }
                let mut constrain = |x: f64, width: Option<f64>| {
                    let s = share(x);
                    let (u, v, w) = (a.mul_add(s, 1.0), b * s, d.mul_add(s, c) * s);
                    let mut row = BTreeMap::new();
                    for (own, three, four, value, slope, bend) in terms(x) {
                        let (p, q, r) = if let Some(h) = width {
                            // Differentiate in x, scaled by the span width.
                            let ds = if starts { h } else { -h };
                            (
                                h * u * slope + ds * a * value,
                                h * v * slope + ds * b * value,
                                h * w * bend + ds * (c + 2.0 * d * s) * slope,
                            )
                        } else {
                            (u * value, v * value, w * slope)
                        };
                        *row.entry(three).or_insert(0.0) += p;
                        *row.entry(four).or_insert(0.0) += q;
                        *row.entry(own).or_insert(0.0) += r - (p + q);
                    }
                    rows.push(row.into_iter().filter(|e| e.1 != 0.0).collect());
                };
                // Eliminate from the point outwards in either curve sense.
                // This settles the first ring before the span rows can
                // couple its poles to the entire strip through the twists.
                if !starts {
                    distinct.reverse();
                }
                for (k, &(x, _)) in distinct.iter().enumerate() {
                    if share(x) != 0.0 {
                        constrain(x, None);
                    }
                    if let Some(&(next, _)) = distinct.get(k + 1) {
                        constrain(x, Some(next - x));
                        constrain((x + next) * 0.5, None);
                    } else {
                        constrain(x, Some(x - distinct[k - 1].0));
                    }
                }
            }
        }
        Ok(())
    }
}
