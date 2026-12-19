//! Finishing a held fit that missed, and the points re-taken on a round.

use super::*;

pub(super) struct MixedFit {
    pub(super) round: Round,
    pub(super) taken: Option<Taken>,
    pub(super) measured: build::Measured,
}

impl Fit<'_> {
    /// At the settled spans, the mixed hold can shear the patches off
    /// the seed parameters. Correct under the hold, keeping the same
    /// points even where a foot moves across a shared side. Compare the
    /// finished fits, not the first sheared round, on both distances.
    pub(super) fn mixed_fit(
        &self,
        spans: &[usize],
        ordinary: &Round,
        tolerance: f64,
        model_tol: Tolerances,
    ) -> OgeomResult<Option<MixedFit>> {
        let fit = Fit {
            mixed: true,
            ..*self
        };
        let mut round = fit.round(spans, &self.taken.at)?;
        if !round.held {
            return Ok(None);
        }
        let mut taken = None;
        let worst = |r: &Round| r.distances.iter().copied().fold(0.0, f64::max);
        for _ in 0..FINISH_STEPS {
            ogeom_core::progress::checkpoint()?;
            let current = Fit {
                taken: taken.as_ref().unwrap_or(self.taken),
                ..fit
            };
            let again = current.retake(&round)?;
            let next = Fit {
                taken: &again,
                ..fit
            }
            .round(spans, &again.at)?;
            if !next.held || next.square() >= round.square() || worst(&next) > worst(&round) {
                break;
            }
            taken = Some(again);
            round = next;
        }
        if !(worst(&round) <= tolerance.min(worst(ordinary)) && round.square() <= ordinary.square())
        {
            return Ok(None);
        }
        let measured = build::measure(self.topo, self.patches, &round, self.tol)?;
        if measured.worst_tangent > self.tol.angular() {
            return Ok(None);
        }
        // Validate in isolation: a rejected trial must not leave even
        // its vertices or surface records in the caller's model.
        let mut trial = Model::with_tolerances(model_tol);
        let built = build::faces(&mut trial, self.topo, self.patches, &round, self.tol)?;
        if !ogeom_algo::check(&trial, &built.shell, self.tol)?.is_usable() {
            return Ok(None);
        }
        Ok(Some(MixedFit {
            round,
            taken,
            measured,
        }))
    }

    /// Finish a try that missed at `spans`, from its fit `start` at the
    /// seed's parameters: while not every point is within the tolerance,
    /// the points are re-taken at their nearest points on the fit, the
    /// patches fitted again at the same spans, and the fit refined on from
    /// there. The spans, the fit and the points as re-taken where it comes
    /// within the tolerance holding every corner the try names; `None`
    /// where it stops first.
    ///
    /// The noise's variance is read once, off `start`'s median distance as
    /// refinement reads it, and held: re-read after a correction, whose
    /// distances are all along the normal, it would shrink and let the fit
    /// follow the noise. A fit is kept only where it holds every corner the
    /// try names, takes off more of the squared distances than twice that
    /// variance (what Mallows' criterion charges a free pole), and neither
    /// the worst miss that is not a stray nor the worst distance grows. The
    /// corrections stop where the squared distances are down to the noise
    /// left over the free controls, `σ̂₀²(m − free)`, and after
    /// [`FINISH_STEPS`].
    ///
    /// Refinement then scores with the same variance and tries the strips
    /// of every patch a point misses, strays too: on a clean scan the rest
    /// of a cell's spread is the fit's own error, not noise, and a point
    /// past it is a miss the finished fit must still come within the
    /// tolerance of, as it is kept only where every point does.
    pub(super) fn finish(
        &self,
        options: &NetworkOptions,
        spans: &[usize],
        start: Round,
    ) -> OgeomResult<Option<(Vec<usize>, Round, Taken)>> {
        let tolerance = options.tolerance;
        let judged = (DEGREE + 1) * (DEGREE + 1);
        let variance = (median(&start.distances) / NORMAL_QUARTILE).powi(2);
        let worst = |fit: &Fit, round: &Round| {
            fit.missed(round, tolerance, judged)
                .0
                .first()
                .map_or(0.0, |w| w.0)
        };
        let widest = |round: &Round| round.distances.iter().copied().fold(0.0, f64::max);
        let mut taken = self.taken.clone();
        let mut spans = spans.to_vec();
        let mut current = start;
        for step in 0..=FINISH_STEPS {
            if current.held && current.distances.iter().all(|d| *d <= tolerance) {
                return Ok(Some((spans, current, taken)));
            }
            let floor = variance * precise(current.distances.len().saturating_sub(current.free));
            if step == FINISH_STEPS || variance <= 0.0 || current.square() <= floor {
                return Ok(None);
            }
            let fit = Fit {
                taken: &taken,
                ..*self
            };
            let again = fit.retake(&current)?;
            let refit = Fit {
                taken: &again,
                ..*self
            };
            let next = refit.round(&spans, &again.at)?;
            let kept = next.held
                && current.square() - next.square() > 2.0 * variance
                && worst(&refit, &next) <= worst(&fit, &current)
                && widest(&next) <= widest(&current);
            if !kept {
                return Ok(None);
            }
            // Refined on from there, the points where they now lie and
            // the variance held.
            let (raised, refined, _) = refit.refine_from(options, spans, next, Some(variance))?;
            (taken, spans, current) = (again, raised, refined);
        }
        Ok(None)
    }

    /// The points re-taken at their nearest points on `round`'s patches:
    /// each by its own patch, or, where that foot lies on a side its patch
    /// shares, by the patch across the side where that is nearer. Such a
    /// point lies past its patch's side, on the other's side of the curve,
    /// and the nearest patch takes it, as the seeds took every point.
    fn retake(&self, round: &Round) -> OgeomResult<Taken> {
        let topo = self.topo;
        let geometry: Vec<SurfaceGeometry> = round
            .surfaces
            .iter()
            .map(|s| SurfaceGeometry::BSpline(s.clone()))
            .collect();
        let mut taken = self.taken.clone();
        taken.at.clone_from(&round.feet);
        for (i, &p) in self.taken.patch.iter().enumerate() {
            let (u, v) = round.feet[i];
            let mut best: Option<(usize, (f64, f64), f64)> = None;
            for (k, x, on) in [
                (0, u, v <= 0.0),
                (1, v, u >= 1.0),
                (2, u, v >= 1.0),
                (3, v, u <= 0.0),
            ] {
                if !on {
                    continue;
                }
                let parts = side_parts(topo, self.patches, (p, k));
                let piece = piece_at(k, x, &parts, &round.patch_bounds[p][k % 2]);
                let Some(side) = self.patches[p].sides[k].get(piece) else {
                    continue;
                };
                for &(q, _) in &topo.users[side.curve] {
                    if q == p {
                        continue;
                    }
                    let foot =
                        ogeom_geom::project_on_surface(&geometry[q], taken.point[i], 0, self.tol)?;
                    if foot.distance < best.map_or(round.distances[i], |b| b.2) {
                        best = Some((q, foot.parameters, foot.distance));
                    }
                }
            }
            if let Some((q, at, _)) = best {
                taken.patch[i] = q;
                taken.at[i] = at;
            }
        }
        for mine in &mut taken.of_patch {
            mine.clear();
        }
        for (i, &p) in taken.patch.iter().enumerate() {
            taken.of_patch[p].push(i);
        }
        Ok(taken)
    }

    /// The worst miss of each patch among its cells holding at least
    /// `judged` points, that is not a stray, with the patch; worst first.
    /// Then whether any point misses without being a stray, and whether
    /// any is a stray.
    ///
    /// A stray stands farther from the fit than noise as wide as the rest
    /// of its cell (their root mean square distance) reaches over the
    /// whole cloud, `√(2 ln m)` deviations.
    pub(super) fn missed(
        &self,
        round: &Round,
        tolerance: f64,
        judged: usize,
    ) -> (Vec<(f64, usize)>, bool, bool) {
        let reach = (2.0 * precise(round.distances.len().max(1)).ln()).sqrt();
        let (mut any, mut strays) = (false, false);
        let mut missed = Vec::new();
        for (p, mine) in self.taken.of_patch.iter().enumerate() {
            let [ku, kv] = &round.patch_knots[p];
            let (cu, cv) = (
                ku.control_point_count() - DEGREE,
                kv.control_point_count() - DEGREE,
            );
            let cell_of = |i: usize| {
                let (u, v) = round.feet[i];
                (ku.span_unchecked(u) - DEGREE) * cv + kv.span_unchecked(v) - DEGREE
            };
            let mut count = vec![0usize; cu * cv];
            let mut square = vec![0.0; cu * cv];
            for &i in mine {
                let k = cell_of(i);
                count[k] += 1;
                square[k] += round.distances[i] * round.distances[i];
            }
            let mut worst: Option<f64> = None;
            for &i in mine {
                let d = round.distances[i];
                if d <= tolerance {
                    continue;
                }
                let k = cell_of(i);
                let rest = count[k] - 1;
                let stray =
                    rest > 0 && d > reach * ((square[k] - d * d).max(0.0) / precise(rest)).sqrt();
                if stray {
                    strays = true;
                    continue;
                }
                any = true;
                if count[k] >= judged && worst.is_none_or(|w| d > w) {
                    worst = Some(d);
                }
            }
            if let Some(d) = worst {
                missed.push((d, p));
            }
        }
        missed.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        (missed, any, strays)
    }
}
