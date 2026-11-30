//! The rows holding the patches tangent across the curves, and the ratios
//! the corners settle.

use super::*;

impl Fit<'_> {
    /// The tangency rows: for each pole of each curve held tangent, the
    /// pole and the poles one row into either patch on one line,
    /// `(1 + λ) B − L − λ R = 0`, `L` in the curve's first patch, `λ` its
    /// chain's ratio of pole spacings in the fit `loose`; which chains are
    /// left untied; and the junction rows held at a ratio of their own.
    ///
    /// A triple that is one of the `junctions` rows (a curve ending at a
    /// T-junction, the line on through it the patch's own) is held by that
    /// row, and pins its chain's ratio to the row's. A curve into one of the
    /// `corners` pins its chain's ratio to its own `λ` there, and its two
    /// poles nearest the corner are held by the corner's rows instead; a
    /// corner without a relation unties its curves' chains. A chain pinned
    /// to two ratios is left untied, its curves near tangent, but where a
    /// corner pins it:
    ///
    /// - the lines through the junctions it meets are held at the corner's
    ///   ratio rather than their knot spacings', pole by pole as across a
    ///   curve, so their patches are tangent across them though not `C¹`;
    /// - where it meets several corners, it takes the geometric mean of
    ///   their ratios, moved as little as [closes](close_cycles) every
    ///   cycle of a corner's scales asked a ratio at each of its curves, and
    ///   each corner is [rescaled](Relation::rescale) to it.
    ///
    /// Chains and lines that pin one another are settled together, and
    /// where one of them cannot be, all of them are left as before.
    #[allow(
        clippy::too_many_lines,
        reason = "the pins, then the chains they settle"
    )]
    pub(super) fn tangency(
        &self,
        layout: &Layout,
        loose: &[Point],
        junctions: &Keyed,
        lines: &Lines,
        corners: &mut [Related],
        known: &[(usize, [f64; 3])],
    ) -> OgeomResult<Tangency> {
        let topo = self.topo;
        let holding = self.holding();
        let prescribed = |slot: usize| known.binary_search_by_key(&slot, |&(s, _)| s).is_ok();
        // The poles of each curve the corners hold.
        let mut skipped: Vec<[bool; 2]> = vec![[false; 2]; topo.users.len()];
        for corner in corners.iter() {
            for &c in &corner.curves {
                skipped[c][usize::from(topo.curve_ends[c].0 != corner.vertex)] = true;
            }
        }
        // Each held triple: (curve, B, L, R) slots.
        let mut triples: Vec<(usize, usize, usize, usize)> = Vec::new();
        for (c, [at_start, at_end]) in skipped.into_iter().enumerate() {
            if !holding.held[c] {
                continue;
            }
            let n = layout.along(c);
            let beside = |user: (usize, usize), q: usize| self.beside(layout, user, c, q);
            for q in 0..n {
                if (at_start && q < 2) || (at_end && q + 2 >= n) {
                    continue;
                }
                let (b, l, r) = (
                    layout.curve_slot(topo, c, q),
                    beside(topo.users[c][0], q),
                    beside(topo.users[c][1], q),
                );
                // At a fan's point both rows beside the curve shrink to
                // it, and the triple holds nothing. Where held curves
                // prescribe all three, they already stand on one line (a
                // held curve leaves its ends along the caller's
                // derivative), and the triple would only ask them a ratio.
                if (b == l && b == r) || (prescribed(b) && prescribed(l) && prescribed(r)) {
                    continue;
                }
                triples.push((c, b, l, r));
            }
        }
        let settled = self.settle(&triples, junctions, lines, corners);

        // Each chain's pin, as the ratio's numerator and denominator, and
        // whether two pins disagree.
        let mut pins: Vec<Option<(f64, f64)>> = vec![None; holding.chains];
        let mut untied = vec![false; holding.chains];
        let mut pin = |chain: usize, pinned: (f64, f64)| match pins[chain] {
            None => pins[chain] = Some(pinned),
            Some(held) => {
                if held.0 * pinned.1 != pinned.0 * held.1 {
                    untied[chain] = true;
                }
            }
        };
        let mut unpinned = Vec::new();
        for corner in corners.iter() {
            for (i, &c) in corner.curves.iter().enumerate() {
                let Some((chain, inverse)) = holding.chain[c] else {
                    continue;
                };
                match &corner.relation {
                    Some(relation) => {
                        let lambda = relation.weights[i].0;
                        pin(
                            chain,
                            if inverse {
                                (1.0, lambda)
                            } else {
                                (lambda, 1.0)
                            },
                        );
                    }
                    None => unpinned.push(chain),
                }
            }
        }
        let mut sums = vec![(0.0, 0.0); holding.chains];
        for &(c, b, l, r) in &triples {
            let Some((chain, inverse)) = holding.chain[c] else {
                continue;
            };
            if let Some(row) = junctions.get(&(b, l.min(r), l.max(r))) {
                // The row reads `a B − x L − y R`, so `λ = y / x`.
                let of = |slot: usize| row.iter().find(|t| t.0 == slot).map_or(0.0, |t| -t.1);
                let (x, y) = (of(l), of(r));
                pin(chain, if inverse { (x, y) } else { (y, x) });
                continue;
            }
            let (near, far) = (loose[b].distance(loose[l]), loose[r].distance(loose[b]));
            let (num, den) = if inverse { (far, near) } else { (near, far) };
            sums[chain].0 += num;
            sums[chain].1 += den;
        }
        for chain in unpinned {
            untied[chain] = true;
        }
        let mut ratio = Vec::with_capacity(holding.chains);
        for (chain, &(num, den)) in sums.iter().enumerate() {
            if let Some((num, den)) = pins[chain] {
                // Opposite parities somewhere are served by a ratio of one
                // alone.
                if holding.conflicted[chain] && num != den {
                    untied[chain] = true;
                }
                ratio.push(num / den);
                continue;
            }
            if holding.conflicted[chain] {
                ratio.push(1.0);
                continue;
            }
            let rho = num / den;
            if !(rho > 0.0 && rho.is_finite()) {
                ogeom_bail!(
                    Numeric,
                    "the poles either side of a tangent curve collapse onto it; raise the \
                     smoothing"
                );
            }
            ratio.push(rho);
        }

        // The settled classes override their chains, and a corner with a
        // curve untied is held by none of its rows: its curves are untied
        // together. A settled class that loses a chain so is unsettled, and
        // the corners are gone over again.
        let (pinned_ratio, pinned_untied) = (ratio.clone(), untied.clone());
        let mut kept = vec![true; settled.len()];
        loop {
            ratio.clone_from(&pinned_ratio);
            untied.clone_from(&pinned_untied);
            for (class, keep) in settled.iter().zip(&kept) {
                if !keep {
                    continue;
                }
                for &(chain, odd) in &class.chains {
                    ratio[chain] = if odd { 1.0 / class.ratio } else { class.ratio };
                    untied[chain] = false;
                }
            }
            loop {
                let mut changed = false;
                for corner in corners.iter() {
                    let chains: Vec<usize> = corner
                        .curves
                        .iter()
                        .filter_map(|&c| holding.chain[c].map(|(chain, _)| chain))
                        .collect();
                    if chains.iter().any(|&chain| untied[chain]) {
                        for chain in chains {
                            changed |= !untied[chain];
                            untied[chain] = true;
                        }
                    }
                }
                if !changed {
                    break;
                }
            }
            let mut lost = false;
            for (class, keep) in settled.iter().zip(kept.iter_mut()) {
                if *keep && class.chains.iter().any(|&(chain, _)| untied[chain]) {
                    *keep = false;
                    lost = true;
                }
            }
            if !lost {
                break;
            }
        }
        let mut relaxed = Keyed::new();
        for (class, _) in settled.iter().zip(&kept).filter(|(_, keep)| **keep) {
            for &(line, odd) in &class.lines {
                let mu = if odd { 1.0 / class.ratio } else { class.ratio };
                for (key, &(of, flip)) in &lines.of {
                    if of != line {
                        continue;
                    }
                    let row = &junctions[key];
                    let (mid, before, after) = if flip {
                        (row[0].0, row[2].0, row[1].0)
                    } else {
                        (row[0].0, row[1].0, row[2].0)
                    };
                    relaxed.insert(*key, vec![(mid, 1.0 + mu), (before, -1.0), (after, -mu)]);
                }
            }
        }
        let mut held = BTreeMap::new();
        let rows = triples
            .iter()
            .filter_map(|&(c, b, l, r)| {
                let (chain, inverse) = holding.chain[c]?;
                if untied[chain] || junctions.contains_key(&(b, l.min(r), l.max(r))) {
                    return None;
                }
                let lambda = if inverse {
                    1.0 / ratio[chain]
                } else {
                    ratio[chain]
                };
                held.insert(b, (l, r, lambda));
                Some(vec![(b, 1.0 + lambda), (l, -1.0), (r, -lambda)])
            })
            .collect();
        Ok(Tangency {
            rows,
            untied,
            relaxed,
            held,
        })
    }

    /// The chains and junction lines a corner pins along with something
    /// else, settled on one ratio each, as [`tangency`](Self::tangency)
    /// describes; the corners they meet more than once are rescaled to it.
    fn settle(
        &self,
        triples: &[(usize, usize, usize, usize)],
        junctions: &Keyed,
        lines: &Lines,
        corners: &mut [Related],
    ) -> Vec<Settled> {
        let holding = self.holding();
        let chains = holding.chains;
        // Chains, then lines, each node's ratio that of its class's root or
        // its inverse.
        let mut classes = topology::Classes::new(chains + lines.count);
        let mut torn = Vec::new();
        for &(c, b, l, r) in triples {
            let Some((chain, inverse)) = holding.chain[c] else {
                continue;
            };
            let key = (b, l.min(r), l.max(r));
            let (Some(row), Some(&(line, flip))) = (junctions.get(&key), lines.of.get(&key)) else {
                continue;
            };
            // The line's own direction runs from the pole before its middle
            // to the one after, as the row was first kept, or against it.
            let before = if flip { row[2].0 } else { row[1].0 };
            if !classes.join(chain, chains + line, inverse ^ (l != before)) {
                torn.push(chain);
            }
        }
        for (line, &bad) in lines.torn.iter().enumerate() {
            if bad {
                torn.push(chains + line);
            }
        }
        // Each class's corners' pins: the corner, the curve, and the ratio
        // they pin the class's root to.
        let mut pinned: BTreeMap<usize, Vec<(usize, usize, f64)>> = BTreeMap::new();
        let mut spoiled: Vec<usize> = Vec::new();
        for (k, corner) in corners.iter().enumerate() {
            for (i, &c) in corner.curves.iter().enumerate() {
                let Some((chain, inverse)) = holding.chain[c] else {
                    continue;
                };
                let (root, odd) = classes.find(chain);
                match &corner.relation {
                    Some(relation) => {
                        let lambda = relation.weights[i].0;
                        let value = if inverse ^ odd { 1.0 / lambda } else { lambda };
                        pinned.entry(root).or_default().push((k, i, value));
                    }
                    None => spoiled.push(root),
                }
            }
        }
        for node in torn {
            spoiled.push(classes.find(node).0);
        }
        for (chain, &conflicted) in holding.conflicted.iter().enumerate().take(chains) {
            if conflicted {
                spoiled.push(classes.find(chain).0);
            }
        }
        let mut members: BTreeMap<usize, (Members, Members)> = BTreeMap::new();
        for node in 0..chains + lines.count {
            let (root, odd) = classes.find(node);
            let entry = members.entry(root).or_default();
            if node < chains {
                entry.0.push((node, odd));
            } else {
                entry.1.push((node - chains, odd));
            }
        }
        // The classes pinned more than once or meeting a junction, with
        // whether their corners were rescaled to them.
        let mut found: Vec<Pinned> = Vec::new();
        for (root, pins) in pinned {
            let Some((chain_members, line_members)) = members.remove(&root) else {
                continue;
            };
            if spoiled.contains(&root) || (pins.len() < 2 && line_members.is_empty()) {
                continue;
            }
            found.push(Pinned {
                pins,
                chains: chain_members,
                lines: line_members,
            });
        }
        // A class pinned by several corners takes the geometric mean of
        // their ratios, read before any corner is rescaled, moved as little
        // as [closes](close_cycles) the corners asked a ratio for every
        // curve of a cycle of their scales; each corner is then rescaled
        // once, to every ratio asked of it.
        let mut logs: Vec<Option<f64>> = vec![None; found.len()];
        let mut asked: BTreeMap<usize, Vec<Asked>> = BTreeMap::new();
        for (f, class) in found.iter().enumerate() {
            let (pins, chain_members) = (&class.pins, &class.chains);
            if pins.len() < 2 {
                continue;
            }
            let sum: f64 = pins.iter().map(|p| p.2.ln()).sum();
            logs[f] = Some(sum / precise(pins.len()));
            for &(k, i, _) in pins {
                let Some((chain, inverse)) = holding.chain[corners[k].curves[i]] else {
                    continue;
                };
                let odd = chain_members
                    .iter()
                    .find(|m| m.0 == chain)
                    .is_some_and(|m| m.1);
                asked.entry(k).or_default().push(Asked {
                    curve: i,
                    class: f,
                    odd,
                    inverse,
                });
            }
        }
        let mut failed = close_cycles(corners, &asked, &mut logs);
        let ratios: Vec<Option<f64>> = logs.iter().map(|l| l.map(f64::exp)).collect();
        for (k, asked) in asked {
            let mut pairs = Vec::with_capacity(asked.len());
            for a in &asked {
                let Some(ratio) = ratios[a.class].filter(|_| !failed[a.class]) else {
                    continue;
                };
                // The ratio in the curve's own direction, as the triples
                // read it.
                let rho = if a.odd { 1.0 / ratio } else { ratio };
                pairs.push((a.curve, if a.inverse { 1.0 / rho } else { rho }));
            }
            let rescaled = pairs.len() == asked.len()
                && corners[k]
                    .relation
                    .as_mut()
                    .is_some_and(|relation| relation.rescale(&pairs));
            if !rescaled {
                for a in asked {
                    failed[a.class] = true;
                }
            }
        }
        // A class pinned by one corner takes its ratio, as rescaled.
        let mut settled = Vec::new();
        for (f, class) in found.into_iter().enumerate() {
            let Pinned {
                pins,
                chains,
                lines,
            } = class;
            if failed[f] {
                continue;
            }
            let ratio = match ratios[f] {
                Some(ratio) => ratio,
                None => {
                    let (k, i, _) = pins[0];
                    let Some(relation) = &corners[k].relation else {
                        continue;
                    };
                    let Some((chain, inverse)) = holding.chain[corners[k].curves[i]] else {
                        continue;
                    };
                    let odd = chains.iter().find(|m| m.0 == chain).is_some_and(|m| m.1);
                    let lambda = relation.weights[i].0;
                    if inverse ^ odd { 1.0 / lambda } else { lambda }
                }
            };
            settled.push(Settled {
                ratio,
                chains,
                lines,
            });
        }
        settled
    }
}
