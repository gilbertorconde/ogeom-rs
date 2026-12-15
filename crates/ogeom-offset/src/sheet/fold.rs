//! Whether a skin runs the same way as another along one parameter: a
//! proof on their control nets, with every rounding bounded.
//!
//! With `S = A / W` a skin in homogeneous form and `x` the parameter read,
//! `W^2 S_x = A_x W - A W_x`, a polynomial over each Bezier patch of the
//! net. Over a patch the sign of `S_x . F_x`, `F` the skin read against,
//! is the sign of the product of the two numerators, again a polynomial.
//! The patches are cut out of the nets by knot insertion at the knots of
//! both skins each way, so a knot where a skin is only continuous parts
//! two patches and each reads its own side. The product is formed in
//! scaled Bernstein form, coefficient `c_ij` times `C(n, i) C(m, j)`, in
//! which a product of polynomials is a plain convolution and a sign is
//! unchanged. Every coefficient positive proves the product positive over
//! the patch.
//!
//! Each number is carried with a bound on how far rounding has moved it
//! from the exact value of the same computation on the input nets
//! ([`Bounded`]), so a coefficient is positive when it clears its bound.
//! No collocation and no inverse are taken.

use ogeom_core::{OgeomResult, ogeom_bail};
use ogeom_math::{KnotVector, Point, Weighted};

use super::bounded::{Bounded, Grid, Scaled, breaks, dot, numerator, patches, quarters};

/// How far below zero a coefficient on the flush row may read and pass,
/// in units of the same coefficient formed from the two numerators'
/// lengths. This is a tolerance for the net's own construction, not a
/// proof: a run-in leaving square to the spine has the product zero along
/// its end row in exact geometry, and its net, built in floating point,
/// reads up to about 31 units of rounding below zero there; this allows
/// 256.
///
/// What passes: with `N_S` and `N_F` the two numerators, a coefficient on
/// the flush row passes when it is at least `-FLUSH (|N_S| |N_F|)` beyond
/// its rounding bound, `|N_S| |N_F|` the product formed from each
/// coefficient's length. At the row's two corners a coefficient is the
/// value there, so the run-in's slope there makes an angle with the rigid
/// skin's of at most a right angle plus `asin(FLUSH)`, about `6e-14`,
/// plus the rounding bound over `|N_S| |N_F|`. Between the corners the
/// product along the row is at least
/// `-(FLUSH max(|N_S| |N_F|) + 2E)`, `E` the largest rounding bound. Every
/// coefficient off the flush row must clear zero by its bound.
const FLUSH: f64 = 256.0 * f64::EPSILON / 2.0;

/// The row across, at the start or the end of the parameter read, that
/// may read a hair below zero: where a run-in leaves its end condition.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Row {
    First,
    Last,
}

/// A skin as [`read`] takes it: its knots and its homogeneous net, rows
/// along `v`, `net[j][i]` over `u`'s `i`-th and `v`'s `j`-th basis.
#[derive(Clone, Copy)]
pub(super) struct Sheet<'a> {
    pub(super) u: &'a KnotVector,
    pub(super) v: &'a KnotVector,
    pub(super) net: &'a [Vec<Weighted<Point>>],
}

impl<'a> Sheet<'a> {
    /// The knots along the parameter read, then across it.
    fn axes(self, across: bool) -> (&'a KnotVector, &'a KnotVector) {
        if across {
            (self.v, self.u)
        } else {
            (self.u, self.v)
        }
    }
}

/// What [`read`] found.
#[derive(Debug, PartialEq)]
pub(super) enum Verdict {
    /// The product is proved positive everywhere, save on the flush row,
    /// which passes [`FLUSH`]'s tolerance.
    Forward,
    /// The product is shown not positive at `(u, v)` (on the flush row:
    /// below zero by more than [`FLUSH`]'s tolerance).
    Fold(f64, f64),
    /// Neither could be shown on the patch around `(u, v)`.
    Unproven(f64, f64),
}

/// Whether `skin` runs the way `free` does along `u` (`across` false) or
/// along `v` (`across` true): the product of the two derivatives is
/// proved positive over the whole skin, save on the row across at the
/// end `flush` names, which passes [`FLUSH`]'s tolerance. A patch that
/// neither passes nor is shown to fold at a corner is quartered and read
/// again, `depth` times at most.
///
/// # Errors
///
/// A construction error when the two skins do not share their parameter
/// domains, or a skin has degree zero along the parameter read.
pub(super) fn read(
    skin: Sheet<'_>,
    free: Sheet<'_>,
    across: bool,
    flush: Option<Row>,
    depth: usize,
) -> OgeomResult<Verdict> {
    let ((sx, sy), (fx, fy)) = (skin.axes(across), free.axes(across));
    if sx.domain() != fx.domain() || sy.domain() != fy.domain() {
        ogeom_bail!(
            Construction,
            "a skin and the skin it is read against do not share their parameters"
        );
    }
    if sx.degree() == 0 || fx.degree() == 0 {
        ogeom_bail!(
            Construction,
            "a skin of degree zero has no derivative to read along"
        );
    }
    let (bx, by) = (breaks(sx, fx), breaks(sy, fy));
    let grid = |s: Sheet<'_>| -> Grid {
        let point = |w: &Weighted<Point>| {
            [
                Bounded::exact(w.scaled.x),
                Bounded::exact(w.scaled.y),
                Bounded::exact(w.scaled.z),
                Bounded::exact(w.weight),
            ]
        };
        if across {
            s.net
                .iter()
                .map(|row| row.iter().map(point).collect())
                .collect()
        } else {
            (0..s.net[0].len())
                .map(|i| s.net.iter().map(|row| point(&row[i])).collect())
                .collect()
        }
    };
    let (ps, pf) = (
        patches(sx, sy, grid(skin), &bx, &by),
        patches(fx, fy, grid(free), &bx, &by),
    );
    let at = |x: f64, y: f64| if across { (y, x) } else { (x, y) };
    let mut stack = Vec::with_capacity(ps.len());
    for (a, (s_row, f_row)) in ps.into_iter().zip(pf).enumerate() {
        for (b, (s, f)) in s_row.into_iter().zip(f_row).enumerate() {
            stack.push((s, f, (bx[a], bx[a + 1]), (by[b], by[b + 1]), 0));
        }
    }
    let (first, last) = (bx[0], bx[bx.len() - 1]);
    while let Some((s, f, (x0, x1), (y0, y1), level)) = stack.pop() {
        let (ns, nf) = (numerator(&s), numerator(&f));
        let g = dot(&ns, &nf);
        let (nx, ny) = (g.len() - 1, g[0].len() - 1);
        // The index of the flush row along this patch, when the patch
        // reaches it, and the allowance of each coefficient on it.
        let row = match flush {
            Some(Row::First) if x0 == first => Some(0),
            Some(Row::Last) if x1 == last => Some(nx),
            _ => None,
        };
        let size: Vec<f64> = row
            .map(|i| {
                magnitude(&ns, &nf, i)
                    .into_iter()
                    .map(|m| FLUSH * m)
                    .collect()
            })
            .unwrap_or_default();
        let slack = |i: usize, j: usize| if row == Some(i) { size[j] } else { 0.0 };
        let clears = g.iter().enumerate().all(|(i, r)| {
            r.iter().enumerate().all(|(j, c)| {
                if row == Some(i) {
                    c.v + c.bound() + slack(i, j) >= 0.0
                } else {
                    c.v - c.bound() > 0.0
                }
            })
        });
        if clears {
            continue;
        }
        // A corner's coefficient is the product's value there.
        for (i, j, x, y) in [
            (0, 0, x0, y0),
            (nx, 0, x1, y0),
            (0, ny, x0, y1),
            (nx, ny, x1, y1),
        ] {
            let c = g[i][j];
            let top = c.v + c.bound() + slack(i, j);
            if top < 0.0 || (row != Some(i) && top <= 0.0) {
                let (u, v) = at(x, y);
                return Ok(Verdict::Fold(u, v));
            }
        }
        let (xm, ym) = (0.5 * (x0 + x1), 0.5 * (y0 + y1));
        if level == depth {
            let (u, v) = at(xm, ym);
            return Ok(Verdict::Unproven(u, v));
        }
        let (s_halves, f_halves) = (quarters(&s), quarters(&f));
        for ((s, f), (xs, ys)) in s_halves.into_iter().zip(f_halves).zip([
            ((x0, xm), (y0, ym)),
            ((x0, xm), (ym, y1)),
            ((xm, x1), (y0, ym)),
            ((xm, x1), (ym, y1)),
        ]) {
            stack.push((s, f, xs, ys, level + 1));
        }
    }
    Ok(Verdict::Forward)
}

/// Row `i` of `|a| |b|`: the product of the two numerators formed from
/// each coefficient's length instead of the coefficient, in floating
/// point.
fn magnitude(a: &[Scaled; 3], b: &[Scaled; 3], i: usize) -> Vec<f64> {
    let lengths = |n: &[Scaled; 3]| -> Vec<Vec<f64>> {
        (0..n[0].len())
            .map(|k| {
                (0..n[0][0].len())
                    .map(|l| n.iter().map(|c| c[k][l].v.powi(2)).sum::<f64>().sqrt())
                    .collect()
            })
            .collect()
    };
    let (a, b) = (lengths(a), lengths(b));
    let mut out = vec![0.0; a[0].len() + b[0].len() - 1];
    for (k, ra) in a.iter().enumerate() {
        let Some(rb) = i.checked_sub(k).and_then(|l| b.get(l)) else {
            continue;
        };
        for (j, x) in ra.iter().enumerate() {
            for (l, y) in rb.iter().enumerate() {
                out[j + l] += x * y;
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    type Net = Vec<Vec<Weighted<Point>>>;

    /// A skin of degree `p` along `u`, one span, whose slices run along x
    /// at speed `x'(u) = u^2 + b u + c` (`x = u^3 / 3 + b u^2 / 2 + c u`,
    /// written exactly in Bernstein form), two rows a unit apart in y;
    /// and the free skin `(u, v, 0)` it is read against. The product of
    /// their slopes along is then of degree `2 (2p - 1)` in the numerators
    /// the proof forms, `4p - 2` once their cancelling top terms go.
    #[allow(clippy::cast_precision_loss)]
    fn pair(p: usize, b: f64, c: f64) -> OgeomResult<(KnotVector, KnotVector, [Net; 2])> {
        let power = [0.0, c, 0.5 * b, 1.0 / 3.0];
        let choose =
            |n: usize, k: usize| (0..k).fold(1.0, |m, i| m * (n - i) as f64 / (i + 1) as f64);
        let x: Vec<f64> = (0..=p)
            .map(|i| {
                (0..=3.min(i))
                    .map(|k| power[k] * choose(i, k) / choose(p, k))
                    .sum()
            })
            .collect();
        let mut knots = vec![0.0; p + 1];
        knots.extend(vec![1.0; p + 1]);
        let u = KnotVector::new(knots, p)?;
        let v = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?;
        let at = |x: f64, y: f64| Weighted {
            scaled: Point::new(x, y, 0.0),
            weight: 1.0,
        };
        let skin = (0..2)
            .map(|j| x.iter().map(|&xi| at(xi, j as f64)).collect())
            .collect();
        let free = (0..2)
            .map(|j| (0..=p).map(|i| at(i as f64 / p as f64, j as f64)).collect())
            .collect();
        Ok((u, v, [skin, free]))
    }

    fn verdict(p: usize, b: f64, c: f64) -> OgeomResult<Verdict> {
        let (u, v, [skin, free]) = pair(p, b, c)?;
        let sheet = |net| Sheet { u: &u, v: &v, net };
        read(sheet(&skin), sheet(&free), false, None, 8)
    }

    #[test]
    fn a_slice_stopping_at_a_corner_is_a_fold_at_degree_22_and_30() -> OgeomResult<()> {
        // x' = u (u + 0.6): the slice stands still at u = 0, the edge
        // collapsed there: the product's corner coefficient is exactly
        // zero, a fold, with no rounding to hide it.
        for p in [6, 8] {
            assert!(
                matches!(verdict(p, 0.6, 0.0)?, Verdict::Fold(u, _) if u == 0.0),
                "degree {p}"
            );
        }
        Ok(())
    }

    #[test]
    fn a_slice_dipping_backwards_between_reads_is_a_fold_at_degree_22() -> OgeomResult<()> {
        // x' = (u - 0.3)^2 - 1e-6: backwards on 0.3 +- 1e-3, under one
        // part in a thousand of the patch.
        assert!(matches!(
            verdict(6, -0.6, 0.09 - 1e-6)?,
            Verdict::Fold(u, _) if (u - 0.3).abs() < 1e-3
        ));
        Ok(())
    }

    #[test]
    fn a_slice_slowing_to_a_thousandth_runs_forward_at_degree_22_and_30() -> OgeomResult<()> {
        // x' = (u - 0.3)^2 + 1e-3: the Bernstein coefficients over the
        // whole span dip below zero, so the proof must quarter to show it.
        for p in [6, 8] {
            assert_eq!(
                verdict(p, -0.6, 0.09 + 1e-3)?,
                Verdict::Forward,
                "degree {p}"
            );
        }
        Ok(())
    }

    /// A rational skin of degree two along `u` over two spans that meet
    /// with a corner, the knot `0.5` doubled, its slices' x along the
    /// columns `x` with weights `w`, two rows a unit apart in y; and the
    /// free skin `(u, v, 0)` on the knots `0.25` and `0.75` once each and
    /// `0.5` once, so the proof inserts each skin's knots into the other.
    fn cornered(x: [f64; 5], w: [f64; 5]) -> OgeomResult<Verdict> {
        let u = KnotVector::new(vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0], 2)?;
        let free_u = KnotVector::new(vec![0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0], 2)?;
        let v = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?;
        let row = |y: f64| -> Vec<Weighted<Point>> {
            x.iter()
                .zip(w)
                .map(|(&x, w)| Weighted {
                    scaled: Point::new(x * w, y * w, 0.0),
                    weight: w,
                })
                .collect()
        };
        let skin = vec![row(0.0), row(1.0)];
        // `u` itself on `free_u`: each control point at its Greville
        // abscissa, the average of the two knots after it.
        let knots = free_u.knots();
        let free_row = |y: f64| -> Vec<Weighted<Point>> {
            (0..6)
                .map(|i| Weighted {
                    scaled: Point::new(0.5 * (knots[i + 1] + knots[i + 2]), y, 0.0),
                    weight: 1.0,
                })
                .collect()
        };
        let free = vec![free_row(0.0), free_row(1.0)];
        read(
            Sheet {
                u: &u,
                v: &v,
                net: &skin,
            },
            Sheet {
                u: &free_u,
                v: &v,
                net: &free,
            },
            false,
            None,
            8,
        )
    }

    #[test]
    fn a_rational_skin_turning_back_past_a_corner_knot_is_a_fold_on_its_own_side() -> OgeomResult<()>
    {
        // Control x rising to the corner at u = 0.5 and on past it: with
        // positive weights each span is monotone, so the skin runs forward.
        let weights = [1.0, 2.0, 1.0, 0.5, 1.0];
        assert_eq!(
            cornered([0.0, 0.3, 1.0, 1.6, 2.0], weights)?,
            Verdict::Forward
        );
        // Past the corner the control x falls: the second span runs back
        // from its first point on, while the first span still runs forward
        // up to the corner. Read at the corner from the left, the product
        // is positive; the fold is on the right span's own side.
        match cornered([0.0, 0.3, 1.0, 0.6, 0.2], weights)? {
            Verdict::Fold(u, _) => assert!(u >= 0.5, "fold read at u = {u}"),
            other => panic!("expected a fold past the corner, got {other:?}"),
        }
        Ok(())
    }

    /// The skin `(u + v, k v^2 - lean v, 0)` read across against the free
    /// skin `(u, v, 0)`: the product of their slopes across is
    /// `2 k v - lean`, below zero by `lean` on the row `v = 0`, where the
    /// skin's slope `(1, -lean, 0)` leans back past square to the free
    /// skin's `(0, 1, 0)` by `lean` radians, and positive past
    /// `v = lean / 2k`.
    fn lean_back(k: f64, lean: f64, flush: Option<Row>) -> OgeomResult<Verdict> {
        let u = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?;
        let (v2, v1) = (
            KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)?,
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?,
        );
        let at = |x: f64, y: f64| Weighted {
            scaled: Point::new(x, y, 0.0),
            weight: 1.0,
        };
        let skin: Net = [(0.0, 0.0), (0.5, -0.5 * lean), (1.0, k - lean)]
            .iter()
            .map(|&(x, y)| vec![at(x, y), at(x + 1.0, y)])
            .collect();
        let free: Net = (0..2)
            .map(|j| (0..2).map(|i| at(f64::from(i), f64::from(j))).collect())
            .collect();
        read(
            Sheet {
                u: &u,
                v: &v2,
                net: &skin,
            },
            Sheet {
                u: &u,
                v: &v1,
                net: &free,
            },
            true,
            flush,
            8,
        )
    }

    #[test]
    fn only_the_flush_row_may_lean_back_and_only_by_rounding_of_its_own_slopes() -> OgeomResult<()>
    {
        let fold_on_first_row =
            |verdict: Verdict| matches!(verdict, Verdict::Fold(_, v) if v == 0.0);
        // A lean of about 90 units of rounding, on a skin running fast
        // across away from the row (k large): passes on the flush row,
        // and is a fold on the same row when another row is the flush one
        // or none is.
        let k = 1e4;
        assert_eq!(lean_back(k, 1e-14, Some(Row::First))?, Verdict::Forward);
        assert!(fold_on_first_row(lean_back(k, 1e-14, Some(Row::Last))?));
        assert!(fold_on_first_row(lean_back(k, 1e-14, None)?));
        // A lean of a picoradian is beyond rounding of the row's own
        // slopes, unit long, however large the product grows elsewhere on
        // the patch.
        assert!(fold_on_first_row(lean_back(k, 1e-12, Some(Row::First))?));
        Ok(())
    }
}
