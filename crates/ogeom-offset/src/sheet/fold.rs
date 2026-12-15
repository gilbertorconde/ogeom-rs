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

use super::bounded::{Bounded, Grid, breaks, dot, numerator, patches, quarters};

/// How far below zero the product across may read and pass, as a share
/// of the patch's largest scaled coefficient `M`. This is a tolerance for
/// the net's own construction, not a proof: a run-in leaving square to
/// the spine has the product zero along that row in exact geometry, and
/// its net, built in floating point, reads about `1e-19 M` there.
///
/// What passes: every coefficient of a passing patch is exactly at least
/// `-(FLUSH M + 2E)`, `E` the largest rounding bound on the patch, and the
/// scaled basis sums to at most one, so the product is at least that over
/// the whole patch. With `S_x = (p / D) N_S / W^2`, `p` the skin's degree
/// across, `D` the patch's width and `W` the skin's weight, and the same
/// for the rigid skin `F`, the run-in's slope along the rigid sweep's
/// direction is at least `-(FLUSH M + 2E) p / (D W^2 |N_F|)`. Over the
/// patch it turns back along the sweep by at most
/// `(FLUSH M + 2E) p / min(W^2 |N_F|)`. `M` grows with the binomials of
/// the product's degree, so on a patch whose numerators are large
/// against their dot product (a run-in leaving obliquely) this can refuse
/// more than the run-in's own rounding.
const FLUSH: f64 = 1e-14;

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
    /// The product is proved positive everywhere along; across, every
    /// patch passes [`FLUSH`]'s tolerance.
    Forward,
    /// The product is shown not positive at `(u, v)` (across: below zero by
    /// more than [`FLUSH`]).
    Fold(f64, f64),
    /// Neither could be shown on the patch around `(u, v)`.
    Unproven(f64, f64),
}

/// Whether `skin` runs the way `free` does along `u` (`across` false) or
/// along `v` (`across` true). Along, the product of the two derivatives
/// is proved positive over the whole skin. Across, each patch passes
/// [`FLUSH`]'s tolerance, which bounds how far a run-in may turn back. A
/// patch that neither passes nor is shown to fold at a corner is halved
/// each way and read again, `depth` times at most.
///
/// # Errors
///
/// A construction error when the two skins do not share their parameter
/// domains, or a skin has degree zero along the parameter read.
pub(super) fn read(
    skin: Sheet<'_>,
    free: Sheet<'_>,
    across: bool,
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
    while let Some((s, f, (x0, x1), (y0, y1), level)) = stack.pop() {
        let g = dot(&numerator(&s), &numerator(&f));
        // Across, the net's own rounding may leave a row that is zero
        // in exact geometry a hair below it: that much passes.
        let flush = if across {
            FLUSH * g.iter().flatten().fold(0.0_f64, |m, c| m.max(c.v.abs()))
        } else {
            0.0
        };
        let clears = |c: &Bounded| {
            let room = c.bound();
            if across {
                c.v + room + flush >= 0.0
            } else {
                c.v - room > 0.0
            }
        };
        if g.iter().flatten().all(clears) {
            continue;
        }
        // A corner's coefficient is the product's value there.
        let (nx, ny) = (g.len() - 1, g[0].len() - 1);
        for (i, j, x, y) in [
            (0, 0, x0, y0),
            (nx, 0, x1, y0),
            (0, ny, x0, y1),
            (nx, ny, x1, y1),
        ] {
            let c = g[i][j];
            let top = c.v + c.bound() + flush;
            if top < 0.0 || (!across && top <= 0.0) {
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
        read(sheet(&skin), sheet(&free), false, 8)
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
}
