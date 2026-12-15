//! Whether two rational curves on one parameter lie within a distance of
//! each other at every parameter: a proof on their control points, with
//! every rounding bounded.
//!
//! With the curves `A / W` and `B / V` in homogeneous form, their
//! difference is `(A V - B W) / (W V)`. Both numerator and denominator
//! are polynomials over each Bezier piece between the two curves' knots,
//! formed in scaled Bernstein form by convolution ([`bounded`]). With
//! `D_i` and `w_i` their standard Bernstein coefficients and every `w_i`
//! positive, the difference is a rational Bezier piece with control
//! points `D_i / w_i` and weights `w_i`, so it lies in their hull: over
//! the piece the distance is at most the largest `|D_i| / w_i`. A piece whose bound is too loose is halved and read again; an
//! end of a piece, where the coefficients are the values, shows a
//! distance beyond the target outright.

use ogeom_core::{OgeomResult, ogeom_bail};
use ogeom_math::{KnotVector, Point, Weighted};

use super::bounded::{self, Bounded, Grid, Point4, Scaled, breaks, convolved, halved, standard};

/// How many times a piece whose bound is too loose is halved before the
/// two curves are refused as not shown within the distance.
const DEPTH: usize = 8;

/// One floating-point operation's rounding, outward, on a result of
/// non-negative terms each read once: `1 + 4 eps` covers the few
/// roundings of a length or a quotient.
const UP: f64 = 1.0 + 4.0 * f64::EPSILON;

/// A rational curve in homogeneous form: its knots and its control
/// points, each in a row of its own, carried with their bounds.
pub(super) type Curve<'a> = (&'a KnotVector, Grid);

/// A net of floats as a [`Grid`], exact: `net[x][y]`.
pub(super) fn exact(net: &[Vec<Weighted<Point>>]) -> Grid {
    net.iter()
        .map(|row| {
            row.iter()
                .map(|w| {
                    [
                        Bounded::exact(w.scaled.x),
                        Bounded::exact(w.scaled.y),
                        Bounded::exact(w.scaled.z),
                        Bounded::exact(w.weight),
                    ]
                })
                .collect()
        })
        .collect()
}

/// A curve's control points as a [`Curve`]'s net, exact.
pub(super) fn points(control: &[Weighted<Point>]) -> Grid {
    exact(&control.iter().map(|w| vec![*w]).collect::<Vec<_>>())
}

/// The row of `grid` at `t` along `x`, on `knots`: `t` inserted until it
/// is `p` deep, where the one basis function not zero at `t` is the one
/// whose point is the row. At an end whose `p + 1` knots are all equal
/// the row is the end row as it stands. A row of an iso-curve of the
/// net's surface, as a [`Curve`]'s net along `y`.
pub(super) fn row_at(knots: &KnotVector, mut grid: Grid, t: f64) -> Grid {
    let p = knots.degree();
    let (lo, hi) = knots.domain();
    let all = knots.knots();
    let t = t.clamp(lo, hi);
    let row = if t == lo && all[..=p].iter().all(|&x| x == lo) {
        grid.swap_remove(0)
    } else if t == hi && all[all.len() - p - 1..].iter().all(|&x| x == hi) {
        grid.swap_remove(grid.len() - 1)
    } else {
        let mut u = knots.knots().to_vec();
        while u.iter().filter(|&&x| x == t).count() < p {
            bounded::insert(&mut u, p, &mut grid, t);
        }
        grid.swap_remove(u.partition_point(|&x| x < t) - 1)
    };
    row.into_iter().map(|w| vec![w]).collect()
}

/// What [`within`] found.
#[derive(Debug, PartialEq)]
pub(super) enum Verdict {
    /// The two curves are within the distance at every parameter.
    Within,
    /// At parameter `t` they are at least `d` apart, beyond the distance.
    Apart(f64, f64),
    /// Neither could be shown on the piece around `t`.
    Unproven(f64),
}

/// Whether `a` and `b` lie within `distance` of each other at every
/// parameter of their shared domain. `b` is named `what` where the two do
/// not share it.
///
/// # Errors
///
/// A construction error when the two curves do not share their domain.
pub(super) fn within(
    a: Curve<'_>,
    b: Curve<'_>,
    distance: f64,
    what: &str,
) -> OgeomResult<Verdict> {
    if a.0.domain() != b.0.domain() {
        ogeom_bail!(
            Construction,
            "the skin and {what} measured against it do not share their parameters"
        );
    }
    let at = breaks(a.0, b.0);
    let (pa, pb) = (
        bounded::pieces(a.0, a.1, &at),
        bounded::pieces(b.0, b.1, &at),
    );
    let mut stack: Vec<(Grid, Grid, (f64, f64), usize)> = pa
        .into_iter()
        .zip(pb)
        .zip(at.windows(2))
        .map(|((a, b), w)| (a, b, (w[0], w[1]), 0))
        .collect();
    while let Some((a, b, (t0, t1), level)) = stack.pop() {
        let (gap, weight) = difference(&a, &b);
        let (gap, weight) = (standard_vector(&gap), standard(&weight));
        let n = weight.len() - 1;
        // `D / (W V)` is a rational Bezier piece whose control points are
        // `D_i / (W V)_i`, weighted by `(W V)_i`: with every weight
        // positive it lies in their hull.
        let bound = gap
            .iter()
            .zip(&weight)
            .map(|(d, w)| {
                let low = w[0].v - w[0].bound();
                let one = longest(d) / low * UP;
                if low > 0.0 && one.is_finite() {
                    one
                } else {
                    f64::INFINITY
                }
            })
            .fold(0.0_f64, f64::max);
        if bound <= distance {
            continue;
        }
        // At either end a coefficient is the value there.
        for (i, t) in [(0, t0), (n, t1)] {
            let (top, below) = (shortest(&gap[i]), weight[i][0].v + weight[i][0].bound());
            if below > 0.0 && below.is_finite() && top / UP / (below * UP) > distance {
                return Ok(Verdict::Apart(t, top / UP / (below * UP)));
            }
        }
        let tm = 0.5 * (t0 + t1);
        if level == DEPTH {
            return Ok(Verdict::Unproven(tm));
        }
        let ((a0, a1), (b0, b1)) = (halved(&a), halved(&b));
        stack.push((a0, b0, (t0, tm), level + 1));
        stack.push((a1, b1, (tm, t1), level + 1));
    }
    Ok(Verdict::Within)
}

/// `A V - B W` per coordinate and `W V`, over a Bezier piece of each
/// curve, in scaled Bernstein form.
fn difference(a: &Grid, b: &Grid) -> ([Scaled; 3], Scaled) {
    let scaled = |g: &Grid, c: usize| -> Scaled {
        let p = g.len() - 1;
        g.iter()
            .enumerate()
            .map(|(i, row)| vec![row[0][c].mul(bounded::choose(p, i))])
            .collect()
    };
    let (wa, wb) = (scaled(a, 3), scaled(b, 3));
    let gap = core::array::from_fn(|c| {
        let (x, y) = (convolved(&scaled(a, c), &wb), convolved(&scaled(b, c), &wa));
        x.iter()
            .zip(&y)
            .map(|(r, s)| r.iter().zip(s).map(|(p, q)| p.sub(*q)).collect())
            .collect()
    });
    (gap, convolved(&wa, &wb))
}

/// The coefficients of each coordinate in standard form, gathered per
/// coefficient.
fn standard_vector(gap: &[Scaled; 3]) -> Vec<Point4> {
    let [x, y, z] = gap.each_ref().map(standard);
    (0..x.len())
        .map(|i| [x[i][0], y[i][0], z[i][0], Bounded::exact(0.0)])
        .collect()
}

/// At least the length of the exact vector `c` stands for, at most its
/// three coordinates' values plus their bounds; infinite where one of
/// those is not finite. Scaled by the largest so no square under- or
/// overflows past what [`UP`] covers.
fn longest(c: &Point4) -> f64 {
    let sides = [c[0], c[1], c[2]].map(|x| x.v.abs() + x.bound());
    length(sides).map_or(f64::INFINITY, |l| l * UP)
}

/// At most the length of the exact vector `c` stands for: each
/// coordinate's value less its bound, where that is still the same sign;
/// zero where that cannot be stated.
fn shortest(c: &Point4) -> f64 {
    let sides = [c[0], c[1], c[2]].map(|x| (x.v.abs() - x.bound()).max(0.0));
    length(sides).map_or(0.0, |l| l / UP)
}

/// `|(a, b, c)|` for non-negative sides, scaled by the largest: each
/// ratio at most one, so the sum is at least one and a square lost to
/// underflow moves it by under the unit roundoff. `None` where a side is
/// not finite.
fn length(sides: [f64; 3]) -> Option<f64> {
    if !sides.iter().all(|x| x.is_finite()) {
        return None;
    }
    let most = sides.iter().copied().fold(0.0_f64, f64::max);
    if most == 0.0 {
        return Some(0.0);
    }
    Some(most * sides.iter().map(|x| (x / most).powi(2)).sum::<f64>().sqrt())
}

#[cfg(test)]
mod tests {
    use ogeom_core::OgeomResult;
    use ogeom_math::bspline;

    use super::*;

    /// A quarter of the circle of `radius` about the origin in the xy
    /// plane, rational quadratic, its middle weight `sqrt(2) / 2`.
    fn quarter(radius: f64) -> Vec<Weighted<Point>> {
        let half = core::f64::consts::FRAC_1_SQRT_2;
        [(1.0, 0.0, 1.0), (1.0, 1.0, half), (0.0, 1.0, 1.0)]
            .iter()
            .map(|&(x, y, w)| Weighted {
                scaled: Point::new(radius * x * w, radius * y * w, 0.0),
                weight: w,
            })
            .collect()
    }

    #[test]
    fn two_rational_arcs_a_gap_apart_are_within_just_past_it_and_apart_just_short_of_it()
    -> OgeomResult<()> {
        // Two concentric quarter circles on one parameter, radii 1 and
        // 1.25: at every parameter the two points lie on one ray, a
        // quarter apart. The outer arc carries two knots more, so the
        // pieces are cut at the union of both curves' knots.
        let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)?;
        let inner = quarter(1.0);
        let (mut k, mut outer) = (knots.clone(), quarter(1.25));
        for t in [0.3, 0.7] {
            (k, outer) = bspline::insert_knot(&k, &outer, t, 1, ogeom_core::Tolerances::default())?;
        }
        let (a, b) = (|| (&knots, points(&inner)), || (&k, points(&outer)));
        assert_eq!(within(a(), b(), 0.25 * 1.001, "an arc")?, Verdict::Within);
        match within(a(), b(), 0.25 * 0.999, "an arc")? {
            Verdict::Apart(_, d) => assert!(d > 0.25 * 0.999 && d <= 0.25 * (1.0 + 1e-12)),
            other => panic!("expected the arcs apart, got {other:?}"),
        }
        Ok(())
    }

    #[test]
    fn a_curve_shifted_by_its_own_weights_is_within_the_shift_where_its_weights_vary_tenfold()
    -> OgeomResult<()> {
        // `B = A + d W` is the curve moved by `d`: the numerator's
        // coefficients are those of `d W^2`, the denominator's of `W^2`.
        // Read as a rational piece their ratios are each `d`; the largest
        // numerator over the smallest denominator would be a hundred times
        // too loose with weights from 1 to 10.
        let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)?;
        let d = [1e-3, -2e-3, 0.5e-3];
        let a: Vec<Weighted<Point>> = [(0.0, 1.0), (1.0, 10.0), (2.0, 1.0)]
            .iter()
            .map(|&(x, w)| Weighted {
                scaled: Point::new(x * w, x * x * w, 0.0),
                weight: w,
            })
            .collect();
        let b: Vec<Weighted<Point>> = a
            .iter()
            .map(|p| Weighted {
                scaled: Point::new(
                    p.scaled.x + d[0] * p.weight,
                    p.scaled.y + d[1] * p.weight,
                    p.scaled.z + d[2] * p.weight,
                ),
                weight: p.weight,
            })
            .collect();
        let gap = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        let (a, b) = (|| (&knots, points(&a)), || (&knots, points(&b)));
        assert_eq!(within(a(), b(), gap * 1.001, "a curve")?, Verdict::Within);
        assert!(matches!(
            within(a(), b(), gap * 0.999, "a curve")?,
            Verdict::Apart(..)
        ));
        Ok(())
    }

    #[test]
    fn a_row_at_an_end_whose_knots_are_not_all_equal_is_the_curve_there() -> OgeomResult<()> {
        // Knots `0, 1e-12, 2e-12` at the start, a hair from clamped: the
        // domain starts at `2e-12`, where the curve is a blend of the
        // first control points, not the first. The row is taken by
        // insertion, within rounding of the curve there.
        let knots = KnotVector::new(vec![0.0, 1e-12, 2e-12, 0.5, 1.0, 1.0, 1.0], 2)?;
        let control: Vec<Weighted<Point>> = [(0.0, 0.0), (1.0, 2.0), (2.0, -1.0), (3.0, 0.5)]
            .iter()
            .map(|&(x, y)| Weighted {
                scaled: Point::new(x, y, 0.0),
                weight: 1.0,
            })
            .collect();
        let (lo, _) = knots.domain();
        let row = row_at(&knots, points(&control), lo);
        let on = bspline::evaluate(&knots, &control, lo, ogeom_core::Tolerances::default())?;
        let got = row[0][0];
        for (c, want) in [on.scaled.x, on.scaled.y, on.scaled.z, on.weight]
            .into_iter()
            .enumerate()
        {
            assert!(
                (got[c].v - want).abs() <= got[c].bound() + 1e-15,
                "coordinate {c}: {} against {want}",
                got[c].v
            );
        }
        assert!((got[0].v - control[0].scaled.x).abs() > 1e-13);
        Ok(())
    }
}
