//! The two-rail walls, each pole carried with a certified bound on how far
//! it can lie from its exact construction.
//!
//! The exact construction takes each input curve as [`input`] reads it,
//! within its bounds of the exact input, and the profile normal as the unit
//! normal of any plane the exact profile poles lie in (see
//! [`ProfilePlane`]).
//! For each such choice it projects every rail chord and the offset of
//! every profile pole from the first rail start onto the section plane,
//! and places pole `k` of row `i` at `A_i + s_k x_i + t_k (n × x_i)`, with
//! `s_k` and `t_k` the pole's chord coordinates in the first row. Every
//! value along the way is a [`Free`] form: linear in the normal's two
//! degrees of freedom, with a bound on the rest, the rounding of each
//! operation and of each input included.

use super::*;

use super::bounded::norm_up;

/// The smallest subnormal, `2^-1074`.
const TINY: f64 = f64::from_bits(1);

fn up_add(x: f64, y: f64) -> f64 {
    (x + y).next_up()
}

fn up_mul(x: f64, y: f64) -> f64 {
    (x * y).next_up()
}

fn up_div(x: f64, y: f64) -> f64 {
    (x / y).next_up()
}

/// A sum of nonnegative terms rounded up. Rounding to nearest and then
/// up never falls below the exact result.
fn up_sum(terms: &[f64]) -> f64 {
    terms.iter().fold(0.0, |s, &t| up_add(s, t))
}

/// The largest magnitude a bounded value can stand for. NaN never wins a
/// `max`, so it reads as unbounded.
fn upper(x: Bounded) -> f64 {
    let u = up_add(x.v.abs(), x.bound());
    if u.is_nan() { f64::INFINITY } else { u }
}

/// How far a stored float can lie from the real it was rounded from:
/// half an ulp, at most `u |v|`, or half a subnormal step.
fn rounded(v: f64) -> f64 {
    up_add(up_mul(UNIT, v.abs()), TINY)
}

/// `v + a σ1 + b σ2`, within `e` of the exact quantity for every
/// admissible profile normal, where `σ1` and `σ2` in `[-1, 1]` fix that
/// normal (see [`normal`]). Each operation keeps the first order in the
/// `σ` and bounds the second order, the operands' `e` and its own
/// rounding in `e`.
#[derive(Clone, Copy, Debug)]
struct Free {
    v: f64,
    a: f64,
    b: f64,
    e: f64,
}

type Free3 = [Free; 3];

impl Free {
    const fn exact(v: f64) -> Self {
        Self {
            v,
            a: 0.0,
            b: 0.0,
            e: 0.0,
        }
    }

    /// A stored coordinate, read as rounded from the real it stands for.
    fn stored(v: f64) -> Self {
        Self {
            e: rounded(v),
            ..Self::exact(v)
        }
    }

    fn radius(self) -> f64 {
        up_sum(&[self.a.abs(), self.b.abs(), self.e])
    }

    fn upper(self) -> f64 {
        up_add(self.v.abs(), self.radius())
    }

    fn add(self, o: Self) -> Self {
        let sum = |x: f64, y: f64| Bounded::exact(x).add(Bounded::exact(y));
        let (v, a, b) = (sum(self.v, o.v), sum(self.a, o.a), sum(self.b, o.b));
        Self {
            v: v.v,
            a: a.v,
            b: b.v,
            e: up_sum(&[self.e, o.e, v.bound(), a.bound(), b.bound()]),
        }
    }

    fn sub(self, o: Self) -> Self {
        self.add(Self {
            v: -o.v,
            a: -o.a,
            b: -o.b,
            e: o.e,
        })
    }

    /// `(v1 + d1)(v2 + d2)` is `v1 v2 + v1 d2 + v2 d1 + d1 d2`: the linear
    /// terms in `σ` are kept, and `|d1 d2|` is at most the product of the
    /// radii.
    fn mul(self, o: Self) -> Self {
        let (x, y) = (Bounded::exact(self.v), Bounded::exact(o.v));
        let v = x.mul(y);
        let cross = |p: f64, q: f64| x.mul(Bounded::exact(p)).add(y.mul(Bounded::exact(q)));
        let (a, b) = (cross(o.a, self.a), cross(o.b, self.b));
        Self {
            v: v.v,
            a: a.v,
            b: b.v,
            e: up_sum(&[
                v.bound(),
                a.bound(),
                b.bound(),
                up_mul(self.radius(), o.radius()),
                up_mul(self.v.abs(), o.e),
                up_mul(o.v.abs(), self.e),
            ]),
        }
    }

    /// With `q = v1 / v2`, `(v1 + d1) / (v2 + d2) - q` is
    /// `(d1 - q d2) / v2 - (d1 - q d2) d2 / (v2 (v2 + d2))`: the first
    /// term is linear in `σ` but for the operands' `e`, the second is at
    /// most `(r1 + |q| r2) r2 / (|v2| (|v2| - r2))`.
    fn div(self, o: Self) -> Self {
        let r = o.radius();
        let room = (o.v.abs() - r).next_down();
        let (x, y) = (Bounded::exact(self.v), Bounded::exact(o.v));
        let q = x.div(y);
        let linear = |c: f64, d: f64| Bounded::exact(c).sub(q.mul(Bounded::exact(d))).div(y);
        let (a, b) = (linear(self.a, o.a), linear(self.b, o.b));
        let size = upper(q);
        let e = if room > 0.0 {
            up_sum(&[
                q.bound(),
                a.bound(),
                b.bound(),
                up_div(up_add(self.e, up_mul(size, o.e)), o.v.abs()),
                up_div(
                    up_mul(up_add(self.radius(), up_mul(size, r)), r),
                    (o.v.abs() * room).next_down(),
                ),
            ])
        } else {
            f64::INFINITY
        };
        Self {
            v: q.v,
            a: a.v,
            b: b.v,
            e,
        }
    }
}

fn dot(a: &Free3, b: &Free3) -> Free {
    a[0].mul(b[0]).add(a[1].mul(b[1])).add(a[2].mul(b[2]))
}

fn cross(a: &Free3, b: &Free3) -> Free3 {
    [
        a[1].mul(b[2]).sub(a[2].mul(b[1])),
        a[2].mul(b[0]).sub(a[0].mul(b[2])),
        a[0].mul(b[1]).sub(a[1].mul(b[0])),
    ]
}

/// How far the vector the forms stand for can lie from their values: the
/// largest of `|a σ1 + b σ2|` over the corners of the square (the norm is
/// convex in `σ`), plus the norm of the rest.
fn reach(x: &Free3) -> f64 {
    let corner = |sign: f64| {
        norm_up(core::array::from_fn(|c| {
            up_mul((x[c].a + sign * x[c].b).abs(), 1.0 + f64::EPSILON)
        }))
    };
    let free = corner(1.0).max(corner(-1.0));
    let far = up_add(free, norm_up(x.map(|c| c.e)));
    if far.is_nan() { f64::INFINITY } else { far }
}

/// Whether a bound is at most confusion; a NaN bound is not.
pub(super) fn is_within(bound: f64, tol: Tolerances) -> bool {
    bound <= tol.confusion()
}

/// Names walls whose rounding, with the inputs' own, can move a pole
/// past confusion from its exact construction.
pub(super) const UNCERTIFIED: &str =
    "the two-rail walls lose modelling precision against their exact construction";

fn bdot(a: Vector, b: Vector) -> Bounded {
    let (a, b) = (a.to_array(), b.to_array());
    (0..3).fold(Bounded::exact(0.0), |s, c| {
        s.add(Bounded::exact(a[c]).mul(Bounded::exact(b[c])))
    })
}

/// Every admissible unit normal as `n + σ1 D1 + σ2 D2 + γ n`.
///
/// Write such a normal as `n + δ`, `δ = α u + β w + γ n` in the stored
/// frame. With `f(x)` the stored plane's offset of `x` from `p` less the
/// admissible plane's, `|f| <= spread` at every pole as computed (where
/// `p`, `q` and `r` are read), so
/// `τ_q = (q - p) · δ` and `τ_r` are at most `2 spread` in size. Then
/// `α Q_u + β Q_w = τ_q - γ H_q` and `α R_u + β R_w = τ_r - γ H_r`, with
/// `Q` and `R` the frame coordinates of `q - p` and `r - p` and `H` their
/// heights. Each right side is `σ E` for `E = 2 spread + 1.25 |H|`, since a
/// unit `n + δ` with `n · (n + δ) >= 0` has `|γ| <= 1.12` in a frame
/// whose Gram matrix is within `κ <= 0.05` of the identity (the sweep is
/// the same for either sign of the normal). Solving gives
/// `D1 = E_q (R_w u - R_u w) / det` and `D2 = E_r (Q_u w - Q_w u) / det`.
/// Once `|α| + |β| <= A`, unit length bounds `|γ|` by
/// `A² (1 + κ) + κ + 3 A κ`.
fn normal(fit: &ProfilePlane) -> OgeomResult<Free3> {
    let n = fit.plane.normal().vector();
    let (u, w) = (fit.u, fit.w);
    let [p, q, r] = fit.poles;
    let one = Bounded::exact(1.0);
    let gram = [
        bdot(n, n).sub(one),
        bdot(u, u).sub(one),
        bdot(w, w).sub(one),
        bdot(u, w),
        bdot(u, n),
        bdot(w, n),
    ];
    let kappa = gram.into_iter().map(upper).fold(0.0, f64::max);
    let [qu, qw, qh] = [u, w, n].map(|axis| bounded_dot(q, p, axis));
    let [ru, rw, rh] = [u, w, n].map(|axis| bounded_dot(r, p, axis));
    let side = |h: Bounded| up_add(up_mul(2.0, fit.spread), up_mul(1.25, upper(h)));
    let (eq, er) = (side(qh), side(rh));
    let det = qu.mul(rw).sub(qw.mul(ru));
    let low = (det.v.abs() - det.bound()).next_down();
    let a = up_div(up_add(up_mul(eq, upper(rw)), up_mul(er, upper(qw))), low);
    let b = up_div(up_add(up_mul(er, upper(qu)), up_mul(eq, upper(ru))), low);
    let tilt = up_add(a, b);
    // Beyond these the first order no longer describes the freedom.
    if !(kappa <= 0.05 && low > 0.0 && tilt <= 0.1) {
        ogeom_bail!(Construction, "{UNDERDETERMINED}");
    }
    let gamma = up_sum(&[
        up_mul(up_mul(tilt, tilt), up_add(1.0, kappa)),
        kappa,
        up_mul(3.0, up_mul(tilt, kappa)),
    ]);
    let (u, w, n) = (u.to_array(), w.to_array(), n.to_array());
    Ok(core::array::from_fn(|c| {
        let along = |e: f64, x: Bounded, y: Bounded, s: f64, t: f64| {
            Bounded::exact(e)
                .mul(x.mul(Bounded::exact(s)).sub(y.mul(Bounded::exact(t))))
                .div(det)
        };
        let d1 = along(eq, rw, ru, u[c], w[c]);
        let d2 = along(er, qu, qw, w[c], u[c]);
        Free {
            v: n[c],
            a: d1.v,
            b: d2.v,
            e: up_sum(&[up_mul(gamma, n[c].abs()), d1.bound(), d2.bound()]),
        }
    }))
}

struct Row {
    origin: Free3,
    x: Free3,
    y: Free3,
}

/// The rail rows: each start, and its chord projected onto the section
/// plane with its normal turned a quarter about that plane's normal. The
/// chord is taken between homogeneous points of one weight, so a short
/// chord far out loses nothing to dehomogenizing first.
fn rows(a: &BSplineCurve, b: &BSplineCurve, n: &Free3) -> Vec<(Row, Free)> {
    a.control_points()
        .iter()
        .zip(b.control_points())
        .map(|(p, q)| {
            let w = Free::exact(p.weight);
            let (ps, qs) = (
                p.scaled.to_array().map(Free::stored),
                q.scaled.to_array().map(Free::stored),
            );
            let origin = ps.map(|c| c.div(w));
            let chord: Free3 = if p.weight == q.weight {
                core::array::from_fn(|c| qs[c].sub(ps[c]).div(w))
            } else {
                let v = Free::exact(q.weight);
                core::array::from_fn(|c| qs[c].div(v).sub(origin[c]))
            };
            let rise = dot(&chord, n);
            let x = core::array::from_fn(|c| chord[c].sub(n[c].mul(rise)));
            let y = cross(n, &x);
            (Row { origin, x, y }, rise)
        })
        .collect()
}

/// How far giving rail `b` the weights of `a` moves it: with `c` its
/// first point, each homogeneous point moves by `|Δw| |B_i - c|` and its
/// weight by `|Δw|`, so by [`bounded::gap`]'s argument the curve moves by
/// at most `2 max |Δw| max |B_i - c| / min w`.
fn reweighed(a: &BSplineCurve, b: &BSplineCurve) -> f64 {
    let (ac, bc) = (a.control_points(), b.control_points());
    if ac.iter().zip(bc).all(|(p, q)| p.weight == q.weight) {
        return 0.0;
    }
    let point = |w: &Weighted<Point>| {
        let s = w.scaled.to_array();
        core::array::from_fn::<_, 3, _>(|c| Bounded::exact(s[c]).div(Bounded::exact(w.weight)))
    };
    let start = point(&bc[0]);
    let (mut shift, mut radius, mut lightest) = (0.0_f64, 0.0_f64, f64::INFINITY);
    for (p, q) in ac.iter().zip(bc) {
        shift = shift.max(upper(
            Bounded::exact(p.weight).sub(Bounded::exact(q.weight)),
        ));
        let at = point(q);
        radius = radius.max(norm_up(core::array::from_fn(|c| {
            upper(at[c].sub(start[c]))
        })));
        lightest = lightest.min(q.weight);
    }
    up_div(up_mul(up_mul(2.0, shift), radius), lightest)
}

/// The walls of [`walls`].
pub(super) struct Walls {
    pub(super) surfaces: Vec<BSplineSurface>,
    /// The points the bottom and top rows were built from, for the caps.
    pub(super) caps: [Point; 2],
}

/// The walls swept from each profile edge between the paired rails `a`
/// and `b`, and the largest certified deviation from their exact
/// construction as a fraction of confusion. `inputs` bound each profile
/// edge against its exact input, and `moved` how far each rail as paired
/// lies from its exact input as a curve.
///
/// A tensor B-spline with positive weights is, at every parameter, a
/// convex combination of its poles with coefficients `N_k N_i ω_ki / Σ`.
/// The exact wall has weights `v_k w_i`. With each pole within `d_ki` of
/// its exact place, the wall is within the largest `d_ki` of the exact
/// one. Stored weights rounded by a relative `ρ` change each coefficient
/// by at most `2 ρ / (1 - ρ)` of itself, which moves the wall by that
/// times the net's reach from any one pole. A rail moved by `g` moves the
/// section image `s x + t (n × x)` by `|(s, t)| g`, and `|(s, t)|` along
/// the profile is a convex combination of its poles' values.
///
/// At a fixed rail parameter the wall is an affine image of the profile
/// curve whose linear part stretches by at most `λ = max |x_i| / |x_0|`,
/// so a profile curve that rounded knots move by `g` over matching spans
/// moves the wall by `λ g` there. Caps are planar regions bounded by the
/// first and last rows, so they are within the same bound of the exact
/// caps, plus how far those rows lie from the cap planes.
pub(super) fn walls(
    section: &Section,
    inputs: &[Input],
    a: &BSplineCurve,
    b: &BSplineCurve,
    moved: [f64; 2],
    fit: &ProfilePlane,
    tol: Tolerances,
) -> OgeomResult<(Walls, f64)> {
    if let Some(done) = certified(section, inputs, a, b, moved, &normal(fit)?, tol)? {
        return Ok(done);
    }
    // Name the normal's freedom where the stored normal, read as exact,
    // would have passed.
    let exact = fit.plane.normal().vector().to_array().map(Free::exact);
    if certified(section, inputs, a, b, moved, &exact, tol)?.is_some() {
        ogeom_bail!(Construction, "{UNDERDETERMINED}");
    }
    ogeom_bail!(Construction, "{UNCERTIFIED}")
}

/// The walls of [`walls`] for the normal forms `n`, or `None` if a bound
/// passes confusion.
fn certified(
    section: &Section,
    inputs: &[Input],
    a: &BSplineCurve,
    b: &BSplineCurve,
    moved: [f64; 2],
    n: &Free3,
    tol: Tolerances,
) -> OgeomResult<Option<(Walls, f64)>> {
    let rows = rows(a, b, n);
    let shift_b = up_add(moved[1], reweighed(a, b));
    // Rail `b`'s images follow it where the chords lie in the section
    // plane: they miss it by the chord's rise.
    for (_, rise) in &rows {
        if !is_within(up_sum(&[rise.upper(), moved[0], shift_b]), tol) {
            return Ok(None);
        }
    }
    let first = &rows[0].0;
    let width2 = dot(&first.x, &first.x);
    let caps = [&rows[0].0, &rows[rows.len() - 1].0]
        .map(|row| Point::new(row.origin[0].v, row.origin[1].v, row.origin[2].v));
    let stretch = stretch(&rows);
    let wa = a.control_points();
    let min_v = wa.iter().map(|w| w.weight).fold(f64::INFINITY, f64::min);
    let rails_rational = wa.iter().any(|w| w.weight != min_v);
    let mut nets = Vec::with_capacity(section.edges.len());
    let mut poles = Vec::new();
    let mut drift = 0.0_f64;
    let mut off_caps = 0.0_f64;
    let normal = Vector::new(n[0].v, n[1].v, n[2].v);
    for (edge, input) in section.edges.iter().zip(inputs) {
        let cp = edge.curve.control_points();
        let min_u = cp.iter().map(|w| w.weight).fold(f64::INFINITY, f64::min);
        // Stored weights within `e` of the exact input's differ from them
        // by at most a relative `e / (w - e)`.
        let mut drawn = 0.0_f64;
        for (w, e) in cp.iter().zip(&input.poles) {
            let room = (w.weight - e[3]).next_down();
            drawn = drawn.max(if room > 0.0 {
                up_div(e[3], room)
            } else {
                f64::INFINITY
            });
        }
        let rational = rails_rational || drawn > 0.0 || cp.iter().any(|w| w.weight != min_u);
        let knots = if input.knot_gap > 0.0 {
            up_mul(stretch, input.knot_gap)
        } else {
            0.0
        };
        let mut net = Vec::with_capacity(cp.len() * rows.len());
        for (pole, e) in cp.iter().zip(&input.poles) {
            let v = Free {
                e: e[3],
                ..Free::exact(pole.weight)
            };
            let s = pole.scaled.to_array();
            let scaled: Free3 = core::array::from_fn(|c| Free {
                e: e[c],
                ..Free::exact(s[c])
            });
            let d: Free3 = core::array::from_fn(|c| scaled[c].div(v).sub(first.origin[c]));
            // The bottom row is the profile projected onto the first
            // section plane.
            if !is_within(dot(&d, n).upper(), tol) {
                return Ok(None);
            }
            let s = dot(&d, &first.x).div(width2);
            let t = dot(&d, &first.y).div(width2);
            let lever = norm_up([s.upper(), t.upper(), 0.0]);
            let rails = up_add(up_mul(up_add(1.0, lever), moved[0]), up_mul(lever, shift_b));
            // Divide the tensor by its least weight, factored so the
            // product of two small weights cannot underflow.
            let weight = pole.weight / min_u;
            let last = rows.len() - 1;
            for (i, ((row, _), w)) in rows.iter().zip(wa).enumerate() {
                let p: Free3 = core::array::from_fn(|c| {
                    row.origin[c].add(row.x[c].mul(s)).add(row.y[c].mul(t))
                });
                let far = reach(&p);
                let point = Point::new(p[0].v, p[1].v, p[2].v);
                // Storing the pole as `p ω` rounds it by `u |p ω|`, which
                // moves its point by `u |p|`.
                let stored = norm_up(p.map(|c| rounded(c.v)));
                drift = drift.max(stored);
                if i == 0 || i == last {
                    // The stored pole's offset from its cap plane, read
                    // against a normal unit to within 4 ulps.
                    let off = bounded_dot(point, caps[usize::from(i != 0)], normal);
                    let off = up_add(upper(off), stored);
                    off_caps = off_caps.max(up_mul(off, 1.0 + 8.0 * f64::EPSILON));
                }
                poles.push((point, up_sum(&[far, stored, rails, knots]), rational, drawn));
                net.push(Weighted::new(point, weight * (w.weight / min_v), tol)?);
            }
        }
        nets.push((edge, net));
    }
    roundoff(poles.iter().map(|p| p.0), tol)?;
    // Three roundings make each stored weight from the input's, each
    // relative `u`, so with the input's own relative error `ρ_in` the
    // stored weights are within `ρ = ρ_in + 4 u (1 + ρ_in)` of the exact
    // ones. The reach from the first pole is read from the poles as
    // computed, each within `drift` of the one stored.
    let origin = poles[0].0;
    let span = poles.iter().fold(0.0_f64, |m, p| {
        let d = (p.0 - origin).to_array();
        m.max(norm_up(d.map(|c| up_mul(c.abs(), 1.0 + f64::EPSILON))))
    });
    let span = up_add(span, up_mul(2.0, drift));
    let reweights = |drawn: f64| {
        let rho = up_add(drawn, up_mul(4.0 * UNIT, up_add(1.0, drawn)));
        let room = (1.0 - rho).next_down();
        if room > 0.0 {
            up_div(up_mul(up_mul(2.0, rho), span), room)
        } else {
            f64::INFINITY
        }
    };
    let mut worst = 0.0_f64;
    for &(_, far, rational, drawn) in &poles {
        let total = if rational {
            up_add(far, reweights(drawn))
        } else {
            far
        };
        if !is_within(up_add(total, off_caps), tol) {
            return Ok(None);
        }
        worst = worst.max(up_add(total, off_caps) / tol.confusion());
    }
    let mut out = Vec::with_capacity(nets.len());
    for (edge, net) in nets {
        let count = edge.curve.control_points().len();
        out.push(BSplineSurface::rational(
            edge.curve.knots().clone(),
            a.knots().clone(),
            ControlGrid::new(net, count, rows.len())?,
        )?);
    }
    Ok(Some((
        Walls {
            surfaces: out,
            caps,
        },
        worst,
    )))
}

/// `max |x_i| / |x_0|` over the rows' chords, rounded up, or infinity.
fn stretch(rows: &[(Row, Free)]) -> f64 {
    let size = |x: &Free3| norm_up(x.map(|c| c.v.abs()));
    let first = &rows[0].0.x;
    let low = ((size(first) * (1.0 - 4.0 * f64::EPSILON)).next_down() - reach(first)).next_down();
    if low.is_nan() || low <= 0.0 {
        return f64::INFINITY;
    }
    let high = rows
        .iter()
        .map(|(row, _)| up_add(size(&row.x), reach(&row.x)))
        .fold(0.0, f64::max);
    let ratio = up_div(high, low);
    if ratio.is_nan() { f64::INFINITY } else { ratio }
}
