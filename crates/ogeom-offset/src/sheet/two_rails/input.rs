//! The two-rail inputs, each read as a unit-domain B-spline with bounds on
//! how far its stored poles and knots lie from its exact input.
//!
//! A B-spline edge's exact input is its curve as the model stores it, with
//! each coordinate read as rounded from a real: trimmed to the edge's
//! range, placed by the edge's composed transform, reversed with the edge,
//! scaled by its first stored weight and restated over `[0, 1]`, all in
//! exact arithmetic. Any other edge, a reversed trim of a B-spline
//! included, enters as the B-spline form `to_bspline_over` computes, and a
//! placement as the transform the edge is placed by: neither the rounding
//! of that conversion nor of composing a datum chain is part of the bound.
//! Every step here works on homogeneous coordinates in [`Bounded`]
//! arithmetic, so the bounds carry each rounding.

use super::*;

/// The smallest subnormal, `2^-1074`.
const TINY: f64 = f64::from_bits(1);

/// A curve as the two-rail walls take it.
pub(super) struct Read {
    pub(super) curve: BSplineCurve,
    /// Per pole, bounds on the stored `scaled` coordinates and weight
    /// against the exact input's homogeneous pole.
    pub(super) poles: Vec<[f64; 4]>,
    /// Per knot, a bound on how far it lies from its exact value: zero
    /// where restating it over `[0, 1]` was exact.
    pub(super) knots: Vec<f64>,
}

/// A stored coordinate, read as rounded from the real it stands for.
fn stored(v: f64) -> Bounded {
    Bounded::within(v, ((v.abs() * UNIT).next_up() + TINY).next_up())
}

fn net(curve: &BSplineCurve) -> Grid {
    curve
        .control_points()
        .iter()
        .map(|w| {
            let s = w.scaled.to_array();
            vec![[
                stored(s[0]),
                stored(s[1]),
                stored(s[2]),
                Bounded::exact(w.weight),
            ]]
        })
        .collect()
}

/// Read the curve of `edge` with its bounds.
pub(super) fn read(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<Read> {
    let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
        ogeom_bail!(Construction, "an edge holds no data");
    };
    let Some(EdgeRepr::Curve3d {
        curve,
        location,
        range,
    }) = data.curve3d()
    else {
        ogeom_bail!(Construction, "an edge has no curve");
    };
    let Some(mut curve) = model.geometry().curve(*curve) else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };
    // A forward trim is its basis over the same range.
    while let Curve::Trimmed(t) = curve {
        if t.is_reversed() {
            break;
        }
        curve = t.basis();
    }
    let (mut knots, mut grid, degree) = match curve {
        Curve::BSpline(s) => trimmed(s, *range)?,
        other => {
            let c = other.to_bspline_over(*range, tol)?;
            (c.knots().knots().to_vec(), net(&c), c.degree())
        }
    };
    let local = location.composed(model.datums())?;
    let occurrence = edge.transform(model.datums())?;
    if local.kind() != TransformKind::Identity || occurrence.kind() != TransformKind::Identity {
        grid = placed(&grid, &(occurrence * local));
    }
    let reversed = edge.orientation() == Orientation::Reversed;
    if reversed {
        grid.reverse();
    }
    let first = grid[0][0][3].v;
    if first != 1.0 {
        // Any common factor leaves the exact curve where it is, so divide
        // by the stored first weight as an exact real.
        let by = Bounded::exact(first);
        for row in &mut grid {
            row[0] = row[0].map(|x| x.div(by));
        }
    }
    let raw = KnotVector::new(knots.clone(), degree)?;
    let (a, b) = raw.domain();
    let oriented = if reversed { raw.reversed() } else { raw };
    let unit = oriented.reparameterized(0.0, 1.0)?;
    if reversed {
        knots.reverse();
    }
    let mut errors = Vec::with_capacity(knots.len());
    for (&k, &q) in knots.iter().zip(unit.knots()) {
        // The domain's ends map to 0 and 1 exactly.
        let error = if k == a || k == b {
            0.0
        } else if reversed {
            mapped_error(q, k, b, a, b)
        } else {
            mapped_error(q, a, k, a, b)
        };
        errors.push(error);
    }
    // Distinct knots that round to one leave the exact spans unmatched.
    for (w, s) in knots.windows(2).zip(unit.knots().windows(2)) {
        if w[0] != w[1] && s[0] == s[1] {
            ogeom_bail!(
                Construction,
                "two distinct knots of a two-rail curve round to one"
            );
        }
    }
    let mut poles = Vec::with_capacity(grid.len());
    let mut control = Vec::with_capacity(grid.len());
    for row in &grid {
        let h = row[0];
        let bounds = h.map(Bounded::bound);
        if !bounds.iter().all(|e| e.is_finite()) || h[3].v.is_nan() || h[3].v <= 0.0 {
            ogeom_bail!(
                Construction,
                "a two-rail curve loses its exact input to rounding"
            );
        }
        poles.push(bounds);
        control.push(Weighted {
            scaled: Point::new(h[0].v, h[1].v, h[2].v),
            weight: h[3].v,
        });
    }
    Ok(Read {
        curve: BSplineCurve::rational(unit, control)?,
        poles,
        knots: errors,
    })
}

/// `x - y` when the float subtraction is exact (its two-sum error is zero).
fn exactly(x: f64, y: f64) -> Option<f64> {
    let s = x - y;
    let back = s - x;
    let error = (x - (s - back)) + (-y - back);
    (s.is_finite() && error == 0.0).then_some(s)
}

/// A bound on how far the stored knot `q` lies from `(to - from) / (b - a)`.
fn mapped_error(q: f64, from: f64, to: f64, a: f64, b: f64) -> f64 {
    if let (Some(n), Some(d)) = (exactly(to, from), exactly(b, a)) {
        // `q d = n` in exact arithmetic when the product rounds to `n`
        // with a zero fused remainder.
        let product = q * d;
        if product == n && q.mul_add(d, -product) == 0.0 {
            return 0.0;
        }
    }
    let exact = Bounded::exact(to)
        .sub(Bounded::exact(from))
        .div(Bounded::exact(b).sub(Bounded::exact(a)));
    let error = ((q - exact.v).abs().next_up() + exact.bound()).next_up();
    if error.is_nan() { f64::INFINITY } else { error }
}

/// The poles of a B-spline restricted to the part of `range` it spans, by
/// inserting each end until it splits the net. Returns the knots, the net
/// and the degree.
fn trimmed(curve: &BSplineCurve, range: (f64, f64)) -> OgeomResult<(Vec<f64>, Grid, usize)> {
    let p = curve.degree();
    let (a, b) = curve.knots().domain();
    let (lo, hi) = (range.0.max(a), range.1.min(b));
    if lo.is_nan() || hi.is_nan() || lo >= hi {
        ogeom_bail!(Construction, "cannot convert an empty range [{lo}, {hi}]");
    }
    let mut u = curve.knots().knots().to_vec();
    let mut grid = net(curve);
    // With `t` at least `p` deep from index `f`, `m` copies, the curve
    // before `t` has the first `f` poles, the one after starts at pole
    // `f + m - p - 1`.
    let split = |u: &mut Vec<f64>, grid: &mut Grid, t: f64| {
        while u.iter().filter(|&&x| x == t).count() < p {
            bounded::insert(u, p, grid, t);
        }
        let f = u.partition_point(|&x| x < t);
        let m = u.iter().filter(|&&x| x == t).count();
        (f, m)
    };
    if hi < b {
        let (f, _) = split(&mut u, &mut grid, hi);
        u.truncate(f);
        u.extend(core::iter::repeat_n(hi, p + 1));
        grid.truncate(f);
    }
    if lo > a {
        let (f, m) = split(&mut u, &mut grid, lo);
        let mut kept = vec![lo; p + 1];
        kept.extend_from_slice(&u[f + m..]);
        u = kept;
        grid.drain(..f + m - p - 1);
    }
    Ok((u, grid, p))
}

/// A net carried by the affine map `motion` applies: on homogeneous
/// coordinates, `S -> M S + t w`. The columns of `M` are read back from
/// the transform. They are exact but for a compound one, which rounds
/// each once from its linear part times its scale.
fn placed(grid: &Grid, motion: &Transform) -> Grid {
    let half = motion.kind() == TransformKind::Compound;
    let columns = [Vector::X, Vector::Y, Vector::Z].map(|axis| {
        motion.apply_vector(axis).to_array().map(
            |c| {
                if half { stored(c) } else { Bounded::exact(c) }
            },
        )
    });
    let shift = motion.apply(Point::ORIGIN).to_array().map(Bounded::exact);
    grid.iter()
        .map(|row| {
            let h = row[0];
            let moved: [Bounded; 3] = core::array::from_fn(|r| {
                (0..3).fold(shift[r].mul(h[3]), |sum, i| {
                    sum.add(columns[i][r].mul(h[i]))
                })
            });
            vec![[moved[0], moved[1], moved[2], h[3]]]
        })
        .collect()
}

/// The exact input's net enclosed about the stored one, measured from the
/// curve's first stored point.
fn enclosure(read: &Read, origin: [f64; 3]) -> Grid {
    read.curve
        .control_points()
        .iter()
        .zip(&read.poles)
        .map(|(w, e)| {
            let s = w.scaled.to_array();
            let weight = Bounded::within(w.weight, e[3]);
            let [x, y, z] = core::array::from_fn(|c| {
                Bounded::within(s[c], e[c]).sub(weight.mul(Bounded::exact(origin[c])))
            });
            vec![[x, y, z, weight]]
        })
        .collect()
}

fn exact_knots(read: &Read) -> Vec<Bounded> {
    read.curve
        .knots()
        .knots()
        .iter()
        .zip(&read.knots)
        .map(|(&k, &e)| Bounded::within(k, e))
        .collect()
}

/// How far the stored knots move the exact poles' curve, read over
/// matching spans (each stored span against the exact span it stands
/// for), or infinity. Zero where every knot is exact.
pub(super) fn knot_gap(read: &Read) -> f64 {
    if read.knots.iter().all(|&e| e == 0.0) {
        return 0.0;
    }
    let origin = read.curve.control_points()[0].point().to_array();
    let net = enclosure(read, origin);
    let knots = read.curve.knots();
    let ours = bounded::pieces(knots, net.clone(), &bounded::breaks(knots, knots));
    let theirs = bounded::pieces_within(knots, &exact_knots(read), net);
    ours.into_iter()
        .zip(theirs)
        .map(|(a, (b, _))| bounded::apart(a, b))
        .fold(0.0, f64::max)
}

/// How far the stored curve lies from its exact input at any one
/// parameter, or infinity. Over matching spans the two are within the
/// nets' distance. A stored parameter `s` matches the exact `ψ(s)`, the
/// piecewise linear map from stored to exact knots, and `|ψ(s) - s|` is
/// at most the largest knot error, so the exact curve moves by at most
/// its speed times that error between `ψ(s)` and `s`.
pub(super) fn deviation(read: &Read) -> f64 {
    let origin = read.curve.control_points()[0].point().to_array();
    let floats: Grid = read
        .curve
        .control_points()
        .iter()
        .map(|w| {
            let weight = Bounded::exact(w.weight);
            let s = w.scaled.to_array();
            let [x, y, z] = core::array::from_fn(|c| {
                Bounded::exact(s[c]).sub(weight.mul(Bounded::exact(origin[c])))
            });
            vec![[x, y, z, weight]]
        })
        .collect();
    let knots = read.curve.knots();
    let ours = bounded::pieces(knots, floats, &bounded::breaks(knots, knots));
    let theirs = bounded::pieces_within(knots, &exact_knots(read), enclosure(read, origin));
    let shift = read.knots.iter().copied().fold(0.0, f64::max);
    let mut worst = 0.0_f64;
    let mut fastest = 0.0_f64;
    for (a, (b, span)) in ours.into_iter().zip(theirs) {
        if shift > 0.0 {
            fastest = fastest.max(bounded::speed(&b, span));
        }
        worst = worst.max(bounded::apart(a, b));
    }
    let far = (worst + (fastest * shift).next_up()).next_up();
    if far.is_nan() { f64::INFINITY } else { far }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "test code")]

    use super::*;
    use num_rational::BigRational;
    use ogeom_math::Axis;
    use ogeom_topo::Location;

    const T: Tolerances = Tolerances::millimetres();

    fn q(x: f64) -> BigRational {
        BigRational::from_float(x).unwrap()
    }

    /// Boehm's insertion of `t`, not yet a knot, in exact arithmetic.
    fn insert(u: &mut Vec<f64>, p: usize, net: &mut Vec<[BigRational; 4]>, t: f64) {
        let k = u.partition_point(|&x| x <= t) - 1;
        let mut out = Vec::with_capacity(net.len() + 1);
        for i in 0..=net.len() {
            if i + p <= k {
                out.push(net[i].clone());
            } else if i > k {
                out.push(net[i - 1].clone());
            } else {
                let a = (q(t) - q(u[i])) / (q(u[i + p]) - q(u[i]));
                let b = q(1.0) - a.clone();
                out.push(core::array::from_fn(|c| {
                    net[i][c].clone() * a.clone() + net[i - 1][c].clone() * b.clone()
                }));
            }
        }
        u.insert(k + 1, t);
        *net = out;
    }

    fn within(x: f64, exact: &BigRational, bound: f64) -> bool {
        let off = q(x) - exact.clone();
        -q(bound) <= off && off <= q(bound)
    }

    #[test]
    fn a_trimmed_placed_reversed_edge_is_bounded_against_its_exact_input() {
        let knots = vec![0., 0., 0., 0.9, 2.1, 3., 3., 3.];
        let poles = [
            (123.456, -78.9, 0.1, 1.7),
            (-3.3e3, 41.25, 7.1, 0.6),
            (0.37, 1e4 / 3., -2.2, 2.3),
            (88.8, -0.001, 13.0, 1.1),
            (-1.0 / 7.0, 600.5, 2.0 / 3.0, 0.9),
        ];
        let control = poles
            .map(|(x, y, z, w)| Weighted::new(Point::new(x, y, z), w, T).unwrap())
            .to_vec();
        let spline =
            BSplineCurve::rational(KnotVector::new(knots.clone(), 2).unwrap(), control).unwrap();
        let range = (0.4, 2.7);
        let mut model = Model::new();
        let edge = ogeom_algo::make_edge(&mut model, spline.clone().into(), range, T)
            .unwrap()
            .shape;
        let axis = Axis::new(
            Point::new(5.0, -2.0, 1.5),
            Direction::new(Vector::new(1.0, 2.0, -0.5), T).unwrap(),
        );
        let rotation = Transform::rotation(axis, 0.7);
        let motion = rotation * Transform::scaling(Point::new(1.0, 1.0, 3.0), 1.3, T).unwrap();
        assert_eq!(motion.kind(), TransformKind::Compound);
        let datum = model.add_datum(motion);
        let edge = edge.moved(&Location::of(datum)).reversed();
        let read = read(&model, &edge, T).unwrap();

        // The exact input: the stored poles as exact reals, trimmed by
        // exact insertion, placed by the rotation's columns times its scale.
        let mut u = knots;
        let mut net: Vec<[BigRational; 4]> = spline
            .control_points()
            .iter()
            .map(|w| {
                let s = w.scaled.to_array();
                [q(s[0]), q(s[1]), q(s[2]), q(w.weight)]
            })
            .collect();
        for _ in 0..2 {
            insert(&mut u, 2, &mut net, range.1);
        }
        let f = u.partition_point(|&x| x < range.1);
        u.truncate(f);
        u.extend([range.1; 3]);
        net.truncate(f);
        for _ in 0..2 {
            insert(&mut u, 2, &mut net, range.0);
        }
        let f = u.partition_point(|&x| x < range.0);
        let mut kept = vec![range.0; 3];
        kept.extend_from_slice(&u[f + 2..]);
        let u = kept;
        net.drain(..f - 1);
        let columns =
            [Vector::X, Vector::Y, Vector::Z].map(|a| rotation.apply_vector(a).to_array().map(q));
        let shift = motion.apply(Point::ORIGIN).to_array().map(q);
        let mut net: Vec<[BigRational; 4]> = net
            .iter()
            .map(|h| {
                let moved: [BigRational; 3] = core::array::from_fn(|r| {
                    (0..3).fold(shift[r].clone() * h[3].clone(), |s, i| {
                        s + columns[i][r].clone() * q(1.3) * h[i].clone()
                    })
                });
                let [x, y, z] = moved;
                [x, y, z, h[3].clone()]
            })
            .collect();
        net.reverse();
        // The reader divides by its own first weight, an exact real.
        let (_, mut grid, _) = trimmed(&spline, range).unwrap();
        grid = placed(&grid, &motion);
        let first = grid[grid.len() - 1][0][3].v;
        assert_ne!(first, 1.0);
        let cp = read.curve.control_points();
        assert_eq!(cp.len(), net.len());
        for ((w, e), h) in cp.iter().zip(&read.poles).zip(&net) {
            let s = w.scaled.to_array();
            for c in 0..3 {
                assert!(within(s[c], &(h[c].clone() / q(first)), e[c]), "{w:?} {c}");
            }
            assert!(within(w.weight, &(h[3].clone() / q(first)), e[3]), "{w:?}");
        }
        // Reversed and restated over [0, 1]: `(hi - k) / (hi - lo)`.
        let stored = read.curve.knots().knots();
        assert_eq!(stored.len(), u.len());
        let width = q(range.1) - q(range.0);
        for ((&k, &e), &raw) in stored.iter().zip(&read.knots).zip(u.iter().rev()) {
            assert!(
                within(k, &((q(range.1) - q(raw)) / width.clone()), e),
                "{k}"
            );
        }
        assert!(read.knots.iter().any(|&e| e > 0.0), "no knot rounded");
        // Both bounds stay near the coordinates' rounding: rounded knots
        // do not refuse a part at this scale.
        let (gap, off) = (knot_gap(&read), deviation(&read));
        assert!(
            gap > 0.0 && gap < 1e-9 && off > 0.0 && off < 1e-9,
            "{gap} {off}"
        );
    }
}
