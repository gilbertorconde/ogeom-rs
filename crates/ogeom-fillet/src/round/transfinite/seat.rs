//! A finite carrier ending at a wall. Past the wall the carrier faces
//! down, so only strictly positive material above it can close the round.
use super::*;

#[derive(Clone, Copy)]
pub(crate) struct Wall {
    pub origin: Point,
    pub carrier: Vector,
    pub normal: Vector,
    pub distance: f64,
    /// Unit change in carrier height keeping both other face distances fixed.
    pub dual: Vector,
    pub radius: f64,
}

impl Wall {
    // Dot products of local offsets, after interpolation and placement.
    // Do not accept a negative layer merely because it is below confusion.
    pub(crate) fn roundoff(self) -> f64 {
        256. * f64::EPSILON * self.radius
    }

    /// Each nonempty knot rectangle is bounded by the convex hull of
    /// exactly the poles active there. A rectangle wholly behind the wall
    /// is on the original seat, even if its continuation would be too low.
    fn spans(
        self,
        s: &BSplineSurface,
        origin: Point,
        tol: Tolerances,
        mut visit: impl FnMut(usize, usize) -> bool,
    ) -> bool {
        let (u, v) = (s.u_knots(), s.v_knots());
        let (du, dv) = (u.degree(), v.degree());
        let grid = s.grid();
        let count = grid.v_count();
        let poles = grid.points();
        for i in du..grid.u_count() {
            if u.knots()[i] == u.knots()[i + 1] {
                continue;
            }
            for j in dv..count {
                if v.knots()[j] == v.knots()[j + 1] {
                    continue;
                }
                let reaches = (i - du..=i).any(|a| {
                    (j - dv..=j).any(|b| {
                        self.normal.dot(poles[a * count + b].point() - origin)
                            >= self.distance - tol.confusion()
                    })
                });
                if reaches && !visit(i, j) {
                    return false;
                }
            }
        }
        true
    }

    /// On the actual placed net, one strictly positive coefficient per
    /// active span excludes a coplanar sheet. Positive weights make every
    /// such coefficient contribute throughout the open span.
    pub(crate) fn above(self, s: &BSplineSurface, tol: Tolerances) -> bool {
        let grid = s.grid();
        let eps = self.roundoff();
        self.spans(s, self.origin, tol, |i, j| {
            let mut positive = false;
            for a in i - s.u_knots().degree()..=i {
                for b in j - s.v_knots().degree()..=j {
                    let q = grid.points()[a * grid.v_count() + b].point();
                    let g = self.carrier.dot(q - self.origin);
                    if !g.is_finite() || g < -eps {
                        return false;
                    }
                    positive |= g > eps;
                }
            }
            positive
        })
    }

    /// The split straight side lies at v=0. Keep it and its first
    /// derivative in the carrier plane. Neither spoke nor the common pole
    /// may move. Refuse if the correction would reach the opposite end.
    pub(super) fn lift(self, s: BSplineSurface, tol: Tolerances) -> OgeomResult<BSplineSurface> {
        let grid = s.grid();
        let (nu, nv) = (grid.u_count(), grid.v_count());
        let mut active = vec![false; nu * nv];
        self.spans(&s, Point::ORIGIN, tol, |i, j| {
            for a in i - s.u_knots().degree()..=i {
                active[a * nv + j - s.v_knots().degree()..=a * nv + j].fill(true);
            }
            true
        });
        let mut poles = grid.points().to_vec();
        let eps = self.roundoff();
        for (index, pole) in poles.iter_mut().enumerate() {
            if !active[index] {
                continue;
            }
            let (i, j) = (index / nv, index % nv);
            let p = pole.point();
            let g = self.carrier.dot(p.to_vector());
            if i == 0 || i + 1 == nu {
                if j < 2 && g.abs() > eps {
                    ogeom_bail!(
                        Construction,
                        "the signed corner spoke leaves the carrier tangent"
                    );
                }
                continue;
            }
            if j + 2 >= nv {
                ogeom_bail!(
                    Construction,
                    "the signed round wall reaches the sector centre"
                );
            }
            // Leave several rounding intervals between the lifted interior
            // and the two rows fixing the tangent after world placement.
            let change = if j < 2 {
                -g
            } else if g <= eps {
                32. * eps - g
            } else {
                continue;
            };
            let step = self.dual * change;
            if step.magnitude() > tol.confusion() {
                ogeom_bail!(
                    Construction,
                    "the signed corner cannot clear the wall within tolerance"
                );
            }
            *pole = ogeom_math::Weighted::new(p + step, pole.weight, tol)?;
        }
        BSplineSurface::rational(
            s.u_knots().clone(),
            s.v_knots().clone(),
            ControlGrid::new(poles, nu, nv)?,
        )
    }
}
