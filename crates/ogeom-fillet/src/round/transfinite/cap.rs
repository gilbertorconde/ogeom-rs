//! A plane clipping the first corner of a signed opening. Only the two
//! sectors beside that corner may cross, each on a single monotone arc.

use super::*;
use ogeom_geom::fit::{fit_curve_2d_sampled, fit_curve_sampled};

pub(crate) struct Cap {
    pub at: Point,
    pub normal: Vector,
    pub vertex: Point,
    pub wedge: [Vector; 2],
    pub out: Vector,
    /// In cap order: from the first strip to the spoke, then to the last strip.
    pub trace: Vec<Shape>,
}

impl Cap {
    fn height(&self, p: Point) -> f64 {
        (p - self.at).dot(self.normal)
    }

    pub(super) fn prepare(&self, surfaces: &[BSplineSurface], tol: Tolerances) -> OgeomResult<f64> {
        let spans = extraction(surfaces[0].u_knots());
        for (k, s) in surfaces.iter().enumerate() {
            let corner = if k == 0 {
                Some(true)
            } else if k + 1 == surfaces.len() {
                Some(false)
            } else {
                None
            };
            self.check_cells(s, &spans, corner, tol)?;
        }
        let s = &surfaces[0];
        if self.height(s.point_at(0.0, 0.0, tol)?) <= tol.confusion()
            || self.height(s.point_at(0.0, 1.0, tol)?) >= -tol.confusion()
        {
            ogeom_bail!(
                Construction,
                "the common cap does not cross the corner spoke"
            );
        }
        let (mut low, mut high) = (0.0, 1.0);
        for _ in 0..52 {
            let v = 0.5 * (low + high);
            if self.height(s.point_at(0.0, v, tol)?) > 0.0 {
                low = v;
            } else {
                high = v;
            }
        }
        Ok(0.5 * (low + high))
    }

    // Over a bicubic span the derivatives are Bernstein polynomials of
    // degrees (2,3) and (3,2). Check their oriented product, not just
    // normals on a grid: a reversal may fit inside the very first span.
    fn check_cells(
        &self,
        s: &BSplineSurface,
        spans: &[Extraction],
        corner: Option<bool>,
        tol: Tolerances,
    ) -> OgeomResult<()> {
        let grid = s.grid();
        for (i, u) in spans.iter().enumerate() {
            for (j, v) in spans.iter().enumerate() {
                let pole =
                    |a: usize, b: usize| grid.points()[(i + a) * grid.v_count() + j + b].point();
                let origin = pole(0, 0);
                let mut p = [[Vector::ZERO; 4]; 4];
                for (a, row) in p.iter_mut().enumerate() {
                    for (b, x) in row.iter_mut().enumerate() {
                        *x = pole(a, b) - origin;
                    }
                    *row = extract(*row, v);
                }
                for b in 0..4 {
                    let col = extract(p.map(|row| row[b]), u);
                    for a in 0..4 {
                        p[a][b] = col[a];
                    }
                    // Both collapsed rows are constant by construction.
                    // Preserve that identity in the change of basis too.
                    if (j == 0 && b == 0 && corner.is_none() && pole(0, 0) == pole(3, 0))
                        || (j + 1 == spans.len() && b == 3)
                    {
                        for row in &mut p {
                            row[b] = col[0];
                        }
                    }
                }
                let h = self.height(origin);
                let heights = p.map(|row| row.map(|x| h + x.dot(self.normal)));
                if heights.iter().flatten().all(|x| *x > 0.0) && corner.is_some() {
                    continue;
                }
                // The patch must stay outside the pierced solid and
                // inside the outer plane, even next to the sharp edge.
                if self.wedge.iter().any(|n| {
                    p.iter()
                        .flatten()
                        .any(|d| (origin - self.vertex + *d).dot(*n) < -tol.confusion())
                }) {
                    ogeom_bail!(
                        Construction,
                        "a capped sector crosses the sharp edge's supports"
                    );
                }
                if heights.iter().flatten().any(|x| *x >= 0.0) {
                    // Strict descent away from the outside corner along
                    // both chart directions rules out a loop or a second
                    // crossing of any ray, including the two boundary rays.
                    let Some(left) = corner else {
                        ogeom_bail!(Construction, "the cap reaches another sector of the corner");
                    };
                    if heights.iter().any(|r| r.windows(2).any(|w| w[1] >= w[0]))
                        || heights.windows(2).any(|r| {
                            (0..4).any(|b| {
                                if left {
                                    r[1][b] >= r[0][b]
                                } else {
                                    r[1][b] <= r[0][b]
                                }
                            })
                        })
                    {
                        ogeom_bail!(
                            Construction,
                            "the cap trace is not monotone across a sector"
                        );
                    }
                }
                if !outward(&p, self.out) {
                    ogeom_bail!(
                        Construction,
                        "a capped sector's orientation is not proved at span ({i}, {j})"
                    );
                }
            }
        }
        Ok(())
    }

    /// Along a line of constant distance difference from the two edges,
    /// height falls through zero just once. Take the 3D trace from its
    /// fitted chart curve, projecting along the normal onto the cap.
    #[allow(
        clippy::too_many_arguments,
        reason = "one sector and its two cut vertices"
    )]
    pub(super) fn edge(
        &self,
        model: &mut Model,
        surface: &BSplineSurface,
        id: ogeom_topo::SurfaceId,
        (tip, u): (&Shape, f64),
        (seam, v): (&Shape, f64),
        left: bool,
        tol: Tolerances,
    ) -> OgeomResult<Shape> {
        use ogeom_geom::Curve2d as _;
        let x = if left { u } else { 1.0 - u };
        // The interpolant misses the analytic edge by its measured gap.
        // Carry that residual to zero at the spoke so both charts close.
        let residual = self.height(surface.point_at(u, 0.0, tol)?);
        let chart = |t: f64| -> OgeomResult<Point2> {
            if t == 0.0 {
                return Ok(Point2::new(u, 0.0));
            }
            if t == 1.0 {
                return Ok(Point2::new(if left { 0.0 } else { 1.0 }, v));
            }
            let d = x * (1.0 - t) - v * t;
            let uv = |b: f64| Point2::new(if left { b + d } else { 1.0 - (b + d) }, b);
            let (mut lo, mut hi) = ((-d).max(0.0), (1.0 - d).min(1.0));
            for _ in 0..40 {
                let mid = (lo + hi) * 0.5;
                let p = uv(mid);
                if self.height(surface.point_at(p.x, p.y, tol)?) > residual * (1.0 - t) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            Ok(uv(0.5 * (lo + hi)))
        };
        // Reserve half a confusion for projection, a quarter for the 3D
        // fit and the rest for end agreement. Check the chart in 3D.
        #[expect(clippy::cast_precision_loss, reason = "seventeen samples")]
        let ts: [f64; 17] = std::array::from_fn(|i| i as f64 / 16.0);
        let chart = fit_curve_2d_sampled(chart, &ts, false, 3, tol.confusion() / 8.0, tol)?;
        let trace = |t| -> OgeomResult<Point> {
            let uv = chart.curve.point_at(t, tol)?;
            let p = surface.point_at(uv.x, uv.y, tol)?;
            if self.height(p).abs() > tol.confusion() * 0.5 {
                ogeom_bail!(Construction, "the sector's trim leaves the common cap");
            }
            Ok(p - self.normal * self.height(p))
        };
        let arc = fit_curve_sampled(trace, &ts, false, 3, tol.confusion() * 0.25, tol)?;
        if !chart.met || !arc.met {
            ogeom_bail!(Construction, "the corner misses its common cap");
        }
        let edge = ogeom_algo::make_edge_between(
            model,
            Curve::BSpline(arc.curve),
            (0.0, 1.0),
            tip,
            seam,
            tol,
        )?
        .shape;
        ogeom_algo::attach_pcurve(
            model,
            &edge,
            chart.curve.into(),
            id,
            Location::identity(),
            (0.0, 1.0),
        )?;
        Ok(edge)
    }
}

// Sector nets are polynomial bicubics with the same simple knots on both
// axes. A span's four Bezier controls follow from endpoint values and slopes.
type Extraction = [[f64; 4]; 4];
fn extraction(knots: &KnotVector) -> Vec<Extraction> {
    let k = knots.knots();
    (3..k.len() - 4)
        .map(|i| {
            let a = knots.basis_derivatives(i, k[i], 1);
            let b = knots.basis_derivatives(i, k[i + 1], 1);
            let h = (k[i + 1] - k[i]) / 3.0;
            std::array::from_fn(|j| {
                [
                    a[0][j],
                    a[0][j] + h * a[1][j],
                    b[0][j] - h * b[1][j],
                    b[0][j],
                ]
            })
        })
        .collect()
}

fn extract(p: [Vector; 4], e: &Extraction) -> [Vector; 4] {
    std::array::from_fn(|i| p[0] * e[0][i] + p[1] * e[1][i] + p[2] * e[2][i] + p[3] * e[3][i])
}

fn outward(p: &[[Vector; 4]; 4], out: Vector) -> bool {
    // Binomial factors of the Bernstein product. The denominator for
    // each coefficient is positive and does not affect its sign.
    let w = [
        [1.0, 3.0, 3.0, 1.0],
        [2.0, 6.0, 6.0, 2.0],
        [1.0, 3.0, 3.0, 1.0],
    ];
    let mut jac = [[0.0; 6]; 6];
    for i in 0..3 {
        for j in 0..4 {
            let du = out.cross(p[i + 1][j] - p[i][j]) * w[i][j];
            for k in 0..4 {
                for l in 0..3 {
                    jac[i + k][j + l] += du.dot(p[k][l + 1] - p[k][l]) * w[l][k];
                }
            }
        }
    }
    jac.iter().flatten().all(|d| *d >= 0.0) && jac[2][2] > 0.0
}
