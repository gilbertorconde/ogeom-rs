//! The seed patches the points are parameterised over, and the points each
//! patch takes.

use super::*;

/// The seed patches the points are parameterised over.
pub(super) struct Seeds {
    surfaces: Vec<SurfaceGeometry>,
    searches: Vec<SurfaceSeeds>,
    /// The box of each seed's net, which holds the patch.
    boxes: Vec<(Point, Point)>,
    /// The bounds of each seed's strips' shares along `u` and `v`.
    bounds: Vec<[Vec<f64>; 2]>,
}

/// The points each patch takes and where on it.
#[derive(Clone)]
pub(super) struct Taken {
    pub(super) patch: Vec<usize>,
    pub(super) point: Vec<Point>,
    pub(super) at: Vec<(f64, f64)>,
    /// Each patch's points, by index.
    pub(super) of_patch: Vec<Vec<usize>>,
    pub(super) outside: usize,
}

impl Seeds {
    #[allow(clippy::too_many_lines, reason = "the seed curves, then the patches")]
    #[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
    pub(super) fn new(
        topo: &Topology,
        patches: &[ChainedPatch],
        drawn: &[Vec<Point>],
        corners: &[Point],
        weights: &[f64],
        options: &NetworkOptions,
        params: &[Option<Vec<f64>>],
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        // Each curve's chord parameters over the unit interval, or the
        // parameters a held curve is drawn at.
        let chords: Vec<Vec<f64>> = drawn
            .iter()
            .zip(params)
            .map(|(d, given)| {
                if let Some(given) = given {
                    return given.clone();
                }
                let mut at = vec![0.0];
                for w in d.windows(2) {
                    at.push(at[at.len() - 1] + w[0].distance(w[1]));
                }
                let total = at[at.len() - 1];
                at.iter()
                    .map(|t| if total > 0.0 { t / total } else { 0.0 })
                    .collect()
            })
            .collect();
        let along = |c: usize, t: f64| -> Point {
            let (d, at) = (&drawn[c], &chords[c]);
            let k = at.partition_point(|x| *x <= t).clamp(1, d.len() - 1);
            let (a, b) = (at[k - 1], at[k]);
            let f = if b > a {
                ((t - a) / (b - a)).clamp(0.0, 1.0)
            } else {
                0.0
            };
            d[k - 1] + (d[k] - d[k - 1]) * f
        };
        let poles_of = |c: usize, knots: &KnotVector| -> Vec<Point> {
            let mut poles: Vec<Point> = greville(knots).iter().map(|&t| along(c, t)).collect();
            let (a, b) = topo.curve_ends[c];
            let n = poles.len();
            poles[0] = corners[a];
            poles[n - 1] = corners[b];
            poles
        };
        // Each strip's spans: doubled until every curve crossing it passes
        // within the tolerance of its points.
        let mut spans = vec![options.spans; topo.strips];
        let mut settled = vec![false; drawn.len()];
        loop {
            let mut raise = vec![false; topo.strips];
            for c in 0..drawn.len() {
                if settled[c] {
                    continue;
                }
                let (knots, _) = run_knots(&topo.curve_strip[c], &[], &spans, weights, &[])?;
                let curve = ogeom_geom::BSplineCurve::new(knots.clone(), poles_of(c, &knots), tol)?;
                let mut within = true;
                for (p, &t) in drawn[c].iter().zip(&chords[c]) {
                    use ogeom_geom::Curve3d as _;
                    if curve.point_at(t, tol)?.distance(*p) > options.tolerance {
                        within = false;
                    }
                }
                let raised: Vec<usize> = topo.curve_strip[c]
                    .iter()
                    .copied()
                    .filter(|&s| spans[s] < options.most)
                    .collect();
                if within || raised.is_empty() {
                    settled[c] = true;
                }
                if !within {
                    for s in raised {
                        raise[s] = true;
                    }
                }
            }
            if !raise.contains(&true) {
                break;
            }
            for (s, spans) in spans.iter_mut().enumerate() {
                if raise[s] {
                    *spans = (2 * *spans).min(options.most);
                }
            }
            // A curve crossing a raised strip is drawn again.
            for (c, strips) in topo.curve_strip.iter().enumerate() {
                if strips.iter().any(|&s| raise[s]) {
                    settled[c] = false;
                }
            }
        }
        let mut surfaces = Vec::with_capacity(patches.len());
        let mut searches = Vec::with_capacity(patches.len());
        let mut boxes = Vec::with_capacity(patches.len());
        let mut all_bounds = Vec::with_capacity(patches.len());
        for (p, patch) in patches.iter().enumerate() {
            let [su, sv] = &topo.patch_strips[p];
            let (ku, bu) = run_knots(su, &[], &spans, weights, &[])?;
            let (kv, bv) = run_knots(sv, &[], &spans, weights, &[])?;
            let (nu, nv) = (ku.control_point_count(), kv.control_point_count());
            let mut net = vec![Point::ORIGIN; nu * nv];
            for (k, side) in patch.sides.iter().enumerate() {
                let n = if k % 2 == 0 { nu } else { nv };
                let poles = if side.is_empty() {
                    vec![corners[topo.corner_vertex[p][k]]; n]
                } else {
                    let mut poles: Vec<Point> = Vec::with_capacity(n);
                    for piece in side {
                        let (knots, _) =
                            run_knots(&topo.curve_strip[piece.curve], &[], &spans, weights, &[])?;
                        let mut own = poles_of(piece.curve, &knots);
                        if piece.reversed {
                            own.reverse();
                        }
                        // A junction's pole ends one curve and starts the
                        // next.
                        let skip = usize::from(!poles.is_empty());
                        poles.extend(own.into_iter().skip(skip));
                    }
                    poles
                };
                for (w, pole) in poles.into_iter().enumerate() {
                    let ((i, j), _) = side_pole(k, w, (nu, nv));
                    net[i * nv + j] = pole;
                }
            }
            // The bilinearly blended Coons patch of the four sides: on a
            // net whose inner poles stand at the Greville abscissae's blend,
            // linear precision makes it the Coons surface exactly.
            let (xs, ys) = (greville(&ku), greville(&kv));
            let at = |i: usize, j: usize| net[i * nv + j].to_vector();
            let (c00, c10, c11, c01) = (at(0, 0), at(nu - 1, 0), at(nu - 1, nv - 1), at(0, nv - 1));
            let mut filled = net.clone();
            for i in 1..nu - 1 {
                for j in 1..nv - 1 {
                    let (x, y) = (xs[i], ys[j]);
                    let ruled = at(i, 0) * (1.0 - y)
                        + at(i, nv - 1) * y
                        + at(0, j) * (1.0 - x)
                        + at(nu - 1, j) * x;
                    let bilinear = c00 * ((1.0 - x) * (1.0 - y))
                        + c10 * (x * (1.0 - y))
                        + c11 * (x * y)
                        + c01 * ((1.0 - x) * y);
                    filled[i * nv + j] = Point::ORIGIN + (ruled - bilinear);
                }
            }
            boxes.push(net_box(&filled));
            let grid = ControlGrid::new(filled, nu, nv)?;
            let surface = SurfaceGeometry::BSpline(BSplineSurface::new(ku, kv, &grid, tol)?);
            // A B-spline patch seeds its projections by its span boxes; the
            // sample count is for surfaces without them.
            searches.push(SurfaceSeeds::over(&surface, 0, tol)?);
            surfaces.push(surface);
            all_bounds.push([bu, bv]);
        }
        Ok(Self {
            surfaces,
            searches,
            boxes,
            bounds: all_bounds,
        })
    }

    /// Give each point to the seed nearest it, at the parameters of its
    /// nearest point there; a point whose nearest point on a seed lies on a
    /// side no other patch shares is past that seed.
    pub(super) fn take(
        &self,
        topo: &Topology,
        patches: &[ChainedPatch],
        cloud: &[Point],
        tol: Tolerances,
    ) -> OgeomResult<Taken> {
        // Whether each curve of each side is on the network's border, and
        // the strips each crosses.
        let border: Vec<[(Vec<bool>, Vec<usize>); 4]> = (0..patches.len())
            .map(|p| {
                core::array::from_fn(|k| {
                    (
                        patches[p].sides[k]
                            .iter()
                            .map(|s| topo.users[s.curve].len() < 2)
                            .collect(),
                        side_parts(topo, patches, (p, k)),
                    )
                })
            })
            .collect();
        let past = |p: usize, (u, v): (f64, f64)| {
            let free = |k: usize, x: f64| {
                let (sides, parts) = &border[p][k];
                let i = piece_at(k, x, parts, &self.bounds[p][k % 2]);
                sides.get(i).copied().unwrap_or(false)
            };
            (v <= 0.0 && free(0, u))
                || (u >= 1.0 && free(1, v))
                || (v >= 1.0 && free(2, u))
                || (u <= 0.0 && free(3, v))
        };
        let starts: Vec<usize> = (0..cloud.len()).step_by(POINT_BATCH).collect();
        let found = ogeom_core::parallel::map_ordered(&starts, |_, &start| {
            let mut out = Vec::new();
            let mut order: Vec<(f64, usize)> = Vec::with_capacity(self.surfaces.len());
            for &q in &cloud[start..(start + POINT_BATCH).min(cloud.len())] {
                order.clear();
                order.extend(
                    self.boxes
                        .iter()
                        .enumerate()
                        .map(|(p, b)| (box_distance(*b, q), p)),
                );
                order.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
                let mut best: Option<(usize, (f64, f64), f64)> = None;
                for &(reach, p) in &order {
                    if best.is_some_and(|b| reach > b.2) {
                        break;
                    }
                    let foot = self.searches[p].project(&self.surfaces[p], q, tol)?;
                    if best.is_none_or(|b| foot.distance < b.2) {
                        best = Some((p, foot.parameters, foot.distance));
                    }
                }
                out.push(best.filter(|b| !past(b.0, b.1)).map(|(p, at, _)| (p, at)));
            }
            Ok::<_, ogeom_core::OgeomError>(out)
        });
        let mut taken = Taken {
            patch: Vec::new(),
            point: Vec::new(),
            at: Vec::new(),
            of_patch: vec![Vec::new(); patches.len()],
            outside: 0,
        };
        let mut i = 0;
        for batch in found {
            for found in batch? {
                match found {
                    Some((p, at)) => {
                        taken.of_patch[p].push(taken.patch.len());
                        taken.patch.push(p);
                        taken.point.push(cloud[i]);
                        taken.at.push(at);
                    }
                    None => taken.outside += 1,
                }
                i += 1;
            }
        }
        Ok(taken)
    }
}

/// The box of a net's poles.
fn net_box(net: &[Point]) -> (Point, Point) {
    let mut lo = net[0];
    let mut hi = net[0];
    for p in net {
        lo = Point::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    (lo, hi)
}

/// The distance from a point to a box, nought inside it.
fn box_distance((lo, hi): (Point, Point), p: Point) -> f64 {
    let gap = |x: f64, a: f64, b: f64| (a - x).max(0.0).max(x - b);
    let (dx, dy, dz) = (
        gap(p.x, lo.x, hi.x),
        gap(p.y, lo.y, hi.y),
        gap(p.z, lo.z, hi.z),
    );
    dz.mul_add(dz, dx.mul_add(dx, dy * dy)).sqrt()
}
