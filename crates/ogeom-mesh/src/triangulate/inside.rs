//! Whether a chart point lies inside a region's rings, by a ray-crossing count.

use super::*;

/// Whether a point is inside the region the rings bound.
#[cfg(test)]
pub(super) fn inside_region(rings: &[Vec<Point2>], p: Point2) -> bool {
    inside_boundary_with::<Exact>(rings, p)
}

/// Ray-crossing count for one ring, decided by orientation rather than by
/// arithmetic.
///
/// A horizontal ray in `+u`. The half-open `y` comparison counts a vertex lying
/// exactly on the ray once rather than twice or not at all; which side of the
/// edge the point falls on is then an `orient2d` sign.
///
/// Deliberately *not* "solve for where the edge crosses the ray, then compare".
/// That form divides by the edge's `y` extent, which is near zero for a nearly
/// horizontal edge, and subtracts two nearly equal numbers to compare, so for a
/// point close to the boundary it can answer either way. Here there is no
/// division and the comparison is a determinant's sign, which an exact predicate
/// gets right at any separation.
pub(super) fn crosses_odd_times<P: Predicates>(ring: &[Point2], p: Point2) -> bool {
    let mut inside = false;
    let n = ring.len();
    let at = |q: Point2| [q.x, q.y];
    for i in 0..n {
        let (a, b) = (ring[i], ring[(i + 1) % n]);
        if (a.y > p.y) == (b.y > p.y) {
            continue;
        }
        // The edge crosses the ray's line. Whether it crosses the ray *itself*
        // (to the right of `p`) is which side of the directed edge `p` is on,
        // read the right way round for the edge's direction in `y`.
        let side = P::orient2d(at(a), at(b), [p.x, p.y]);
        let rightwards = if b.y > a.y {
            side == ogeom_core::Sign::Positive
        } else {
            side == ogeom_core::Sign::Negative
        };
        if rightwards {
            inside = !inside;
        }
    }
    inside
}

/// The ring edges that can cross a horizontal ray, bucketed by height.
///
/// [`crosses_odd_times`] walks every edge of every ring for each point it is
/// asked about. That is fine for a handful of queries and ruinous for the
/// refinement loop, which asks once per triangle per round while the rings
/// themselves never change: a face with 544 boundary points and 41 000
/// triangles pays a quarter of a billion edge visits, nearly all on edges
/// nowhere near the point.
///
/// An edge can only straddle a ray at height `y` if `y` lies within the edge's
/// own `y` span, so bucketing edges by that span and querying one bucket tests
/// a conservative superset of the edges that could contribute. **The answer is
/// therefore identical**: the same straddle test and the same exact predicate
/// decide each candidate; the index only declines to visit edges that could
/// not have counted.
///
/// Parity is taken over all rings at once, which is what
/// [`inside_boundary_with`] computes as an exclusive-or of per-ring parities:
/// the two agree because the parity of the total crossing count is the sum of
/// the rings' parities.
pub(super) struct RingBands {
    /// Every ring's edges, flattened.
    edges: Vec<(Point2, Point2)>,
    /// Edge indices per band, low `y` first.
    pub(super) bands: Vec<Vec<u32>>,
    pub(super) low: f64,
    high: f64,
    /// Band height. Zero when every point shares one `y`, which leaves a
    /// single band holding everything.
    pub(super) step: f64,
}

impl RingBands {
    /// Index the rings. Cheap enough to build per face and paid back by the
    /// first few hundred queries.
    pub(super) fn over(rings: &[Vec<Point2>]) -> Self {
        let mut edges = Vec::new();
        for ring in rings {
            for i in 0..ring.len() {
                edges.push((ring[i], ring[(i + 1) % ring.len()]));
            }
        }
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for (a, b) in &edges {
            low = low.min(a.y).min(b.y);
            high = high.max(a.y).max(b.y);
        }
        if edges.is_empty() || !low.is_finite() || !high.is_finite() {
            return Self {
                edges,
                bands: Vec::new(),
                low: 0.0,
                high: 0.0,
                step: 0.0,
            };
        }
        // About four edges to a band: enough to keep the per-query walk short
        // without spreading a long edge across a table of mostly empty bands.
        let count = edges.len().div_ceil(4).clamp(1, 4096);
        #[allow(
            clippy::cast_precision_loss,
            reason = "a band count, far below the integers f64 represents exactly"
        )]
        let step = (high - low) / count as f64;
        let mut bands: Vec<Vec<u32>> = vec![Vec::new(); count];
        for (i, (a, b)) in edges.iter().enumerate() {
            let (lo, hi) = (a.y.min(b.y), a.y.max(b.y));
            let first = Self::band_of(lo, low, step, count);
            let last = Self::band_of(hi, low, step, count);
            for band in &mut bands[first..=last] {
                #[allow(
                    clippy::cast_possible_truncation,
                    reason = "an edge index, bounded by the ring lengths"
                )]
                band.push(i as u32);
            }
        }
        Self {
            edges,
            bands,
            low,
            high,
            step,
        }
    }

    /// Which band a height falls in, clamped to the table.
    pub(super) fn band_of(y: f64, low: f64, step: f64, count: usize) -> usize {
        if step <= 0.0 {
            return 0;
        }
        let raw = (y - low) / step;
        if raw <= 0.0 {
            return 0;
        }
        #[allow(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "clamped to the band count on the next line"
        )]
        let index = raw as usize;
        index.min(count - 1)
    }

    /// Whether the point lies inside the region the rings bound.
    pub(super) fn holds(&self, p: Point2) -> bool {
        if self.bands.is_empty() || p.y < self.low || p.y > self.high {
            return false;
        }
        let band = Self::band_of(p.y, self.low, self.step, self.bands.len());
        let at = |q: Point2| [q.x, q.y];
        let mut inside = false;
        for &i in &self.bands[band] {
            let (a, b) = self.edges[i as usize];
            if (a.y > p.y) == (b.y > p.y) {
                continue;
            }
            let side = Exact::orient2d(at(a), at(b), [p.x, p.y]);
            let rightwards = if b.y > a.y {
                side == ogeom_core::Sign::Positive
            } else {
                side == ogeom_core::Sign::Negative
            };
            if rightwards {
                inside = !inside;
            }
        }
        inside
    }
}
