//! Pairs a spline patch's control net proves apart, before they are
//! marched.
//!
//! With positive weights each span of a patch lies in the convex hull of
//! the control points that span depends on. Where every span's hull stands
//! clear of the other surface by more than any distance the marcher could
//! report a meeting across, the two are apart, and the seeding grid the
//! marcher would sample to find that out is not needed.

use ogeom_geom::BSplineSurface;

use super::*;

/// Whether `a` and `b` are proved apart by more than `reach`: two spline
/// patches whose span hulls' boxes meet nowhere, or a spline patch and a
/// cylinder with each span's hull wholly inside or wholly outside the
/// drum. `false` where that is not proved.
pub(super) fn proved_apart(a: &SurfaceGeometry, b: &SurfaceGeometry, reach: f64) -> bool {
    match (a, b) {
        (SurfaceGeometry::BSpline(x), SurfaceGeometry::BSpline(y)) => {
            match (Net::of(x), Net::of(y)) {
                (Some(nx), Some(ny)) => boxes_apart(&nx.boxes(), &ny.boxes(), reach),
                _ => false,
            }
        }
        (SurfaceGeometry::BSpline(s), SurfaceGeometry::Cylinder(c))
        | (SurfaceGeometry::Cylinder(c), SurfaceGeometry::BSpline(s)) => {
            let drum = c.cylinder();
            let frame = drum.frame();
            let Some(net) = Net::of(s) else {
                return false;
            };
            let mut points = Vec::with_capacity(net.per_span());
            net.spans.iter().all(|&span| {
                points.clear();
                points.extend(net.points_of(span));
                clear_of_drum(&points, frame.origin(), frame.z(), drum.radius(), reach)
            })
        }
        _ => false,
    }
}

/// A patch's control points in space, `u`-major as its grid holds them,
/// and its spans, each by the last `u` and `v` control point it depends
/// on.
struct Net {
    points: Vec<Point>,
    v_count: usize,
    degrees: (usize, usize),
    spans: Vec<(usize, usize)>,
}

impl Net {
    /// `None` where a weight is not positive (the convex hull property
    /// does not hold), a point is not finite, or the net is too large to
    /// be worth reading.
    fn of(s: &BSplineSurface) -> Option<Self> {
        let grid = s.grid();
        let (nu, nv) = (grid.u_count(), grid.v_count());
        if nu * nv > 1 << 16 {
            return None;
        }
        let mut points = Vec::with_capacity(nu * nv);
        for i in 0..nu {
            for j in 0..nv {
                let w = grid.get(i, j)?;
                if !(w.weight > 0.0 && w.weight.is_finite()) {
                    return None;
                }
                let p = w.scaled;
                let at = Point::new(p.x / w.weight, p.y / w.weight, p.z / w.weight);
                if !(at.x.is_finite() && at.y.is_finite() && at.z.is_finite()) {
                    return None;
                }
                points.push(at);
            }
        }
        // A span `[k_i, k_i+1)` of the domain `[k_p, k_n]` depends on the
        // control points `i - p ..= i`; an empty one holds nothing.
        let spans = |knots: &ogeom_math::KnotVector, count: usize| -> Vec<usize> {
            let (k, p) = (knots.knots(), knots.degree());
            (p..count).filter(|&i| k[i] < k[i + 1]).collect()
        };
        let (su, sv) = (spans(s.u_knots(), nu), spans(s.v_knots(), nv));
        let spans: Vec<(usize, usize)> = su
            .iter()
            .flat_map(|&i| sv.iter().map(move |&j| (i, j)))
            .collect();
        (!spans.is_empty()).then(|| Self {
            points,
            v_count: nv,
            degrees: (s.u_knots().degree(), s.v_knots().degree()),
            spans,
        })
    }

    fn per_span(&self) -> usize {
        (self.degrees.0 + 1) * (self.degrees.1 + 1)
    }

    /// The control points the span ending at `(su, sv)` depends on.
    fn points_of(&self, (su, sv): (usize, usize)) -> impl Iterator<Item = Point> + '_ {
        let (pu, pv) = self.degrees;
        (su - pu..=su)
            .flat_map(move |i| (sv - pv..=sv).map(move |j| self.points[i * self.v_count + j]))
    }

    /// Each span's box of the control points it depends on.
    fn boxes(&self) -> Vec<SpanBox> {
        self.spans
            .iter()
            .map(|&span| {
                let mut b = SpanBox {
                    low: [f64::INFINITY; 3],
                    high: [f64::NEG_INFINITY; 3],
                };
                for p in self.points_of(span) {
                    for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                        b.low[k] = b.low[k].min(c);
                        b.high[k] = b.high[k].max(c);
                    }
                }
                b
            })
            .collect()
    }
}

/// The box of one span's control points.
struct SpanBox {
    low: [f64; 3],
    high: [f64; 3],
}

/// Whether no box of `a` comes within `reach` of a box of `b`. A pair
/// count past a budget is not proved.
fn boxes_apart(a: &[SpanBox], b: &[SpanBox], reach: f64) -> bool {
    const BUDGET: usize = 1 << 22;
    let mut b_sorted: Vec<&SpanBox> = b.iter().collect();
    b_sorted.sort_by(|p, q| p.low[0].total_cmp(&q.low[0]));
    let mut asked = 0usize;
    for h in a {
        let (lo, hi) = (h.low[0] - reach, h.high[0] + reach);
        let end = b_sorted.partition_point(|q| q.low[0] <= hi);
        for q in &b_sorted[..end] {
            asked += 1;
            if asked > BUDGET {
                return false;
            }
            if q.high[0] < lo {
                continue;
            }
            if (1..3).all(|k| q.low[k] <= h.high[k] + reach && h.low[k] <= q.high[k] + reach) {
                return false;
            }
        }
    }
    true
}

/// Whether the convex hull of `points` lies wholly inside the drum of
/// `radius` about the line through `origin` along `along`, or wholly
/// outside it, by more than `reach`. Inside: every point is, the solid
/// drum being convex. Outside: the hull's shadow on the plane square to
/// the axis, a convex polygon, keeps that far from the axis's foot.
fn clear_of_drum(
    points: &[Point],
    origin: Point,
    along: ogeom_math::Direction,
    radius: f64,
    reach: f64,
) -> bool {
    let z = along.vector();
    // The shadow, in a frame on the plane square to the axis.
    let any = if z.x.abs() < 0.9 {
        ogeom_math::Vector::new(1.0, 0.0, 0.0)
    } else {
        ogeom_math::Vector::new(0.0, 1.0, 0.0)
    };
    let e1 = {
        let v = any - z * any.dot(z);
        v / v.magnitude()
    };
    let e2 = z.cross(e1);
    let shadow: Vec<(f64, f64)> = points
        .iter()
        .map(|p| {
            let d = *p - origin;
            (d.dot(e1), d.dot(e2))
        })
        .collect();
    let farthest = shadow.iter().map(|&(x, y)| x.hypot(y)).fold(0.0, f64::max);
    if farthest < radius - reach {
        return true;
    }
    hull_distance(&shadow).is_some_and(|d| d > radius + reach)
}

/// The distance from the origin to the convex hull of `points` in the
/// plane: zero where the hull holds the origin. `None` for no points.
fn hull_distance(points: &[(f64, f64)]) -> Option<f64> {
    let mut sorted = points.to_vec();
    sorted.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.total_cmp(&q.1)));
    sorted.dedup();
    if let [only] = sorted[..] {
        return Some(only.0.hypot(only.1));
    }
    let cross = |o: (f64, f64), a: (f64, f64), b: (f64, f64)| {
        (a.0 - o.0) * (b.1 - o.1) - (a.1 - o.1) * (b.0 - o.0)
    };
    // Andrew's monotone chain, counterclockwise.
    let mut hull: Vec<(f64, f64)> = Vec::with_capacity(sorted.len() * 2);
    for pass in 0..2 {
        let start = hull.len();
        let ordered: Box<dyn Iterator<Item = &(f64, f64)>> = if pass == 0 {
            Box::new(sorted.iter())
        } else {
            Box::new(sorted.iter().rev())
        };
        for &p in ordered {
            while hull.len() >= start + 2
                && cross(hull[hull.len() - 2], hull[hull.len() - 1], p) <= 0.0
            {
                hull.pop();
            }
            hull.push(p);
        }
        hull.pop();
    }
    let segment = |a: (f64, f64), b: (f64, f64)| {
        let (dx, dy) = (b.0 - a.0, b.1 - a.1);
        let len2 = dx * dx + dy * dy;
        let t = if len2 > 0.0 {
            (-(a.0 * dx + a.1 * dy) / len2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (a.0 + t * dx).hypot(a.1 + t * dy)
    };
    match hull.len() {
        0 => None,
        1 => Some(hull[0].0.hypot(hull[0].1)),
        2 => Some(segment(hull[0], hull[1])),
        n => {
            let origin = (0.0, 0.0);
            let inside = (0..n).all(|i| cross(hull[i], hull[(i + 1) % n], origin) >= 0.0);
            if inside {
                return Some(0.0);
            }
            Some(
                (0..n)
                    .map(|i| segment(hull[i], hull[(i + 1) % n]))
                    .fold(f64::INFINITY, f64::min),
            )
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use ogeom_geom::CylinderSurface;
    use ogeom_math::{ControlGrid, Cylinder, Frame, KnotVector};

    const T: Tolerances = Tolerances::millimetres();

    /// A bilinear patch through four corners, as a spline.
    fn quad(corners: [[f64; 3]; 4]) -> SurfaceGeometry {
        let points = corners.map(|[x, y, z]| Point::new(x, y, z)).to_vec();
        BSplineSurface::new(
            KnotVector::clamped_uniform(1, 2).unwrap(),
            KnotVector::clamped_uniform(1, 2).unwrap(),
            &ControlGrid::new(points, 2, 2).unwrap(),
            T,
        )
        .unwrap()
        .into()
    }

    fn flat(x: (f64, f64), y: (f64, f64), z: f64) -> SurfaceGeometry {
        quad([[x.0, y.0, z], [x.0, y.1, z], [x.1, y.0, z], [x.1, y.1, z]])
    }

    fn drum(radius: f64) -> SurfaceGeometry {
        CylinderSurface::new(Cylinder::new(Frame::WORLD, radius, T).unwrap(), (-4.0, 4.0))
            .unwrap()
            .into()
    }

    #[test]
    fn the_distance_to_a_hull_is_zero_around_the_origin_and_to_its_nearest_side_off_it() {
        let square = [
            (-1.0, -1.0),
            (1.0, -1.0),
            (1.0, 1.0),
            (-1.0, 1.0),
            (0.2, 0.3),
        ];
        assert_eq!(hull_distance(&square), Some(0.0));
        let off = [(2.0, -1.0), (3.0, -1.0), (3.0, 1.0), (2.0, 1.0)];
        assert_eq!(hull_distance(&off), Some(2.0));
        assert_eq!(hull_distance(&[(3.0, 4.0)]), Some(5.0));
    }

    /// Two parallel patches a unit apart are proved apart; within the reach
    /// of each other, or crossing, they are not.
    #[test]
    fn spline_patches_are_proved_apart_only_beyond_the_reach() {
        let reach = 0.01;
        let low = flat((0.0, 1.0), (0.0, 1.0), 0.0);
        assert!(proved_apart(
            &low,
            &flat((0.0, 1.0), (0.0, 1.0), 1.0),
            reach
        ));
        assert!(!proved_apart(
            &low,
            &flat((0.0, 1.0), (0.0, 1.0), reach / 2.0),
            reach
        ));
        let crossing = quad([
            [0.5, 0.0, -1.0],
            [0.5, 1.0, -1.0],
            [0.6, 0.0, 1.0],
            [0.6, 1.0, 1.0],
        ]);
        assert!(!proved_apart(&low, &crossing, reach));
    }

    /// A cubic-by-linear rational patch over nine by two control points,
    /// its `u` knots `0 0 0 0 1 2 3 3 4 5 5 5 5` (an interior double knot
    /// at 3), control point `(i, j)` at `(i, j, 0)` save `(7, 1)`, raised
    /// to `z = 2` with weight 4.
    fn bulged() -> SurfaceGeometry {
        let u = KnotVector::new(
            vec![
                0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 4.0, 5.0, 5.0, 5.0, 5.0,
            ],
            3,
        )
        .unwrap();
        let v = KnotVector::clamped_uniform(1, 2).unwrap();
        let mut net = Vec::new();
        for i in 0..9 {
            for j in 0..2 {
                let (z, w) = if (i, j) == (7, 1) {
                    (2.0, 4.0)
                } else {
                    (0.0, 1.0)
                };
                let at = Point::new(f64::from(i), f64::from(j), z);
                net.push(ogeom_math::Weighted::new(at, w, T).unwrap());
            }
        }
        BSplineSurface::rational(u, v, ControlGrid::new(net, 9, 2).unwrap())
            .unwrap()
            .into()
    }

    /// The boxes of the spans over `x` near 7 reach the raised control
    /// point at `z = 2` and no higher: a small patch above them at 1.5 is
    /// not proved apart, one at 2.5 is, and one at 1.5 beside them, over
    /// the spans that do not depend on that point, is. The point read in
    /// space, its scaled coordinates over its weight, `u`-major, from the
    /// spans' own control points: read at its scaled height of 8, read
    /// from the row or span beside it, or with the rows transposed, one of
    /// the three answers changes.
    #[test]
    fn a_span_s_box_holds_exactly_the_control_points_it_depends_on() {
        let reach = 0.01;
        let patch = bulged();
        let over = |x: (f64, f64), z: f64| flat(x, (0.6, 0.9), z);
        assert!(!proved_apart(&patch, &over((6.8, 7.2), 1.5), reach));
        assert!(proved_apart(&patch, &over((6.8, 7.2), 2.5), reach));
        assert!(proved_apart(&over((1.0, 2.0), 1.5), &patch, reach));
    }

    /// At the drum's wall to within the reach a patch is not proved apart:
    /// tangent to it, standing off it by half the reach either side, or
    /// inside with its farthest corner half the reach in. Twice the reach
    /// off, outside or inside, it is.
    #[test]
    fn a_patch_within_the_reach_of_a_drum_is_not_proved_apart() {
        let (radius, reach) = (2.0, 0.01);
        let wall = drum(radius);
        let at_x = |x: f64| {
            quad([
                [x, -1.0, -1.0],
                [x, -1.0, 1.0],
                [x, 1.0, -1.0],
                [x, 1.0, 1.0],
            ])
        };
        for x in [radius, radius + reach / 2.0, radius - reach / 2.0] {
            assert!(!proved_apart(&at_x(x), &wall, reach), "{x}");
        }
        assert!(proved_apart(&at_x(radius + 2.0 * reach), &wall, reach));
        let corner = |r: f64| {
            let c = r / 2.0_f64.sqrt();
            flat((0.0, c), (0.0, c), 0.0)
        };
        assert!(!proved_apart(&corner(radius - reach / 2.0), &wall, reach));
        assert!(proved_apart(&corner(radius - 2.0 * reach), &wall, reach));
    }

    /// Inside a drum, or outside it, a patch is proved apart from it; one
    /// across its wall is not, nor one whose corners all stand outside the
    /// drum while the patch between them cuts through it.
    #[test]
    fn a_patch_is_proved_apart_from_a_drum_only_wholly_inside_or_outside() {
        let (wall, reach) = (drum(2.0), 0.01);
        let inside = flat((0.1, 0.5), (0.1, 0.5), 0.0);
        let outside = flat((3.0, 4.0), (-1.0, 1.0), 0.0);
        let across = flat((1.0, 3.0), (-0.5, 0.5), 0.0);
        assert!(proved_apart(&inside, &wall, reach));
        assert!(proved_apart(&wall, &outside, reach));
        assert!(!proved_apart(&across, &wall, reach));
        let (c, s) = (2.5 * 0.5, 2.5 * 3.0_f64.sqrt() / 2.0);
        let chord = quad([[c, -s, 0.0], [c, -s, 1.0], [c, s, 0.0], [c, s, 1.0]]);
        assert!(!proved_apart(&chord, &wall, reach));
    }
}
