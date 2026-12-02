//! Continuing a crease and its hosts past their ends, and walking its loop.

use super::*;

/// The next piece of a loop walk: its curve and range, whether it runs the
/// walk's way, the vertex it arrives at, and the direction it arrives in.
type NextPiece = (Curve, (f64, f64), bool, ogeom_topo::TShapeId, Vector);

/// One piece of a crease's loop: its curve and range, and whether it runs
/// the walk's way.
type LoopPiece = (Curve, (f64, f64), bool);

/// An open arc of a conic over `range`, carried on past both ends along
/// the conic itself by eight radii of length, or less where the two
/// carried ends would come within a tenth of the arc's complement of each
/// other: the conic trimmed, in its own parameters.
pub(super) fn arc_run_out(
    conic: &Curve,
    range: (f64, f64),
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Curve> {
    let (lo, hi) = conic.domain();
    let gap = (hi - lo) - (range.1 - range.0);
    if gap <= 0.0 {
        ogeom_bail!(
            Construction,
            "an open arc whose window runs the conic's whole turn"
        );
    }
    let reach = |t: f64| -> OgeomResult<f64> {
        let speed = conic.d1_at(t, tol)?.magnitude();
        Ok(if speed > tol.confusion() {
            (radius * 8.0 / speed).min(gap * 0.45)
        } else {
            gap * 0.45
        })
    };
    let (before, after) = (reach(range.0)?, reach(range.1)?);
    Ok(Curve::Trimmed(Box::new(ogeom_geom::TrimmedCurve::new(
        conic.clone(),
        range.0 - before,
        range.1 + after,
        tol,
    )?)))
}

/// `spline` continued past both ends by `reach` in space, as itself, to
/// second order. An end the spline stands still at is not continued: it
/// has no direction to continue in.
pub(super) fn continued_curve(
    spline: ogeom_geom::BSplineCurve,
    reach: f64,
    tol: Tolerances,
) -> ogeom_geom::BSplineCurve {
    let mut longer = spline;
    for at_end in [false, true] {
        if let Ok(grown) = longer.extended(at_end, reach, 2, tol) {
            longer = grown;
        }
    }
    longer
}

/// `patch` continued past each open side by `reach` in space, as itself,
/// to second order: the same parameters over a wider window. A closed or
/// periodic direction has no side to continue, and a side the patch stands
/// still along has no direction to continue in.
pub(crate) fn continued_patch(
    patch: ogeom_geom::BSplineSurface,
    reach: f64,
    tol: Tolerances,
) -> ogeom_geom::BSplineSurface {
    use ogeom_geom::Surface as _;
    let open = [
        (true, !(patch.is_closed_u(tol) || patch.is_periodic_u())),
        (false, !(patch.is_closed_v(tol) || patch.is_periodic_v())),
    ];
    let mut longer = patch;
    for (along_u, open) in open {
        if !open {
            continue;
        }
        for at_end in [false, true] {
            if let Ok(grown) = longer.extended(along_u, at_end, reach, 2, tol) {
                longer = grown;
            }
        }
    }
    longer
}

/// The guide an open spline crease is marched on: `longer`, the crease
/// continued as itself, unless that strays off its two hosts past an end
/// and the hosts are found to meet all the way along both continuations.
/// Then each sample of `longer` past the crease's ends is moved onto both
/// hosts in the plane square to it there, and the curve is refitted
/// through the crease's own points and those at their own parameters, so
/// the crease keeps its parameters, its window and the full length of its
/// continuation. A walk that stops short of the continuation's end (a host
/// that ends first, a meeting that turns away) keeps `longer`: refitted
/// over only what was walked, the continuation would end short, and a
/// run-out past that end would have no guide.
///
/// # Errors
///
/// As the hosts' and the curves' evaluation, and the fit.
pub(super) fn crease_continued(
    crease: &ogeom_geom::BSplineCurve,
    longer: ogeom_geom::BSplineCurve,
    hosts: [&SurfaceGeometry; 2],
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<ogeom_geom::BSplineCurve> {
    use ogeom_geom::Surface as _;
    // Samples past each end: three per radius of the continuation.
    const SAMPLES: usize = 24;
    // The seed grid of a projection onto a host whose foot no closed form
    // gives.
    const SEED_GRID: usize = 24;
    let (a, b) = crease.domain();
    let (lo, hi) = longer.domain();
    let at = |from: f64, to: f64, i: usize| -> f64 {
        #[allow(clippy::cast_precision_loss, reason = "a sample index")]
        let s = i as f64 / SAMPLES as f64;
        (to - from).mul_add(s, from)
    };
    // The samples past each end, from the crease's end outward.
    let before: Vec<f64> = (1..=SAMPLES)
        .map(|i| at(a, lo, i))
        .filter(|t| *t < a)
        .collect();
    let after: Vec<f64> = (1..=SAMPLES)
        .map(|i| at(b, hi, i))
        .filter(|t| *t > b)
        .collect();
    let off_hosts = |p: Point| -> OgeomResult<f64> {
        let mut off: f64 = 0.0;
        for host in hosts {
            off = off.max(ogeom_algo::project_on_surface(host, p, SEED_GRID, tol)?.distance);
        }
        Ok(off)
    };
    let mut strays = false;
    for &t in before.iter().chain(&after) {
        if off_hosts(longer.point_at(t, tol)?)? > tol.confusion() {
            strays = true;
            break;
        }
    }
    if !strays {
        return Ok(longer);
    }
    // The Newton solve settles to a hundredth of the confusion, and a
    // point whose residual stays above a tenth of it is not a meeting:
    // the refit through these points is held to the confusion.
    let settled = tol.confusion() * 0.01;
    let met = tol.confusion() * 0.1;
    // One point of the hosts' meeting, in the plane through `q` square to
    // `along`, seeded from `q`'s projections onto each; `None` where the
    // solve finds none there.
    let onto_both = |q: Point, along: Vector| -> OgeomResult<Option<Point>> {
        let [first, second] = hosts;
        let p1 = ogeom_algo::project_on_surface(first, q, SEED_GRID, tol)?;
        let p2 = ogeom_algo::project_on_surface(second, q, SEED_GRID, tol)?;
        let system = |x: &[f64; 4]| {
            let (Ok(s1), Ok(s2), Ok((d1u, d1v)), Ok((d2u, d2v))) = (
                first.point_at(x[0], x[1], tol),
                second.point_at(x[2], x[3], tol),
                first.d1_at(x[0], x[1], tol),
                second.d1_at(x[2], x[3], tol),
            ) else {
                return ([f64::INFINITY; 4], [[0.0; 4]; 4]);
            };
            let gap = s1 - s2;
            (
                [gap.x, gap.y, gap.z, (s1 - q).dot(along)],
                [
                    [d1u.x, d1v.x, -d2u.x, -d2v.x],
                    [d1u.y, d1v.y, -d2u.y, -d2v.y],
                    [d1u.z, d1v.z, -d2u.z, -d2v.z],
                    [d1u.dot(along), d1v.dot(along), 0.0, 0.0],
                ],
            )
        };
        let criteria = solve::Criteria {
            residual: settled,
            step: tol.parametric(),
            max_iterations: 60,
        };
        let seed = [
            p1.parameters.0,
            p1.parameters.1,
            p2.parameters.0,
            p2.parameters.1,
        ];
        // A singular system is two hosts tangent along the plane, or a
        // point off a host's window: no transverse meeting there.
        let Ok((x, norm, _, _)) = solve::newton_system_fixed(system, seed, criteria) else {
            return Ok(None);
        };
        if norm > met {
            return Ok(None);
        }
        let inside = |surface: &SurfaceGeometry, u: f64, v: f64| {
            let ((ua, ub), (va, vb)) = surface.domain();
            let band = tol.parametric();
            u >= ua - band && u <= ub + band && v >= va - band && v <= vb + band
        };
        if !inside(first, x[0], x[1]) || !inside(second, x[2], x[3]) {
            return Ok(None);
        }
        let p = first.point_at(x[0], x[1], tol)?;
        // A meeting a radius off the continuation is another branch of it.
        Ok((p.distance(q) <= radius).then_some(p))
    };
    // Every sample of `ts` moved onto both hosts, or `None` where one is not.
    let walk = |ts: &[f64]| -> OgeomResult<Option<Vec<(f64, Point)>>> {
        let mut out = Vec::with_capacity(ts.len());
        for &t in ts {
            let q = longer.point_at(t, tol)?;
            let d = longer.d1_at(t, tol)?;
            let m = d.magnitude();
            if m <= tol.confusion() {
                return Ok(None);
            }
            let Some(p) = onto_both(q, d / m)? else {
                return Ok(None);
            };
            out.push((t, p));
        }
        Ok(Some(out))
    };
    let (Some(mut head), Some(tail)) = (walk(&before)?, walk(&after)?) else {
        return Ok(longer);
    };
    head.reverse();
    // The crease's own points, enough to pin each of its spans.
    let inner = (crease.control_points().len() * 4).max(64);
    let mut parameters = Vec::with_capacity(head.len() + inner + 1 + tail.len());
    let mut points = Vec::with_capacity(parameters.capacity());
    for (t, p) in head {
        parameters.push(t);
        points.push(p);
    }
    for i in 0..=inner {
        #[allow(clippy::cast_precision_loss, reason = "a sample index")]
        let t = (b - a).mul_add(i as f64 / inner as f64, a);
        parameters.push(t);
        points.push(crease.point_at(t, tol)?);
    }
    for (t, p) in tail {
        parameters.push(t);
        points.push(p);
    }
    let fitted = ogeom_geom::fit::fit_points_at(&parameters, &points, 3, tol.confusion(), tol)?;
    Ok(if fitted.met { fitted.curve } else { longer })
}

/// Whether a guide's two ends stand apart: an arc, not a loop.
pub(super) fn ends_apart(guide: &Curve, range: (f64, f64), tol: Tolerances) -> bool {
    let (lo, hi) = range;
    guide
        .point_at(lo, tol)
        .and_then(|p| guide.point_at(hi, tol).map(|q| p.distance(q)))
        .is_ok_and(|d| d > tol.confusion() * 10.0)
}

/// The pieces of a seat's crease walked round from the seat back to its
/// start through the edges its two host faces share, each taken where it
/// continues the last tangentially: the seat itself first, run forward,
/// then each neighbour with its range and whether it runs the walk's way.
/// `None` where the walk does not come back to the seat's start: the
/// crease ends somewhere and the seat is an arc of it.
pub(super) fn crease_loop(
    model: &Model,
    edge: &Shape,
    guide: &Curve,
    edge_range: (f64, f64),
    hosts: [&Shape; 2],
    tol: Tolerances,
) -> OgeomResult<Option<Vec<LoopPiece>>> {
    let Some((start, end)) = ogeom_algo::edge_vertices(model, edge)? else {
        return Ok(None);
    };
    // The edges both hosts share, other than the seat: the rest of the
    // crease, arc by arc.
    let on_second: Vec<ogeom_topo::TShapeId> =
        explore(model, hosts[1], Filter::OfType(ShapeType::Edge))?
            .iter()
            .map(Shape::node)
            .collect();
    let mut shared: Vec<Shape> = Vec::new();
    for candidate in explore(model, hosts[0], Filter::OfType(ShapeType::Edge))? {
        if candidate.node() != edge.node()
            && on_second.contains(&candidate.node())
            && !shared.iter().any(|s| s.node() == candidate.node())
        {
            shared.push(candidate);
        }
    }
    if shared.is_empty() {
        return Ok(None);
    }
    let unit = |v: Vector| -> Option<Vector> {
        let m = v.magnitude();
        (m > tol.confusion()).then(|| v / m)
    };
    // The seat first, run forward; then each neighbour that leaves the
    // current vertex the way the last piece arrived.
    let mut pieces: Vec<LoopPiece> = vec![(guide.clone(), edge_range, true)];
    let mut at = end.node();
    let Some(mut heading) = unit(guide.d1_at(edge_range.1, tol)?) else {
        return Ok(None);
    };
    let mut used: Vec<ogeom_topo::TShapeId> = vec![edge.node()];
    let mut closed = false;
    for _ in 0..shared.len() {
        let mut next: Option<NextPiece> = None;
        for candidate in &shared {
            if used.contains(&candidate.node()) {
                continue;
            }
            let Some((a, b)) = ogeom_algo::edge_vertices(model, candidate)? else {
                continue;
            };
            let (forward, far) = if a.node() == at {
                (true, b.node())
            } else if b.node() == at {
                (false, a.node())
            } else {
                continue;
            };
            let (curve, range) = edge_curve(model, candidate, tol)?;
            let (leaving, arriving) = if forward {
                (curve.d1_at(range.0, tol)?, curve.d1_at(range.1, tol)?)
            } else {
                (-curve.d1_at(range.1, tol)?, -curve.d1_at(range.0, tol)?)
            };
            let (Some(leaving), Some(arriving)) = (unit(leaving), unit(arriving)) else {
                continue;
            };
            if leaving.dot(heading) < 0.99 {
                continue;
            }
            used.push(candidate.node());
            next = Some((curve, range, forward, far, arriving));
            break;
        }
        let Some((curve, range, forward, far, arriving)) = next else {
            break;
        };
        pieces.push((curve, range, forward));
        heading = arriving;
        at = far;
        if at == start.node() {
            closed = true;
            break;
        }
    }
    Ok(closed.then_some(pieces))
}

/// A seat's loop closed back through the edges its two host faces share,
/// each taken where it continues the last tangentially, as one spline:
/// the pieces in their exact spline forms over unit spans, turned to run
/// the walk's way, raised to one degree and joined end to end, the seat
/// itself the first span. `None` where the walk does not come back to the
/// seat's start.
pub(super) fn loop_through_neighbours(
    model: &Model,
    edge: &Shape,
    guide: &Curve,
    edge_range: (f64, f64),
    hosts: [&Shape; 2],
    tol: Tolerances,
) -> OgeomResult<Option<(Curve, (f64, f64))>> {
    let Some(pieces) = crease_loop(model, edge, guide, edge_range, hosts, tol)? else {
        return Ok(None);
    };
    // Each piece over its own arc length rather than a unit span, so the
    // joined guide's speed is continuous across the joins: a chart image
    // fitted at the guide's parameters would otherwise carry a kink at
    // every join that the fit spends its budget on.
    let mut splines: Vec<ogeom_geom::BSplineCurve> = Vec::with_capacity(pieces.len());
    for (curve, range, forward) in &pieces {
        let mut spline = curve.to_bspline_over(*range, tol)?;
        if !forward {
            let (knots, control) =
                ogeom_math::bspline::reverse(spline.knots(), spline.control_points());
            spline = ogeom_geom::BSplineCurve::rational(knots, control)?;
        }
        let (lo, hi) = spline.domain();
        let mut length = 0.0;
        let mut last = spline.point_at(lo, tol)?;
        for k in 1..=64 {
            let p = spline.point_at(lo + (hi - lo) * f64::from(k) / 64.0, tol)?;
            length += last.distance(p);
            last = p;
        }
        if length > tol.confusion() {
            spline = ogeom_geom::BSplineCurve::rational(
                spline.knots().reparameterized(0.0, length)?,
                spline.control_points().to_vec(),
            )?;
        }
        splines.push(spline);
    }
    let degree = splines
        .iter()
        .map(ogeom_geom::BSplineCurve::degree)
        .max()
        .unwrap_or(1);
    for spline in &mut splines {
        while spline.degree() < degree {
            *spline = spline.elevated(tol)?;
        }
    }
    let seat = splines[0].domain();
    let mut whole = (
        splines[0].knots().clone(),
        splines[0].control_points().to_vec(),
    );
    for spline in &splines[1..] {
        whole = ogeom_math::bspline::join(
            &whole,
            &(spline.knots().clone(), spline.control_points().to_vec()),
        )?;
    }
    Ok(Some((
        Curve::BSpline(ogeom_geom::BSplineCurve::rational(whole.0, whole.1)?),
        seat,
    )))
}
