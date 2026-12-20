//! Sections read for a skin: carried exact forms and closed wires sampled by arc length.

use super::*;

/// A sweep's sections carried in exact rational form, where each is one
/// closed edge with such a form and all share its knots and weights: the
/// skin's rows are then those forms (see [`Carried`]). At a section the
/// control points are that section's own, between two the first's moved by
/// `motion`. `None` where a section has no such form or the forms differ
/// in anything but their control points.
pub(super) fn carried_section<'a>(
    model: &Model,
    sections: &[Shape],
    motion: SectionMotion<'a>,
    tol: Tolerances,
) -> OgeomResult<Option<Carried<'a>>> {
    let mut forms: Vec<ogeom_geom::BSplineCurve> = Vec::with_capacity(sections.len());
    for wire in sections {
        if model.kind_of(wire)? != ShapeType::Wire {
            return Ok(None);
        }
        let edges = model.ordered_children_of(wire)?;
        let [edge] = edges.as_slice() else {
            return Ok(None);
        };
        let (curve, range) = profile_curve(model, edge, tol)?;
        let Ok(form) = curve.to_bspline_over(range, tol) else {
            return Ok(None);
        };
        forms.push(form);
    }
    let first = &forms[0];
    let alike = forms.iter().all(|f| {
        f.knots().knots().len() == first.knots().knots().len()
            && f.knots()
                .knots()
                .iter()
                .zip(first.knots().knots())
                .all(|(a, b)| a.to_bits() == b.to_bits())
            && f.control_points()
                .iter()
                .zip(first.control_points())
                .all(|(a, b)| (a.weight - b.weight).abs() <= 1e-12 * b.weight)
    });
    if !alike {
        return Ok(None);
    }
    let control: Vec<Vec<Point>> = forms
        .iter()
        .map(|f| f.control_points().iter().map(|w| w.point()).collect())
        .collect();
    let n = control[0].len();
    // A closed section's last control point is its first: one path for
    // both, so the skin's seam closes exactly.
    let weights = first.control_points();
    let closed = (weights[0].weight - weights[n - 1].weight).abs() <= 1e-12 * weights[0].weight
        && control
            .iter()
            .all(|c| c[0].distance(c[n - 1]) <= tol.confusion());
    let mut curve = forms[0].clone();
    if closed {
        let mut points = curve.control_points().to_vec();
        points[n - 1] = points[0];
        curve = ogeom_geom::BSplineCurve::rational(curve.knots().clone(), points)?;
    }
    let steps = sections.len() - 1;
    #[allow(clippy::cast_precision_loss, reason = "section counts")]
    let vs: Vec<f64> = (0..=steps).map(|i| i as f64 / steps as f64).collect();
    let point = move |i: usize, v: f64| -> OgeomResult<Point> {
        let i = if closed && i + 1 == n { 0 } else { i };
        #[allow(clippy::cast_precision_loss, reason = "section counts")]
        let s = v * steps as f64;
        let whole = s.round();
        if (s - whole).abs() <= 1e-9 {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            return Ok(control[whole as usize][i]);
        }
        Ok(motion(s)?.apply(control[0][i]))
    };
    Ok(Some(Carried {
        curve,
        control: Box::new(point),
        vs,
        closed,
    }))
}

/// The closed wire `ring` as one edge, where its edges are pieces of one
/// curve, placed and walked alike, running end to end over a span of it
/// that closes: that span, wound as the ring is. `None` where the ring is
/// one edge already or is not so.
pub(crate) fn whole_ring(
    model: &mut Model,
    ring: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    let edges = model.ordered_children_of(ring)?;
    let [first, ..] = edges.as_slice() else {
        return Ok(None);
    };
    if edges.len() < 2 {
        return Ok(None);
    }
    let place = first.transform(model.datums())?;
    let (curve, location, _) = stored_curve(model, first)?;
    let local = location.composed(model.datums())?;
    let mut ranges = Vec::with_capacity(edges.len());
    for edge in &edges {
        let (other, location, span) = stored_curve(model, edge)?;
        if other != curve
            || edge.transform(model.datums())? != place
            || location.composed(model.datums())? != local
            || edge.orientation() != first.orientation()
        {
            return Ok(None);
        }
        ranges.push((span.0.min(span.1), span.0.max(span.1)));
    }
    ranges.sort_by(|a, b| a.0.total_cmp(&b.0));
    if ranges
        .windows(2)
        .any(|w| (w[1].0 - w[0].1).abs() > tol.parametric())
    {
        return Ok(None);
    }
    let span = (ranges[0].0, ranges[ranges.len() - 1].1);
    if curve
        .point_at(span.0, tol)?
        .distance(curve.point_at(span.1, tol)?)
        > tol.confusion()
    {
        return Ok(None);
    }
    let edge = make_edge(model, curve.transformed(&(place * local), tol)?, span, tol)?.shape;
    let edge = if first.orientation() == ogeom_topo::Orientation::Reversed {
        edge.reversed()
    } else {
        edge
    };
    let wire = ogeom_algo::make_wire(model, &[edge], tol)?.shape;
    Ok(Some(
        if ring.orientation() == ogeom_topo::Orientation::Reversed {
            wire.reversed()
        } else {
            wire
        },
    ))
}

/// Sample a closed wire at `count` matched arc-length fractions.
pub(super) fn sample_wire(
    model: &Model,
    wire: &Shape,
    count: usize,
    tol: Tolerances,
) -> OgeomResult<Vec<Point>> {
    sample_wire_from(model, wire, count, None, tol)
}

/// As [`sample_wire`], with the arc-length origin rotated to the dense
/// sample nearest `start_hint`: how a caller says which point of each
/// section rows up with which, instead of leaning on traversal starts.
fn sample_wire_from(
    model: &Model,
    wire: &Shape,
    count: usize,
    start_hint: Option<Point>,
    tol: Tolerances,
) -> OgeomResult<Vec<Point>> {
    let arc = section_loop(model, wire, start_hint, tol)?;
    Ok((0..count)
        .map(|s| {
            #[allow(clippy::cast_precision_loss, reason = "a small count")]
            let f = s as f64 / count as f64;
            arc.at(f)
        })
        .collect())
}

/// A closed wire read by arc length from its traversal start, or from the
/// dense sample nearest `start_hint` where one is given.
pub(super) fn section_loop(
    model: &Model,
    wire: &Shape,
    start_hint: Option<Point>,
    tol: Tolerances,
) -> OgeomResult<ArcLoop> {
    let mut dense = dense_wire(model, wire, tol)?;
    if let Some(hint) = start_hint {
        let mut best = 0usize;
        let mut held = f64::INFINITY;
        for (i, p) in dense.iter().enumerate() {
            let d = p.distance(hint);
            if d < held {
                held = d;
                best = i;
            }
        }
        dense.rotate_left(best);
    }
    Ok(ArcLoop::new(dense))
}

/// A closed wire as a dense polyline, by traversal, without the closing
/// point.
pub(super) fn dense_wire(model: &Model, wire: &Shape, tol: Tolerances) -> OgeomResult<Vec<Point>> {
    let mut dense: Vec<Point> = Vec::new();
    for edge in explore(model, wire, Filter::OfType(ShapeType::Edge))? {
        let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            ogeom_bail!(Construction, "a section edge holds no data");
        };
        let Some(EdgeRepr::Curve3d {
            curve,
            location,
            range,
        }) = data.curve3d()
        else {
            ogeom_bail!(Construction, "a section edge has no curve");
        };
        let Some(geometry) = model.geometry().curve(*curve) else {
            ogeom_bail!(Dangling, "curve is not in this model");
        };
        let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
        // Sample in the stored parameter, then place the point, so even
        // a scaled line keeps its original trim interval here.
        let placement = edge.transform(model.datums())? * location.composed(model.datums())?;
        let at = |f: f64| -> OgeomResult<Point> {
            let t = if reversed {
                range.1 - (range.1 - range.0) * f
            } else {
                range.0 + (range.1 - range.0) * f
            };
            Ok(placement.apply(geometry.point_at(t, tol)?))
        };
        // Samples are read along the chords between these points, so the
        // chords keep within a micron of the curve: each of `FIRST` even
        // pieces is halved until the curve at its quarter points stands
        // within that of its chord. One sag measured over the first pass
        // and spread evenly will not do: round a tight corner the sag
        // falls with the spacing, not its square, and only the pieces
        // there need more.
        const FIRST: u32 = 64;
        let allowed = tol.confusion() * 10.0;
        for i in 0..FIRST {
            let (f0, f1) = (
                f64::from(i) / f64::from(FIRST),
                f64::from(i + 1) / f64::from(FIRST),
            );
            chords_within(&at, (f0, at(f0)?), (f1, at(f1)?), allowed, 0, &mut dense)?;
        }
    }
    if dense.is_empty() {
        ogeom_bail!(Construction, "a section has no edges");
    }
    Ok(dense)
}

/// The points of the curve `at` from `a` up to `b`, `b` itself left to the
/// next piece, whose chords stand within `allowed` of the curve at their
/// quarter points: a piece is halved where they do not, at most `DEEPEST`
/// times.
pub(super) fn chords_within(
    at: &impl Fn(f64) -> OgeomResult<Point>,
    a: (f64, Point),
    b: (f64, Point),
    allowed: f64,
    depth: u32,
    out: &mut Vec<Point>,
) -> OgeomResult<()> {
    // A 64th of an edge halved this often is a few hundred-millionths of
    // its parameter, past any corner a section is drawn with.
    const DEEPEST: u32 = 20;
    let chord = b.1 - a.1;
    let length = chord.dot(chord);
    let off = |p: Point| {
        let t = if length > 0.0 {
            ((p - a.1).dot(chord) / length).clamp(0.0, 1.0)
        } else {
            0.0
        };
        p.distance(a.1 + chord * t)
    };
    let mid = f64::midpoint(a.0, b.0);
    let m = at(mid)?;
    let sags = depth < DEEPEST
        && (off(m) > allowed
            || off(at(f64::midpoint(a.0, mid))?) > allowed
            || off(at(f64::midpoint(mid, b.0))?) > allowed);
    if sags {
        chords_within(at, a, (mid, m), allowed, depth + 1, out)?;
        chords_within(at, (mid, m), b, allowed, depth + 1, out)
    } else {
        out.push(a.1);
        Ok(())
    }
}

/// A section's dense polyline in its own frame, started and run where its
/// `count` samples best match the section before (`previous`, in its
/// frame): a section's start and sense are accidents of how it was drawn,
/// and matched as given they twist the blend. Every start of the dense
/// polyline is a candidate both ways; the given start and sense win a tie.
///
/// A start's samples are read off one arc-length parametrisation per sense,
/// shifted by the start's length. The cost is a smooth function of that
/// shift, so it is read at about `8 * count` starts first and then at every
/// start next to a coarse local minimum, in the order an exhaustive scan
/// would visit them.
pub(super) fn matched_loop(dense: &[Point], count: usize, previous: &[Point]) -> ArcLoop {
    let n = dense.len();
    let ways = [
        ArcLoop::new(dense.to_vec()),
        ArcLoop::new(dense.iter().rev().copied().collect()),
    ];
    #[allow(clippy::cast_precision_loss, reason = "a sample count")]
    fn samples(arc: &ArcLoop, start: usize, count: usize) -> impl Iterator<Item = Point> + '_ {
        let offset = arc.lengths[start] / arc.total;
        (0..count).map(move |k| {
            let f = offset + k as f64 / count as f64;
            arc.at(if f >= 1.0 { f - 1.0 } else { f })
        })
    }
    let cost = |arc: &ArcLoop, start: usize| -> f64 {
        samples(arc, start, count)
            .zip(previous)
            .map(|(p, q)| (p - *q).dot(p - *q))
            .sum()
    };
    let scale: f64 = previous
        .iter()
        .copied()
        .chain(samples(&ways[0], 0, count))
        .map(|p| (p - Point::ORIGIN).dot(p - Point::ORIGIN))
        .sum();
    let slack = scale * 1e-12;
    let coarse = 8 * count.max(1);
    let mut held = cost(&ways[0], 0);
    let mut best = (0, 0);
    for (w, arc) in ways.iter().enumerate() {
        let mut tried = vec![n <= 2 * coarse; n];
        if n > 2 * coarse {
            let picks: Vec<usize> = (0..coarse).map(|j| j * n / coarse).collect();
            let costs: Vec<f64> = picks.iter().map(|&i| cost(arc, i)).collect();
            for j in 0..coarse {
                let (before, after) = ((j + coarse - 1) % coarse, (j + 1) % coarse);
                if costs[j] <= costs[before] && costs[j] <= costs[after] {
                    let (from, to) = (picks[before], picks[after]);
                    let mut i = from;
                    loop {
                        tried[i] = true;
                        if i == to {
                            break;
                        }
                        i = (i + 1) % n;
                    }
                }
            }
        }
        for start in (0..n).filter(|&i| tried[i]) {
            let c = cost(arc, start);
            if c < held - slack {
                held = c;
                best = (w, start);
            }
        }
    }
    let [forward, backward] = ways;
    let (way, start) = best;
    let arc = if way == 0 { forward } else { backward };
    if start == 0 {
        return arc;
    }
    let mut turned = arc.dense;
    turned.rotate_left(start);
    ArcLoop::new(turned)
}
