//! Which of a face's wires bound holes in it, read from its chart rather
//! than from the order the face stores them in.

use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::Surface as _;
use ogeom_topo::{EdgeRepr, Model, NodeData, Orientation, Shape};

/// The wires of `face` that bound holes in it: of its wires that close in
/// its chart without winding round it, every one but the one enclosing the
/// most of the chart, its outer boundary. Where some wire winds round a
/// closed direction of the chart (a band's two rims), the winding wires
/// are the outer boundary together and every other wire is a hole.
///
/// The wires are the ones the face stores, in its own sense. `None` where
/// a wire's trace cannot be read (an edge with no pcurve on the face's
/// surface): the caller cannot tell its holes from its outer boundary.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if `face`
/// does not resolve in `model`; as a pcurve's evaluation reports.
pub fn hole_wires(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Option<Vec<Shape>>> {
    let wires = model.children_of(face)?;
    if wires.len() < 2 {
        return Ok(Some(Vec::new()));
    }
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return Ok(None);
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        return Ok(None);
    };
    let ((u0, u1), (v0, v1)) = surface.domain();
    let period = (
        if surface.is_periodic_u() || surface.is_closed_u(tol) {
            u1 - u0
        } else {
            0.0
        },
        if surface.is_periodic_v() || surface.is_closed_v(tol) {
            v1 - v0
        } else {
            0.0
        },
    );
    let mut closed: Vec<(Shape, f64)> = Vec::new();
    let mut winds = false;
    for wire in wires {
        let Some(trace) = wire_trace(model, &wire, data.surface, period, tol)? else {
            return Ok(None);
        };
        let (Some(first), Some(last)) = (trace.first(), trace.last()) else {
            return Ok(None);
        };
        let round = |d: f64, period: f64| period > 0.0 && d.abs() > period / 2.0;
        if round(last.x - first.x, period.0) || round(last.y - first.y, period.1) {
            winds = true;
        } else {
            closed.push((wire, enclosed(&trace)));
        }
    }
    if !winds
        && let Some(outer) = closed
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.1.total_cmp(&b.1.1))
            .map(|(at, _)| at)
    {
        closed.remove(outer);
    }
    Ok(Some(closed.into_iter().map(|(wire, _)| wire).collect()))
}

/// Samples read along each edge of a wire's trace.
const TRACE: u32 = 16;

/// `wire`'s trace in the chart of `surface`, each edge's pcurve walked the
/// way the wire walks it and every sample moved by whole periods to stand
/// nearest the one before: the trace's two ends stand apart by the periods
/// it winds round. `None` where an edge has no pcurve there.
fn wire_trace(
    model: &Model,
    wire: &Shape,
    surface: ogeom_topo::SurfaceId,
    period: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<Vec<ogeom_math::Point2>>> {
    use ogeom_geom::Curve2d as _;
    let unwrap = |value: f64, near: f64, period: f64| {
        if period > 0.0 {
            value - ((value - near) / period).round() * period
        } else {
            value
        }
    };
    let mut trace: Vec<ogeom_math::Point2> = Vec::new();
    for edge in model.ordered_children_of(wire)? {
        let Some(NodeData::Edge(data)) = model.node(&edge).map(|n| n.data()) else {
            return Ok(None);
        };
        let (id, range) = match data.pcurve_for(surface, edge.location()) {
            Some(EdgeRepr::PCurve { curve, range, .. }) => (*curve, *range),
            Some(EdgeRepr::Seam {
                forward,
                reversed,
                range,
                ..
            }) => {
                let side = if edge.orientation() == Orientation::Reversed {
                    reversed
                } else {
                    forward
                };
                (*side, *range)
            }
            _ => return Ok(None),
        };
        let Some(pcurve) = model.geometry().pcurve(id) else {
            return Ok(None);
        };
        let (s, t) = if edge.orientation() == Orientation::Reversed {
            (range.1, range.0)
        } else {
            range
        };
        for step in 0..=TRACE {
            let mut p =
                pcurve.point_at((t - s).mul_add(f64::from(step) / f64::from(TRACE), s), tol)?;
            if let Some(last) = trace.last() {
                p.x = unwrap(p.x, last.x, period.0);
                p.y = unwrap(p.y, last.y, period.1);
            }
            trace.push(p);
        }
    }
    Ok(Some(trace))
}

/// The area a closed trace encloses, either way round.
fn enclosed(trace: &[ogeom_math::Point2]) -> f64 {
    let twice: f64 = trace
        .iter()
        .zip(trace.iter().cycle().skip(1))
        .map(|(a, b)| a.x.mul_add(b.y, -(b.x * a.y)))
        .sum();
    twice.abs() / 2.0
}
