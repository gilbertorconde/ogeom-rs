//! Which of a face's wires bound holes in it, read from its chart rather
//! than from the order the face stores them in.

use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{Curve2d as _, Surface as _};
use ogeom_math::{Point2, Vector2};
use ogeom_topo::{EdgeRepr, Model, NodeData, Orientation, Shape};

/// The wires of `face` that bound holes in it: of its wires that close in
/// its chart without winding round it, every one but the one enclosing the
/// most of the chart, its outer boundary. Where some wire winds round a
/// closed direction of the chart (a band's two rims), the winding wires
/// are the outer boundary together and every other wire is a hole.
///
/// The wires are in the face's own sense. `None` if a pcurve is missing
/// or the two largest areas are indistinguishable at integration accuracy.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if `face`
/// does not resolve in `model`; as pcurve evaluation and integration report.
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
    let mut closed = Vec::with_capacity(wires.len());
    let mut winds = false;
    for wire in wires {
        let Some(measure) = wire_measure(model, &wire, data.surface, period, tol)? else {
            return Ok(None);
        };
        if measure.winds {
            winds = true;
        } else {
            closed.push((wire, measure));
        }
    }
    if !winds {
        // On a valid face the outer loop encloses every other loop. Do
        // not choose by storage order if the areas cannot be separated.
        let Some((outer, (_, largest))) = closed
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.1.area.total_cmp(&b.1.1.area))
        else {
            return Ok(None);
        };
        if closed.iter().enumerate().any(|(i, (_, other))| {
            i != outer && largest.area - other.area <= largest.slack + other.slack
        }) {
            return Ok(None);
        }
        closed.remove(outer);
    }
    Ok(Some(closed.into_iter().map(|(wire, _)| wire).collect()))
}

struct Measure {
    winds: bool,
    area: f64,
    slack: f64,
}

/// Green's integral is additive across edge splits. Carry each entire
/// pcurve by whole periods at its junction, never folding its interior:
/// a single full turn must retain both its area and its winding.
fn wire_measure(
    model: &Model,
    wire: &Shape,
    surface: ogeom_topo::SurfaceId,
    period: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<Measure>> {
    let shift = |gap: f64, period: f64| {
        if period > 0.0 {
            (gap / period).round() * period
        } else {
            0.0
        }
    };
    let mut origin = None;
    let mut last = Point2::ORIGIN;
    let mut area = 0.0;
    let mut slack = 0.0;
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
        let ends = [
            pcurve.point_at(range.0, tol)?,
            pcurve.point_at(range.1, tol)?,
        ];
        let reversed = edge.orientation() == Orientation::Reversed;
        let [start, end] = if reversed { [ends[1], ends[0]] } else { ends };
        let first = *origin.get_or_insert_with(|| {
            last = start;
            start
        });
        let gap = start - last;
        let offset = Vector2::new(shift(gap.x, period.0), shift(gap.y, period.1));
        let anchor = first + offset;
        // Close any gap at a shared vertex by a straight segment. The
        // final segment back to the origin sweeps zero area.
        area += 0.5 * (last - first).cross(start - anchor);
        let scale = start.distance(anchor).max(end.distance(anchor)).max(
            pcurve
                .point_at(range.0.midpoint(range.1), tol)?
                .distance(anchor),
        );
        let swept = crate::planar_faces::swept_area(pcurve, range, ends, anchor, scale, tol)?;
        area += if reversed { -swept } else { swept };
        // Include the quadrature budget and roundoff in the area comparison.
        slack += 1e-14 * scale * scale + f64::EPSILON * area.abs();
        last = end - offset;
    }
    let Some(first) = origin else { return Ok(None) };
    let lap = last - first;
    Ok(Some(Measure {
        winds: shift(lap.x, period.0) != 0.0 || shift(lap.y, period.1) != 0.0,
        area: area.abs(),
        slack,
    }))
}
