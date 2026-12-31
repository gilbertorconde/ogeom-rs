//! P0 for solids with curved faces: the solid read once into faces on
//! their surfaces, each with every loop it walks, and edges on their
//! curves, each with its ends and the faces walking it; and the sheet
//! assembly that builds faces back from such rings over shared edges.
//!
//! Unlike the planar read, an edge may close on itself (a rim, its ends
//! one vertex) and a face may walk one edge twice, once each way (a
//! cylinder's seam), and a face may hold holes. Every face keeps its own
//! surface, so a face built back from the same rings is the same face.

use ogeom_core::{FastMap, OgeomResult, Tolerances};
use ogeom_geom::{Curve, SurfaceGeometry};
use ogeom_math::{Point, Vector};
use ogeom_topo::{Model, Orientation, Shape, ShapeType, explore_unique};

use super::{Id, id};

/// A face of the solid: its surface where it stands, its loops, the outer
/// boundary before the holes, each a cycle of edges head to tail as the
/// surface's own sense walks it, with the way the solid walks each, and
/// whether it stands reversed on its surface in the solid.
#[derive(Debug, Clone)]
pub(crate) struct CurvedFace {
    pub shape: Shape,
    pub surface: SurfaceGeometry,
    pub loops: Vec<Vec<(Id, bool)>>,
    pub reversed: bool,
}

/// An edge of the solid: its curve where it stands and the range of it the
/// edge covers, from its first vertex to its last (the same vertex for a
/// closed edge).
#[derive(Debug, Clone)]
pub(crate) struct CurvedEdge {
    pub shape: Shape,
    pub curve: Curve,
    pub range: (f64, f64),
    pub ends: (Id, Id),
}

/// A solid read for the engine.
#[derive(Debug, Clone)]
pub(crate) struct Curved {
    pub faces: Vec<CurvedFace>,
    pub edges: FastMap<Id, CurvedEdge>,
    pub points: FastMap<Id, Point>,
    pub shapes: FastMap<Id, Shape>,
}

/// `solid` read into faces and edges, or `None` where it is not one solid of
/// one shell, a shape in it is placed (its node then stands in two places),
/// or an edge has no curve. A degenerate edge (a sphere's pole) is left out
/// of the faces' loops, and [`build`] puts one back wherever a face's chart
/// breaks at a pole.
///
/// # Errors
///
/// As reading the shapes' geometry.
pub(crate) fn read(model: &Model, solid: &Shape, tol: Tolerances) -> OgeomResult<Option<Curved>> {
    if model.kind_of(solid)? != ShapeType::Solid
        || explore_unique(model, solid, ShapeType::Shell)?.len() != 1
    {
        return Ok(None);
    }
    read_shells(model, solid, tol)
}

/// [`read`] of a solid of one shell or more, a void's faces among them
/// turned to face out of the material: for a reader that takes each edge
/// with the faces walking it, all in one shell. `None` where `solid` is no
/// solid, or as [`read`].
///
/// # Errors
///
/// As [`read`].
pub(crate) fn read_shells(
    model: &Model,
    solid: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<Curved>> {
    if model.kind_of(solid)? != ShapeType::Solid {
        return Ok(None);
    }
    let placed = |s: &Shape| !s.location().is_identity();
    let mut points: FastMap<Id, Point> = FastMap::default();
    let mut shapes: FastMap<Id, Shape> = FastMap::default();
    for v in explore_unique(model, solid, ShapeType::Vertex)? {
        if placed(&v) {
            return Ok(None);
        }
        let Some(p) = model
            .node(&v)
            .and_then(|n| n.data().as_vertex().map(|d| d.point))
        else {
            return Ok(None);
        };
        points.insert(id(&v), p);
        shapes.insert(id(&v), v);
    }
    let mut edges: FastMap<Id, CurvedEdge> = FastMap::default();
    let mut poles: Vec<Id> = Vec::new();
    for e in explore_unique(model, solid, ShapeType::Edge)? {
        if placed(&e) {
            return Ok(None);
        }
        let e = e.oriented(Orientation::Forward);
        if model
            .node(&e)
            .and_then(|n| n.data().as_edge())
            .is_some_and(|d| d.degenerate)
        {
            poles.push(id(&e));
            continue;
        }
        let Some((a, b)) = ogeom_algo::edge_vertices(model, &e)? else {
            return Ok(None);
        };
        let Some((curve, range)) = ogeom_algo::placed_edge_curve(model, &e, tol)? else {
            return Ok(None);
        };
        edges.insert(
            id(&e),
            CurvedEdge {
                shape: e.clone(),
                curve,
                range,
                ends: (id(&a), id(&b)),
            },
        );
        shapes.insert(id(&e), e);
    }
    let mut faces = Vec::new();
    for shape in explore_unique(model, solid, ShapeType::Face)? {
        if placed(&shape) {
            return Ok(None);
        }
        let Some(data) = model.node(&shape).and_then(|n| n.data().as_face()) else {
            return Ok(None);
        };
        if !data.location.is_identity() {
            return Ok(None);
        }
        let Some(surface) = model.geometry().surface(data.surface).cloned() else {
            return Ok(None);
        };
        let reversed = shape.orientation() == Orientation::Reversed;
        let mut loops = Vec::new();
        // What is built back from these loops takes the first for the outer
        // boundary.
        for wire in
            crate::support::wires_outer_first(model, &shape.oriented(Orientation::Forward), tol)?
        {
            // A wire the face stores turned over is walked from its last
            // edge back, so each edge starts where the one before it ends.
            let walk: Vec<(Id, bool)> = model
                .ordered_children_of(&wire)?
                .iter()
                .filter(|e| !poles.contains(&id(e)))
                .map(|e| (id(e), (e.orientation() == Orientation::Forward) != reversed))
                .collect();
            loops.push(walk);
        }
        faces.push(CurvedFace {
            reversed,
            shape,
            surface,
            loops,
        });
    }
    Ok(Some(Curved {
        faces,
        edges,
        points,
        shapes,
    }))
}

/// One face to build: its surface, its rings over the sheet's edges (each
/// edge with the way it is walked, in the surface's own sense), and whether
/// it is turned over once built.
#[derive(Debug, Clone)]
pub(crate) struct SheetRings {
    pub surface: SurfaceGeometry,
    pub rings: Vec<Vec<(usize, bool)>>,
    pub reversed: bool,
}

/// An edge of the sheet: its ends, as indices of the sheet's points, and
/// its curve and range from the first to the second.
#[derive(Debug, Clone)]
pub(crate) struct SheetCurve {
    pub ends: (usize, usize),
    pub curve: Curve,
    pub range: (f64, f64),
}

/// What a sheet is built into: its vertices, edges and faces, each in the
/// sheet's order.
#[derive(Debug, Clone)]
pub(crate) struct Sheet {
    pub vertices: Vec<Shape>,
    pub edges: Vec<Shape>,
    pub faces: Vec<Shape>,
}

/// The faces of a sheet over shared vertices and edges, in the sheet's
/// order, each on its surface with the pcurves its edges need.
///
/// # Errors
///
/// As making the edges, wires and faces, and fitting a bare edge's pcurve.
pub(crate) fn build(
    model: &mut Model,
    points: &[Point],
    edges: &[SheetCurve],
    faces: &[SheetRings],
    tol: Tolerances,
) -> OgeomResult<Sheet> {
    build_with_widths(model, points, edges, faces, &[], tol)
}

/// [`build`], each edge given a width in `widths` (by the edges' order,
/// missing or nought for none) widened to it with its vertices before any
/// face fits its trim: a contact fitted to stand within that of a face it
/// cannot lie on exactly.
///
/// # Errors
///
/// As [`build`], and where a width is not a finite distance.
pub(crate) fn build_with_widths(
    model: &mut Model,
    points: &[Point],
    edges: &[SheetCurve],
    faces: &[SheetRings],
    widths: &[f64],
    tol: Tolerances,
) -> OgeomResult<Sheet> {
    let vertices: Vec<Shape> = points
        .iter()
        .map(|p| ogeom_algo::make_vertex(model, *p).shape)
        .collect();
    // Every widened edge's ends are widened first, so a fitted curve's ends
    // reach them, and so do the other edges meeting it there.
    for (k, e) in edges.iter().enumerate() {
        if let Some(&width) = widths.get(k)
            && width > 0.0
        {
            let wide = ogeom_core::Tolerance::new_in(width, tol)?;
            for shape in [&vertices[e.ends.0], &vertices[e.ends.1]] {
                model.widen(shape, wide)?;
            }
        }
    }
    let mut made = Vec::with_capacity(edges.len());
    for (k, e) in edges.iter().enumerate() {
        let (a, b) = e.ends;
        let wide = match widths.get(k) {
            Some(&width) if width > 0.0 => Some(ogeom_core::Tolerance::new_in(width, tol)?),
            _ => None,
        };
        let edge = ogeom_algo::make_edge_between(
            model,
            e.curve.clone(),
            e.range,
            &vertices[a],
            &vertices[b],
            tol,
        )?
        .shape;
        if let Some(wide) = wide {
            model.widen(&edge, wide)?;
        }
        made.push(edge);
    }
    let mut out = Vec::with_capacity(faces.len());
    for face in faces {
        let mut wires = Vec::with_capacity(face.rings.len());
        for ring in &face.rings {
            let walked: Vec<Shape> = ring
                .iter()
                .map(|(e, forward)| {
                    if *forward {
                        made[*e].clone()
                    } else {
                        made[*e].reversed()
                    }
                })
                .collect();
            wires.push(ogeom_algo::make_wire(model, &walked, tol)?.shape);
        }
        let mut built = ogeom_algo::make_face(model, face.surface.clone(), &wires, tol)?.shape;
        ogeom_algo::trimmed_or_fitted_where_bare(model, &built, tol)?;
        // A ring through a pole (a sphere's seam walked to it and back)
        // meets itself there in space but not in the chart: the face is
        // built again with the pole's degenerate edge closing it.
        let surface = model
            .node(&built)
            .and_then(|n| n.data().as_face())
            .map(|d| d.surface);
        if let Some(surface) = surface {
            let mut closed = closed_at_poles(model, surface, &wires, tol)?;
            // A ring fitted its seam on one column walks to the pole and
            // back on that column, so the chart meets itself there and no
            // run is missing. The seam given its second column, the pole's
            // run shows, and is sought again.
            if closed.is_none() {
                in_one_period(model, &built, tol)?;
                if seam_columns_split(model, &built, surface, tol)? {
                    closed = closed_at_poles(model, surface, &wires, tol)?;
                }
            }
            if let Some(closed) = closed {
                let wires = closed
                    .iter()
                    .map(|uses| Ok(ogeom_algo::make_wire(model, uses, tol)?.shape))
                    .collect::<OgeomResult<Vec<_>>>()?;
                built = ogeom_algo::make_face_on(model, surface, &wires, tol)?.shape;
            }
        }
        in_one_period(model, &built, tol)?;
        out.push(if face.reversed {
            built.reversed()
        } else {
            built
        });
    }
    Ok(Sheet {
        vertices,
        edges: made,
        faces: out,
    })
}

/// One edge of a curved sheet: its two ends (indices into the sheet's
/// points) and its curve with the range between them, or `None` for the
/// straight segment.
#[derive(Debug, Clone)]
pub(crate) struct SheetEdge {
    pub ends: (usize, usize),
    pub curve: Option<(Curve, (f64, f64))>,
}

/// One face of a curved sheet: its surface (`None` for the plane its ring
/// spans), its ring of edges each with the way it is walked, wound
/// counter-clockwise seen from outside the solid.
#[derive(Debug, Clone)]
pub(crate) struct SheetFace {
    pub surface: Option<SurfaceGeometry>,
    pub ring: Vec<(usize, bool)>,
    /// A ring per hole, wound the other way round.
    pub holes: Vec<Vec<(usize, bool)>>,
}

/// The faces of a sheet built over shared vertices and edges, in the
/// sheet's order, by [`build`]: each `None` curve the straight segment
/// between its ends, each `None` surface the plane its ring spans, each
/// face its one ring. The faces are left for the caller to assemble with
/// the rest.
///
/// # Errors
///
/// As [`build`], and
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// a planar ring spans no plane.
pub(crate) fn build_faces(
    model: &mut Model,
    points: &[Point],
    edges: &[SheetEdge],
    faces: &[SheetFace],
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    Ok(build_sheet(model, points, edges, faces, tol)?.faces)
}

/// Keep the shared edges too when a face must wait for a vertex trim.
pub(super) fn build_sheet(
    model: &mut Model,
    points: &[Point],
    edges: &[SheetEdge],
    faces: &[SheetFace],
    tol: Tolerances,
) -> OgeomResult<Sheet> {
    let curves = edges
        .iter()
        .map(|e| {
            let (a, b) = e.ends;
            Ok(match &e.curve {
                Some((curve, range)) => SheetCurve {
                    ends: e.ends,
                    curve: curve.clone(),
                    range: *range,
                },
                None => SheetCurve {
                    ends: e.ends,
                    curve: Curve::Line(ogeom_geom::LineCurve::segment(points[a], points[b], tol)?),
                    range: (0.0, points[a].distance(points[b])),
                },
            })
        })
        .collect::<OgeomResult<Vec<_>>>()?;
    let rings = faces
        .iter()
        .map(|face| {
            let surface = match &face.surface {
                Some(surface) => surface.clone(),
                None => {
                    let corners: Vec<Point> = face
                        .ring
                        .iter()
                        .map(|(e, forward)| {
                            let (a, b) = edges[*e].ends;
                            points[if *forward { a } else { b }]
                        })
                        .collect();
                    let mut n = Vector::ZERO;
                    for k in 1..corners.len().saturating_sub(1) {
                        n += (corners[k] - corners[0]).cross(corners[k + 1] - corners[0]);
                    }
                    let normal = ogeom_math::Direction::new(n, tol)?;
                    let x = ogeom_math::Direction::new(corners[1] - corners[0], tol)?;
                    let plane =
                        ogeom_math::Plane::new(ogeom_math::Frame::new(corners[0], normal, x, tol)?);
                    ogeom_geom::PlaneSurface::new(plane).into()
                }
            };
            Ok(SheetRings {
                surface,
                rings: std::iter::once(face.ring.clone())
                    .chain(face.holes.iter().cloned())
                    .collect(),
                reversed: false,
            })
        })
        .collect::<OgeomResult<Vec<_>>>()?;
    // A curve whose end stands off the point it was merged into (within the
    // sheet's reach, past the confusion distance: a face or strip set back to
    // a sliver, its two sides' points taken as one) is widened to that gap
    // with its ends, so it meets them.
    let widths = curves
        .iter()
        .map(|c| {
            let mut gap: f64 = 0.0;
            for (t, v) in [(c.range.0, c.ends.0), (c.range.1, c.ends.1)] {
                gap = gap.max(ogeom_geom::Curve3d::point_at(&c.curve, t, tol)?.distance(points[v]));
            }
            Ok(if gap > tol.confusion() {
                gap + tol.confusion()
            } else {
                0.0
            })
        })
        .collect::<OgeomResult<Vec<f64>>>()?;
    build_with_widths(model, points, &curves, &rings, &widths, tol)
}

/// Each ring of `face`, on a surface periodic in `u` or `v`, carried into
/// one period of its chart: each edge's pcurve on the face's surface
/// shifted by whole periods to start where the one before it ends. The
/// trims a face's edges are given are found one by one and may each land in
/// a period of their own (an arc read in the period before its neighbour's
/// line, a torus's ring a turn of the tube away from the meridian it meets);
/// the mesher forgives the jump, a point read inside the face in its chart
/// does not, nor does a boolean walking the rings in the chart.
///
/// An edge the ring walks twice, once each way, is a seam: its column
/// stands for both sides of the face, so it keeps its place in `u` and is
/// carried like any other edge along `v`, once. A ring round such a seam
/// goes once round the surface, so every other edge of it is carried into
/// the period starting at the seam's column, where the seam's two walks
/// can then be told apart (`ogeom_algo::join_seam_columns`).
fn in_one_period(model: &mut Model, face: &Shape, tol: Tolerances) -> OgeomResult<()> {
    use ogeom_geom::Surface as _;
    let Some(id) = model
        .node(face)
        .and_then(|n| n.data().as_face())
        .map(|d| d.surface)
    else {
        return Ok(());
    };
    let (period_u, period_v) = match model.geometry().surface(id) {
        Some(surface) => {
            let ((u0, u1), (v0, v1)) = surface.domain();
            (
                surface.is_periodic_u().then_some(u1 - u0),
                surface.is_periodic_v().then_some(v1 - v0),
            )
        }
        None => return Ok(()),
    };
    if period_u.is_none() && period_v.is_none() {
        return Ok(());
    }
    let turns = |last: Option<f64>, at: f64, period: Option<f64>| match (last, period) {
        (Some(last), Some(period)) => ((last - at) / period).round() * period,
        _ => 0.0,
    };
    for wire in ogeom_topo::explore(model, face, ogeom_topo::Filter::OfType(ShapeType::Wire))? {
        let walked = model.ordered_children_of(&wire)?;
        let mut last_u: Option<f64> = None;
        let mut last_v: Option<f64> = None;
        let mut carried: Vec<&Shape> = Vec::new();
        let mut columns: Vec<f64> = Vec::new();
        for e in &walked {
            let twice = walked.iter().filter(|w| w.is_same(e)).count() > 1;
            let Some((start, end)) = walk_ends(model, e, id, tol)? else {
                (last_u, last_v) = (None, None);
                continue;
            };
            // A seam's second walk finds it where its first left it.
            let again = carried.iter().any(|c| c.is_same(e));
            let shift = ogeom_math::Vector2::new(
                if twice {
                    0.0
                } else {
                    turns(last_u, start.x, period_u)
                },
                if again {
                    0.0
                } else {
                    turns(last_v, start.y, period_v)
                },
            );
            carried.push(e);
            if twice && !again && (start.x - end.x).abs() <= SEAM_COLUMN {
                columns.push(start.x);
            }
            last_u = (!twice).then_some(end.x + shift.x);
            last_v = Some(end.y + shift.y);
            shift_pcurve(model, e, id, shift, tol)?;
        }
        // The rest of a ring round one seam, into the period from its
        // column.
        let (Some(period), [column]) = (period_u, columns.as_slice()) else {
            continue;
        };
        for e in &walked {
            if walked.iter().filter(|w| w.is_same(e)).count() > 1 {
                continue;
            }
            let Some((start, end)) = walk_ends(model, e, id, tol)? else {
                continue;
            };
            let middle = f64::midpoint(start.x, end.x);
            let shift = -((middle - column) / period).floor() * period;
            shift_pcurve(model, e, id, ogeom_math::Vector2::new(shift, 0.0), tol)?;
        }
    }
    Ok(())
}

/// Each wire's edge uses with the pole runs put in where the chart breaks
/// at a pole ([`ogeom_algo::closed_at_poles`]), or `None` where no wire
/// needs one.
fn closed_at_poles(
    model: &mut Model,
    surface: ogeom_topo::SurfaceId,
    wires: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Vec<Shape>>>> {
    let mut closed = Vec::with_capacity(wires.len());
    let mut grew = false;
    for wire in wires {
        let uses = model.children_of(wire)?;
        let with_poles = ogeom_algo::closed_at_poles(model, surface, &uses, tol)?;
        grew |= with_poles.len() > uses.len();
        closed.push(with_poles);
    }
    Ok(grew.then_some(closed))
}

/// Each edge a ring of `face` walks twice, once each way, standing on one
/// column of a chart closed in `u`, made a seam with a column for each walk
/// where the two walks meet their neighbours a period apart: each walk
/// takes the copy of the column, a whole number of periods over, that ends
/// where the use before it ends, or else starts where the one after it
/// starts. Whether any edge was made a seam.
///
/// Only the face walks such an edge, so changing it reaches no other face.
fn seam_columns_split(
    model: &mut Model,
    face: &Shape,
    surface: ogeom_topo::SurfaceId,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Surface as _;
    let Some(period) = model.geometry().surface(surface).and_then(|s| {
        let ((u0, u1), _) = s.domain();
        s.is_periodic_u().then_some(u1 - u0)
    }) else {
        return Ok(false);
    };
    let mut split = false;
    for wire in ogeom_topo::explore(model, face, ogeom_topo::Filter::OfType(ShapeType::Wire))? {
        let walked = model.ordered_children_of(&wire)?;
        let n = walked.len();
        for (i, edge) in walked.iter().enumerate() {
            let walks: Vec<usize> = (0..n).filter(|k| walked[*k].is_same(edge)).collect();
            let [first, second] = walks[..] else {
                continue;
            };
            if i != first || walked[first].orientation() == walked[second].orientation() {
                continue;
            }
            let Some((curve, _)) = one_pcurve(model, edge, surface) else {
                continue;
            };
            let Some((start, end)) = walk_ends(model, edge, surface, tol)? else {
                continue;
            };
            if (start.x - end.x).abs() > SEAM_COLUMN {
                continue;
            }
            let mut shifts = [0.0; 2];
            let mut found = [false; 2];
            for (slot, k) in [first, second].into_iter().enumerate() {
                let Some((from, to)) = walk_ends(model, &walked[k], surface, tol)? else {
                    continue;
                };
                let before = &walked[(k + n - 1) % n];
                let after = &walked[(k + 1) % n];
                let met = if before.is_same(edge) {
                    None
                } else {
                    walk_ends(model, before, surface, tol)?.map(|(_, end)| end.x - from.x)
                };
                let met = match met {
                    Some(met) => Some(met),
                    None if !after.is_same(edge) => {
                        walk_ends(model, after, surface, tol)?.map(|(start, _)| start.x - to.x)
                    }
                    None => None,
                };
                if let Some(met) = met {
                    shifts[slot] = (met / period).round() * period;
                    found[slot] = true;
                }
            }
            if found != [true, true] || (shifts[0] - shifts[1]).abs() < 0.5 * period {
                continue;
            }
            let Some(column) = model.geometry().pcurve(curve).cloned() else {
                continue;
            };
            let mut copy = |shift: f64| -> OgeomResult<ogeom_topo::PCurveId> {
                let moved = column.transformed(
                    &ogeom_math::Transform2::translation(ogeom_math::Vector2::new(shift, 0.0)),
                    tol,
                )?;
                Ok(model.geometry_mut().add_pcurve(moved))
            };
            let forward_first = walked[first].orientation() == Orientation::Forward;
            let (forward, reversed) = if forward_first {
                (copy(shifts[0])?, copy(shifts[1])?)
            } else {
                (copy(shifts[1])?, copy(shifts[0])?)
            };
            let Some(ogeom_topo::NodeData::Edge(data)) = model.node_mut(edge).map(|n| n.data_mut())
            else {
                continue;
            };
            for r in &mut data.representations {
                if let ogeom_topo::EdgeRepr::PCurve {
                    surface: s,
                    location,
                    range,
                    ..
                } = r
                    && *s == surface
                {
                    *r = ogeom_topo::EdgeRepr::Seam {
                        forward,
                        reversed,
                        surface,
                        location: location.clone(),
                        range: *range,
                    };
                    split = true;
                    break;
                }
            }
        }
    }
    Ok(split)
}

/// How far apart in `u` a seam's ends may stand and the seam still be one
/// column of the chart.
const SEAM_COLUMN: f64 = 1e-9;

/// Where the walk of `edge` starts and ends on its one pcurve on `surface`,
/// or `None` where it has none there, or more than one.
fn walk_ends(
    model: &Model,
    edge: &Shape,
    surface: ogeom_topo::SurfaceId,
    tol: Tolerances,
) -> OgeomResult<Option<(ogeom_math::Point2, ogeom_math::Point2)>> {
    use ogeom_geom::Curve2d as _;
    let Some((curve, range)) = one_pcurve(model, edge, surface) else {
        return Ok(None);
    };
    let Some(pcurve) = model.geometry().pcurve(curve) else {
        return Ok(None);
    };
    let (a, b) = (
        pcurve.point_at(range.0, tol)?,
        pcurve.point_at(range.1, tol)?,
    );
    Ok(Some(if edge.orientation() == Orientation::Reversed {
        (b, a)
    } else {
        (a, b)
    }))
}

/// The one pcurve `edge` holds on `surface`, and its range.
fn one_pcurve(
    model: &Model,
    edge: &Shape,
    surface: ogeom_topo::SurfaceId,
) -> Option<(ogeom_topo::PCurveId, (f64, f64))> {
    let data = model.node(edge).and_then(|n| n.data().as_edge())?;
    let on: Vec<(ogeom_topo::PCurveId, (f64, f64))> = data
        .representations
        .iter()
        .filter_map(|r| match r {
            ogeom_topo::EdgeRepr::PCurve {
                curve,
                surface: s,
                range,
                ..
            } if *s == surface => Some((*curve, *range)),
            _ => None,
        })
        .collect();
    match on[..] {
        [one] => Some(one),
        _ => None,
    }
}

/// `edge`'s one pcurve on `surface` moved by `shift`, where it is not
/// nought.
fn shift_pcurve(
    model: &mut Model,
    edge: &Shape,
    surface: ogeom_topo::SurfaceId,
    shift: ogeom_math::Vector2,
    tol: Tolerances,
) -> OgeomResult<()> {
    if shift.x == 0.0 && shift.y == 0.0 {
        return Ok(());
    }
    let Some((curve, _)) = one_pcurve(model, edge, surface) else {
        return Ok(());
    };
    let Some(pcurve) = model.geometry().pcurve(curve).cloned() else {
        return Ok(());
    };
    let moved = pcurve.transformed(&ogeom_math::Transform2::translation(shift), tol)?;
    let fresh = model.geometry_mut().add_pcurve(moved);
    let Some(ogeom_topo::NodeData::Edge(data)) = model.node_mut(edge).map(|n| n.data_mut()) else {
        return Ok(());
    };
    for r in &mut data.representations {
        if let ogeom_topo::EdgeRepr::PCurve {
            curve: c,
            surface: s,
            ..
        } = r
            && *s == surface
            && *c == curve
        {
            *c = fresh;
        }
    }
    Ok(())
}

/// `solid` read and built back face for face from what was read: the same
/// solid on new nodes, and the history from its faces, edges and vertices
/// to theirs.
///
/// # Errors
///
/// As [`read`] and [`build`], and as making the shell and solid.
#[cfg(test)]
pub(crate) fn rebuilt(
    model: &mut Model,
    solid: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<ogeom_algo::Built>> {
    let Some(read) = read(model, solid, tol)? else {
        return Ok(None);
    };
    let mut ids: Vec<Id> = read.points.keys().copied().collect();
    ids.sort_unstable();
    let index: FastMap<Id, usize> = ids.iter().enumerate().map(|(i, v)| (*v, i)).collect();
    let points: Vec<Point> = ids.iter().map(|v| read.points[v]).collect();
    let mut edge_ids: Vec<Id> = read.edges.keys().copied().collect();
    edge_ids.sort_unstable();
    let edge_index: FastMap<Id, usize> =
        edge_ids.iter().enumerate().map(|(i, e)| (*e, i)).collect();
    let edges: Vec<SheetCurve> = edge_ids
        .iter()
        .map(|e| {
            let edge = &read.edges[e];
            SheetCurve {
                ends: (index[&edge.ends.0], index[&edge.ends.1]),
                curve: edge.curve.clone(),
                range: edge.range,
            }
        })
        .collect();
    // A face reversed in the solid reads each edge walked the other way,
    // its loops in their stored order: on its surface's own sense each walk
    // turns back.
    let faces: Vec<SheetRings> = read
        .faces
        .iter()
        .map(|f| SheetRings {
            surface: f.surface.clone(),
            rings: f
                .loops
                .iter()
                .map(|l| {
                    l.iter()
                        .map(|(e, w)| (edge_index[e], *w != f.reversed))
                        .collect()
                })
                .collect(),
            reversed: f.reversed,
        })
        .collect();
    let sheet = build(model, &points, &edges, &faces, tol)?;
    let shell = ogeom_algo::make_shell(model, &sheet.faces)?.shape;
    let solid_out = ogeom_algo::make_solid(model, &[shell])?.shape;
    let mut history = ogeom_algo::History::new();
    for (f, b) in read.faces.iter().zip(&sheet.faces) {
        history.modify(&f.shape, b.clone());
    }
    for (e, b) in edge_ids.iter().zip(&sheet.edges) {
        history.modify(&read.edges[e].shape, b.clone());
    }
    for (v, b) in ids.iter().zip(&sheet.vertices) {
        history.modify(&read.shapes[v], b.clone());
    }
    Ok(Some(ogeom_algo::Built::new(solid_out, history)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "test code")]
    use super::{SheetEdge, SheetFace, build_faces};
    use ogeom_core::Tolerances;
    use ogeom_geom::{CircleCurve, Curve, CylinderSurface, LineCurve, SurfaceGeometry};
    use ogeom_math::{Circle, Cylinder, Direction, Frame, Point, Vector};
    use ogeom_topo::{Model, ShapeType, explore_unique};

    const T: Tolerances = Tolerances::millimetres();

    /// A drum of radius 2 and height 3 as a sheet: two discs, and the
    /// wall's ring the bottom circle, the seam up, the top circle back and
    /// the seam down.
    #[test]
    fn a_sheet_with_a_seam_and_closed_edges_builds_a_drum() {
        let frame = |z: f64| {
            Frame::new(
                Point::new(0.0, 0.0, z),
                Direction::new(Vector::new(0.0, 0.0, 1.0), T).unwrap(),
                Direction::new(Vector::new(1.0, 0.0, 0.0), T).unwrap(),
                T,
            )
            .unwrap()
        };
        let circle =
            |z: f64| Curve::Circle(CircleCurve::new(Circle::new(frame(z), 2.0, T).unwrap()));
        let points = vec![Point::new(2.0, 0.0, 0.0), Point::new(2.0, 0.0, 3.0)];
        let tau = core::f64::consts::TAU;
        let edges = vec![
            SheetEdge {
                ends: (0, 0),
                curve: Some((circle(0.0), (0.0, tau))),
            },
            SheetEdge {
                ends: (1, 1),
                curve: Some((circle(3.0), (0.0, tau))),
            },
            SheetEdge {
                ends: (0, 1),
                curve: Some((
                    Curve::Line(LineCurve::segment(points[0], points[1], T).unwrap()),
                    (0.0, 3.0),
                )),
            },
        ];
        let wall: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(frame(0.0), 2.0, T).unwrap(), (0.0, 3.0))
                .unwrap()
                .into();
        // The bottom disc's plane faces into the drum: built on its natural
        // side, then turned over below.
        let disc = |z: f64| -> SurfaceGeometry {
            ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(frame(z))).into()
        };
        let faces = vec![
            SheetFace {
                surface: Some(disc(0.0)),
                ring: vec![(0, true)],
                holes: Vec::new(),
            },
            SheetFace {
                surface: Some(disc(3.0)),
                ring: vec![(1, true)],
                holes: Vec::new(),
            },
            SheetFace {
                surface: Some(wall),
                ring: vec![(0, true), (2, true), (1, false), (2, false)],
                holes: Vec::new(),
            },
        ];
        let mut m = Model::new();
        let mut built = build_faces(&mut m, &points, &edges, &faces, T).unwrap();
        built[0] = built[0].reversed();
        let shell = ogeom_algo::make_shell(&mut m, &built).unwrap().shape;
        let solid = ogeom_algo::make_solid(&mut m, &[shell]).unwrap().shape;
        let found = ogeom_algo::check(&m, &solid, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        let v = ogeom_algo::volume_properties(
            &m,
            &solid,
            ogeom_mesh::Deflection {
                chord: 1e-5,
                ..ogeom_mesh::Deflection::default()
            },
            T,
        )
        .unwrap()
        .mass;
        assert!((v - core::f64::consts::PI * 4.0 * 3.0).abs() < 1e-6, "{v}");
    }

    fn volume(m: &Model, s: &ogeom_topo::Shape) -> f64 {
        ogeom_algo::volume_properties(
            m,
            s,
            ogeom_mesh::Deflection {
                chord: 1e-5,
                ..ogeom_mesh::Deflection::default()
            },
            T,
        )
        .unwrap()
        .mass
    }

    /// Read and built back face for face, a solid is the same solid: valid,
    /// its volume to the bit's neighbourhood, its faces on the same
    /// surfaces.
    fn round_trips(m: &mut Model, s: &ogeom_topo::Shape) {
        let before = volume(m, s);
        let built = super::rebuilt(m, s, T).unwrap().unwrap();
        let found = ogeom_algo::check(m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        let after = volume(m, &built.shape);
        assert!(
            (after - before).abs() <= before * 1e-9,
            "{after} against {before}"
        );
        for kind in [ShapeType::Face, ShapeType::Edge, ShapeType::Vertex] {
            let made = explore_unique(m, &built.shape, kind).unwrap();
            for x in explore_unique(m, s, kind).unwrap() {
                let images = built.history.trace(&x);
                assert_eq!(images.len(), 1, "{kind:?}");
                assert!(made.iter().any(|y| y.is_same(&images[0])), "{kind:?}");
            }
        }
    }

    /// A cylinder (seam and closed rims), a cone, a box with a hole drilled
    /// through it (a face with a hole, a bore's wall) and a box with a boss
    /// on it read and build back whole.
    #[test]
    fn curved_solids_read_and_build_back_whole() {
        let mut m = Model::new();
        let drum = ogeom_algo::make_cylinder(&mut m, Frame::WORLD, 2.0, 3.0, T)
            .unwrap()
            .shape;
        round_trips(&mut m, &drum);
        let cone = ogeom_algo::make_cone(&mut m, Frame::WORLD, 3.0, 1.0, 4.0, T)
            .unwrap()
            .shape;
        round_trips(&mut m, &cone);
        let block = ogeom_algo::make_box(&mut m, Frame::WORLD, (10.0, 8.0, 4.0), T)
            .unwrap()
            .shape;
        let at = |x: f64, y: f64, z: f64| {
            Frame::new(
                Point::new(x, y, z),
                Direction::new(Vector::new(0.0, 0.0, 1.0), T).unwrap(),
                Direction::new(Vector::new(1.0, 0.0, 0.0), T).unwrap(),
                T,
            )
            .unwrap()
        };
        let bore = ogeom_algo::make_cylinder(&mut m, at(5.0, 4.0, -1.0), 1.5, 6.0, T)
            .unwrap()
            .shape;
        let holed = ogeom_bool::cut(&mut m, &block, &bore, T).unwrap().shape;
        round_trips(&mut m, &holed);
        let boss = ogeom_algo::make_cylinder(&mut m, at(5.0, 4.0, 4.0), 1.5, 2.0, T)
            .unwrap()
            .shape;
        let bossed = ogeom_bool::fuse(&mut m, &block, &boss, T).unwrap().shape;
        round_trips(&mut m, &bossed);
    }

    /// A 10 cube with its top front edge rounded at 2, built from a sheet:
    /// six planar faces, the cylinder strip between the contact lines and
    /// the two arcs ending it. Valid, and the cube less the round's
    /// section (`(1 - pi/4) r^2`) along its 10.
    #[test]
    fn a_sheet_with_a_cylinder_strip_builds_the_rounded_cube() {
        let p = |x: f64, y: f64, z: f64| Point::new(x, y, z);
        let points = vec![
            p(0.0, 0.0, 0.0),
            p(10.0, 0.0, 0.0),
            p(10.0, 10.0, 0.0),
            p(0.0, 10.0, 0.0),
            p(0.0, 0.0, 8.0),
            p(10.0, 0.0, 8.0),
            p(10.0, 2.0, 10.0),
            p(0.0, 2.0, 10.0),
            p(10.0, 10.0, 10.0),
            p(0.0, 10.0, 10.0),
        ];
        let arc = |x: f64| -> Curve {
            let frame = Frame::new(
                p(x, 2.0, 8.0),
                Direction::new(Vector::new(-1.0, 0.0, 0.0), T).unwrap(),
                Direction::new(Vector::new(0.0, -1.0, 0.0), T).unwrap(),
                T,
            )
            .unwrap();
            Curve::Circle(ogeom_geom::CircleCurve::new(
                Circle::new(frame, 2.0, T).unwrap(),
            ))
        };
        let line = |a: usize, b: usize| SheetEdge {
            ends: (a, b),
            curve: None,
        };
        let edges = vec![
            line(0, 1), // 0
            line(1, 2), // 1
            line(2, 3), // 2
            line(3, 0), // 3
            line(0, 4), // 4
            line(1, 5), // 5
            line(2, 8), // 6
            line(3, 9), // 7
            line(4, 5), // 8: the front contact
            line(7, 6), // 9: the top contact
            line(6, 8), // 10
            line(8, 9), // 11
            line(9, 7), // 12
            SheetEdge {
                ends: (4, 7),
                curve: Some((arc(0.0), (0.0, std::f64::consts::FRAC_PI_2))),
            }, // 13
            SheetEdge {
                ends: (5, 6),
                curve: Some((arc(10.0), (0.0, std::f64::consts::FRAC_PI_2))),
            }, // 14
        ];
        let plane = |ring: Vec<(usize, bool)>| SheetFace {
            surface: None,
            ring,
            holes: Vec::new(),
        };
        let axis = Frame::new(
            p(0.0, 2.0, 8.0),
            Direction::new(Vector::new(1.0, 0.0, 0.0), T).unwrap(),
            Direction::new(Vector::new(0.0, -1.0, 0.0), T).unwrap(),
            T,
        )
        .unwrap();
        let cylinder =
            ogeom_geom::CylinderSurface::new(Cylinder::new(axis, 2.0, T).unwrap(), (-1.0, 11.0))
                .unwrap();
        let faces = vec![
            plane(vec![(3, false), (2, false), (1, false), (0, false)]), // bottom
            plane(vec![(9, true), (10, true), (11, true), (12, true)]),  // top
            plane(vec![(0, true), (5, true), (8, false), (4, false)]),   // front
            plane(vec![(7, true), (11, false), (6, false), (2, true)]),  // back
            plane(vec![
                (4, true),
                (13, true),
                (12, false),
                (7, false),
                (3, true),
            ]), // left
            plane(vec![
                (1, true),
                (6, true),
                (10, false),
                (14, false),
                (5, false),
            ]), // right
            SheetFace {
                surface: Some(SurfaceGeometry::Cylinder(cylinder)),
                ring: vec![(8, true), (14, true), (9, false), (13, false)],
                holes: Vec::new(),
            },
        ];
        let mut m = Model::new();
        let built = build_faces(&mut m, &points, &edges, &faces, T).unwrap();
        let shell = ogeom_algo::make_shell(&mut m, &built).unwrap().shape;
        let solid = ogeom_algo::make_solid(&mut m, &[shell]).unwrap().shape;
        let found = ogeom_algo::check(&m, &solid, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        let volume = ogeom_algo::volume_properties(
            &m,
            &solid,
            ogeom_mesh::Deflection {
                chord: 1e-5,
                ..ogeom_mesh::Deflection::default()
            },
            T,
        )
        .unwrap()
        .mass;
        let want = 1000.0 - (1.0 - std::f64::consts::FRAC_PI_4) * 4.0 * 10.0;
        assert!((volume - want).abs() < 1e-6, "{volume} against {want}");
    }
}
