//! A section carried along a spine by translation alone.
//!
//! Every point of the section runs along its own copy of the spine, so each
//! edge of the section sweeps the surface `e(u) + c(v) - c(start)`. For
//! rational B-splines that sum is itself a tensor-product rational
//! B-spline, exactly: control points `E_i + C_j` less the start, weights
//! `w_i v_j`, since the product of the two denominators is the tensor
//! product of their weights. Nothing is fitted. The section's vertices run
//! along translated copies of the spine, which the side faces share, and
//! the section and its copy at the spine's end cap the ends.

use ogeom_core::{Exact, FastMap, Predicates as _, Sign};

use ogeom_algo::{Built, make_edge_between, make_face_on, make_shell, make_solid, make_vertex};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Transformable as _;
use ogeom_geom::{BSplineCurve, BSplineSurface, Curve, Curve3d as _, Line2d, PlaneSurface};
use ogeom_math::{
    Axis2, ControlGrid, Direction, Direction2, Frame, Plane, Point, Point2, Vector, Vector2,
    Weighted,
};
use ogeom_topo::{EdgeRepr, Location, Model, Orientation, Shape, ShapeType, TShapeId};

/// A section edge, placed and spelt as a B-spline over its own parameter.
struct SectionEdge {
    /// The occurrence in its ring, for the direction it is walked.
    occurrence: Shape,
    spline: BSplineCurve,
    /// The stored edge's start and end vertices.
    ends: (Shape, Shape),
}

/// Sweep `profile` along `spine`, carried by translation: the section keeps
/// the orientation it has at the spine's start all the way.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// profile is not a planar face or closed wire through the spine's start,
/// the spine is not an edge or wire, or the spine crosses the section's
/// plane one way and back the other, sweeping through itself.
pub(crate) fn fixed_pipe(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let rings: Vec<Shape> = match model.kind_of(profile)? {
        // The outer ring first, as the face stores it, each walked under
        // the face's sense: the walk of a reversed face lists its holes
        // first.
        ShapeType::Face => model.children_of(profile)?,
        ShapeType::Wire => vec![profile.clone()],
        _ => ogeom_bail!(Construction, "a pipe sweeps a planar face or wire"),
    };
    let mut section: Vec<Vec<SectionEdge>> = Vec::with_capacity(rings.len());
    for ring in &rings {
        let mut edges = Vec::new();
        for occurrence in model.ordered_children_of(ring)? {
            edges.push(section_edge(model, &occurrence, tol)?);
        }
        section.push(edges);
    }
    let normal = section_normal(&section, tol)?;

    let legs: Vec<Shape> = match model.kind_of(spine)? {
        ShapeType::Edge => vec![spine.clone()],
        ShapeType::Wire => model.ordered_children_of(spine)?,
        _ => ogeom_bail!(Construction, "a spine is an edge or a wire"),
    };
    let mut start: Option<Point> = None;
    let mut pieces = Vec::with_capacity(legs.len());
    for leg in &legs {
        let (spline, from_start) = leg_spline(model, leg, tol)?;
        let (a, b) = spline.domain();
        let (v_start, v_end) = if from_start { (a, b) } else { (b, a) };
        let origin = if let Some(origin) = start {
            origin
        } else {
            let origin = spline.point_at(v_start, tol)?;
            // The caps pass through the spine ends, but their edges are
            // translated from the section. A normal gap survives every
            // translation and must fit the edges' own tolerance.
            let on_section = section[0][0].spline.start(tol)?;
            if normal.dot(origin - on_section).abs() > tol.confusion() {
                ogeom_bail!(
                    Construction,
                    "the profile does not sit at the spine's start"
                );
            }
            start = Some(origin);
            origin
        };
        pieces.push(leg_solid(
            model,
            &section,
            normal,
            &spline,
            (v_start, v_end),
            origin,
            tol,
        )?);
    }
    let mut runs = pieces;
    while runs.len() > 1 {
        let tail = runs.split_off(1);
        let mut joined = runs.remove(0);
        for next in tail {
            joined = ogeom_bool::fuse(model, &joined, &next, tol)?.shape;
        }
        runs = vec![joined];
    }
    let Some(solid) = runs.pop() else {
        ogeom_bail!(Construction, "a spine of no edges carries nothing");
    };
    let mut history = ogeom_algo::History::new();
    history.generate(spine, solid.clone());
    history.generate(profile, solid.clone());
    Ok(Built::new(solid, history))
}

/// A section edge's curve, placed where the occurrence stands, as a spline.
fn section_edge(model: &Model, occurrence: &Shape, tol: Tolerances) -> OgeomResult<SectionEdge> {
    let Some(data) = model.node(occurrence).and_then(|n| n.data().as_edge()) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        ogeom_bail!(Construction, "a section edge has no curve");
    };
    let Some(geometry) = model.geometry().curve(*curve) else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };
    let placed = geometry.transformed(&occurrence.transform(model.datums())?, tol)?;
    let spline = placed.to_bspline_over(*range, tol)?;
    let bounds = model.children_of(&stored(occurrence))?;
    let (Some(first), Some(last)) = (bounds.first(), bounds.last()) else {
        ogeom_bail!(Construction, "a section edge has no vertices");
    };
    Ok(SectionEdge {
        occurrence: occurrence.clone(),
        spline,
        ends: (first.clone(), last.clone()),
    })
}

/// A spine edge as a spline, and whether its occurrence walks it from its
/// spline's start.
fn leg_spline(model: &Model, leg: &Shape, tol: Tolerances) -> OgeomResult<(BSplineCurve, bool)> {
    let Some(data) = model.node(leg).and_then(|n| n.data().as_edge()) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        ogeom_bail!(Construction, "a spine edge has no curve");
    };
    let Some(geometry) = model.geometry().curve(*curve) else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };
    let placed = geometry.transformed(&leg.transform(model.datums())?, tol)?;
    Ok((
        placed.to_bspline_over(*range, tol)?,
        leg.orientation() != Orientation::Reversed,
    ))
}

/// The occurrence in its stored direction.
fn stored(shape: &Shape) -> Shape {
    if shape.orientation() == Orientation::Reversed {
        shape.reversed()
    } else {
        shape.clone()
    }
}

/// The normal about which the section's outer ring runs anticlockwise:
/// the material of the section lies to the left of every ring's walk
/// about it.
fn section_normal(section: &[Vec<SectionEdge>], tol: Tolerances) -> OgeomResult<Vector> {
    let Some(outer) = section.first() else {
        ogeom_bail!(Construction, "a section with no ring bounds nothing");
    };
    let mut points = Vec::new();
    for edge in outer {
        let (a, b) = edge.spline.domain();
        let (t0, t1) = if edge.occurrence.orientation() == Orientation::Reversed {
            (b, a)
        } else {
            (a, b)
        };
        for k in 0..16 {
            let t = t0 + (t1 - t0) * f64::from(k) / 16.0;
            points.push(edge.spline.point_at(t, tol)?);
        }
    }
    // Newell's normal: twice the ring's vector area, summed about the
    // ring's first point. The sum is the same about any point, and about a
    // far one it is a difference of huge products.
    let Some(&anchor) = points.first() else {
        ogeom_bail!(Construction, "the section's ring has no edge");
    };
    let mut n = Vector::ZERO;
    for (k, p) in points.iter().enumerate() {
        let q = points[(k + 1) % points.len()];
        n += (*p - anchor).cross(q - anchor);
    }
    if n.magnitude() <= tol.confusion() {
        ogeom_bail!(Construction, "the section encloses no area");
    }
    Ok(n / n.magnitude())
}

/// `spline` moved by `by`: the same parameter and weights.
fn moved(spline: &BSplineCurve, by: Vector, tol: Tolerances) -> OgeomResult<BSplineCurve> {
    let control = spline
        .control_points()
        .iter()
        .map(|c| Weighted::new(c.point() + by, c.weight, tol))
        .collect::<OgeomResult<Vec<_>>>()?;
    BSplineCurve::rational(spline.knots().clone(), control)
}

/// The surface `edge(u) + spine(v) - origin`, exactly.
fn swept(
    edge: &BSplineCurve,
    spine: &BSplineCurve,
    origin: Point,
    tol: Tolerances,
) -> OgeomResult<BSplineSurface> {
    let mut grid = Vec::with_capacity(edge.control_points().len() * spine.control_points().len());
    for e in edge.control_points() {
        for c in spine.control_points() {
            let at = e.point() + (c.point() - origin);
            grid.push(Weighted::new(at, e.weight * c.weight, tol)?);
        }
    }
    let (nu, nv) = (edge.control_points().len(), spine.control_points().len());
    BSplineSurface::rational(
        edge.knots().clone(),
        spine.knots().clone(),
        ControlGrid::new(grid, nu, nv)?,
    )
}

/// A straight pcurve through `from` along `along`, parameterized as the
/// edge it describes over `range`.
fn chart_line(
    from: Point2,
    along: Vector2,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<ogeom_geom::PlanarCurve> {
    Ok(Line2d::over(
        Axis2::new(from, Direction2::new(along, tol)?),
        range.0,
        range.1,
    )?
    .into())
}

/// Does the tangent ever point through the section in `normal`'s sense?
/// `c` holds its Bernstein coefficients up to a positive scalar factor.
/// Only endpoints are witnesses: an interior coefficient can point back
/// while the entire curve runs forward.
fn crosses(c: &[Vector], normal: Vector, angular: f64, depth: u32) -> OgeomResult<bool> {
    let across = |v: Vector| v.dot(normal) > angular * v.magnitude();
    if across(c[0]) || across(c[c.len() - 1]) {
        return Ok(true);
    }
    if c.iter().all(|v| v.dot(normal) <= 0.0) || c.iter().all(|&v| v == c[0]) {
        return Ok(false);
    }
    // A cubic can stop at a non-dyadic parameter without reversing.
    // Its projected quadratic is [1-t, t] M [1-t, t]ᵀ. A negative
    // semidefinite M rules out a crossing even at a double root, where
    // halving alone never separates the control polygon from zero.
    if let [first, middle, last] = c {
        let (a, b, d) = (first.dot(normal), middle.dot(normal), last.dot(normal));
        if a <= 0.0 && d <= 0.0 && Exact::orient2d([0.0, 0.0], [a, b], [b, d]) != Sign::Negative {
            return Ok(false);
        }
    }
    // For any unit e, v.e <= |v|. A linear bound on all coefficients
    // holds throughout their convex hull, including a grazing endpoint.
    let v = c[0];
    let length = v.magnitude();
    if length > 0.0 {
        let e = v / length;
        if c.iter().all(|v| v.dot(normal) <= angular * v.dot(e)) {
            return Ok(false);
        }
    }
    // Stop at the resolution of a unit span. An inconclusive bound is
    // not evidence that the spine stays on one side.
    if depth == f64::MANTISSA_DIGITS {
        ogeom_bail!(
            NotDone,
            "cannot resolve a fixed spine's crossing of the section plane"
        );
    }
    let (left, right) = crate::bernstein::split(c, 0.5);
    Ok(crosses(&left, normal, angular, depth + 1)? || crosses(&right, normal, angular, depth + 1)?)
}

/// Which way the leg crosses the section in increasing parameter order.
fn crossing_along(spine: &BSplineCurve, normal: Vector, tol: Tolerances) -> OgeomResult<bool> {
    let mut ahead = false;
    let mut behind = false;
    let mut record = |tangent: &[Vector]| -> OgeomResult<()> {
        ahead = ahead || crosses(tangent, normal, tol.angular(), 0)?;
        behind = behind || crosses(tangent, -normal, tol.angular(), 0)?;
        if ahead && behind {
            ogeom_bail!(
                Construction,
                "the spine crosses the section's plane one way and back the \
                 other; the fixed section would sweep through itself"
            );
        }
        Ok(())
    };
    if spine.knots().degree() == 1 {
        // Even with unequal weights each span is a straight segment.
        for pair in spine.control_points().windows(2) {
            record(&[pair[1].point() - pair[0].point()])?;
        }
    } else {
        for (_, poles) in
            ogeom_math::bspline::to_bezier_segments(spine.knots(), spine.control_points(), tol)?
        {
            // Weights in geometric progression only change the parameter
            // to rt/(1-t+rt), r their common ratio. Keep the lower degree
            // tangent and its multiple roots rather than expanding it.
            let polynomial = !spine.is_rational()
                || poles.windows(3).all(|p| {
                    Exact::are_collinear(
                        [0.0, 0.0],
                        [p[0].weight, p[1].weight],
                        [p[1].weight, p[2].weight],
                    )
                });
            let tangent: Vec<Vector> = if !polynomial {
                // Let L and R be the homogeneous curves dropping the last
                // and first pole. The quotient rule for (1-t)L + tR gives
                // degree times (R.xyz L.w - L.xyz R.w) / weight².
                crate::bernstein::product(&poles[..poles.len() - 1], &poles[1..], |l, r| {
                    (r.point() - l.point()) * (l.weight * r.weight)
                })
            } else {
                poles
                    .windows(2)
                    .map(|p| p[1].point() - p[0].point())
                    .collect()
            };
            record(&tangent)?;
        }
    }
    if !ahead && !behind {
        ogeom_bail!(
            Construction,
            "the spine runs in the section's plane; a fixed section carried \
             along it sweeps no volume"
        );
    }
    Ok(ahead)
}

/// One spine edge's solid: the section's sides swept along it, capped by
/// the section where the edge starts and where it ends.
fn leg_solid(
    model: &mut Model,
    section: &[Vec<SectionEdge>],
    normal: Vector,
    spine: &BSplineCurve,
    (v_start, v_end): (f64, f64),
    origin: Point,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let spine_range = spine.domain();
    let (to_start, to_end) = (
        spine.point_at(v_start, tol)? - origin,
        spine.point_at(v_end, tol)? - origin,
    );
    let crosses_along = crossing_along(spine, normal, tol)?;
    let forward = (v_end > v_start) == crosses_along;

    // The section's vertices at both ends, and the rail each runs along.
    struct Rail {
        start: Shape,
        end: Shape,
        edge: Shape,
    }
    // Adjacent edges share a rail, but two placements of the same hole do not.
    let mut rails: FastMap<(TShapeId, &Location), Rail> = FastMap::default();
    for edge in section.iter().flatten() {
        for vertex in [&edge.ends.0, &edge.ends.1] {
            let key = (vertex.node(), vertex.location());
            if rails.contains_key(&key) {
                continue;
            }
            let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
                ogeom_bail!(Dangling, "vertex is not in this model");
            };
            let at = vertex.transform(model.datums())?.apply(data.point);
            let start = make_vertex(model, at + to_start).shape;
            let end = make_vertex(model, at + to_end).shape;
            let path = moved(spine, at - origin, tol)?;
            let (low, high) = if v_start <= v_end {
                (&start, &end)
            } else {
                (&end, &start)
            };
            let edge =
                make_edge_between(model, Curve::from(path), spine_range, low, high, tol)?.shape;
            rails.insert(key, Rail { start, end, edge });
        }
    }

    // The section's edges moved to both ends, shared by caps and sides.
    let mut start_rings: Vec<Vec<Shape>> = Vec::with_capacity(section.len());
    let mut end_rings: Vec<Vec<Shape>> = Vec::with_capacity(section.len());
    let mut faces: Vec<Shape> = Vec::new();
    for ring in section {
        let (mut starts, mut ends) = (Vec::new(), Vec::new());
        for edge in ring {
            let range = edge.spline.domain();
            let rail_a = &rails[&(edge.ends.0.node(), edge.ends.0.location())];
            let rail_b = &rails[&(edge.ends.1.node(), edge.ends.1.location())];
            let at_start = make_edge_between(
                model,
                Curve::from(moved(&edge.spline, to_start, tol)?),
                range,
                &rail_a.start,
                &rail_b.start,
                tol,
            )?
            .shape;
            let at_end = make_edge_between(
                model,
                Curve::from(moved(&edge.spline, to_end, tol)?),
                range,
                &rail_a.end,
                &rail_b.end,
                tol,
            )?
            .shape;

            // The side: bounded by the edge at both ends and the two rails,
            // every pcurve a line of the surface's own chart.
            let surface = swept(&edge.spline, spine, origin, tol)?;
            let surface_id = model.geometry_mut().add_surface(surface.clone().into());
            let identity = Location::identity();
            ogeom_algo::attach_pcurve(
                model,
                &at_start,
                chart_line(
                    Point2::new(0.0, v_start),
                    Vector2::new(1.0, 0.0),
                    range,
                    tol,
                )?,
                surface_id,
                identity.clone(),
                range,
            )?;
            ogeom_algo::attach_pcurve(
                model,
                &at_end,
                chart_line(Point2::new(0.0, v_end), Vector2::new(1.0, 0.0), range, tol)?,
                surface_id,
                identity.clone(),
                range,
            )?;
            let rail_at = |u: f64| {
                chart_line(
                    Point2::new(u, 0.0),
                    Vector2::new(0.0, 1.0),
                    spine_range,
                    tol,
                )
            };
            if rail_a.edge.node() == rail_b.edge.node() {
                // A closed section edge: one rail up both sides of the
                // chart, walked up the far side and down the near one.
                ogeom_algo::attach_seam(
                    model,
                    &rail_b.edge,
                    rail_at(range.1)?,
                    rail_at(range.0)?,
                    surface_id,
                    identity.clone(),
                    spine_range,
                )?;
            } else {
                for (rail, u) in [(rail_a, range.0), (rail_b, range.1)] {
                    ogeom_algo::attach_pcurve(
                        model,
                        &rail.edge,
                        rail_at(u)?,
                        surface_id,
                        identity.clone(),
                        spine_range,
                    )?;
                }
            }
            // Round the side: along the edge at the start, up the far rail,
            // back along the edge at the end, down the near rail; run so it
            // goes anticlockwise in the chart, about the chart's own normal.
            let mut loop_edges = vec![
                at_start.clone(),
                rail_b.edge.clone(),
                at_end.reversed(),
                rail_a.edge.reversed(),
            ];
            if v_start > v_end {
                // The rails climb in the chart from the start row to the
                // end row; walked the other way the loop turns clockwise.
                loop_edges = vec![
                    at_start.clone(),
                    rail_b.edge.reversed(),
                    at_end.reversed(),
                    rail_a.edge.clone(),
                ];
                loop_edges = loop_edges.iter().rev().map(Shape::reversed).collect();
            }
            let wire = ogeom_algo::make_wire(model, &loop_edges, tol)?.shape;
            let side = make_face_on(model, surface_id, &[wire], tol)?.shape;
            // The chart's normal is the edge's parameter direction across the
            // spine's; it points out of the solid where the section's walk
            // and the spine's crossing of the plane agree.
            let walks_along = edge.occurrence.orientation() != Orientation::Reversed;
            faces.push(if walks_along == crosses_along {
                side
            } else {
                side.reversed()
            });
            let place = |shape: Shape| {
                if edge.occurrence.orientation() == Orientation::Reversed {
                    shape.reversed()
                } else {
                    shape
                }
            };
            starts.push(place(at_start));
            ends.push(place(at_end));
        }
        start_rings.push(starts);
        end_rings.push(ends);
    }

    // The caps: the section where the leg starts, facing back along it, and
    // where it ends, facing on.
    for (rings, at, out) in [
        (&start_rings, to_start, !forward),
        (&end_rings, to_end, forward),
    ] {
        let frame = Frame::new(
            origin + at,
            Direction::new(normal, tol)?,
            Direction::new(any_square_to(normal), tol)?,
            tol,
        )?;
        let plane: ogeom_geom::SurfaceGeometry = PlaneSurface::new(Plane::new(frame)).into();
        let cap = ogeom_algo::make_face_with_pcurves(model, plane, rings, tol)?.shape;
        faces.push(if out { cap } else { cap.reversed() });
    }
    let shell = make_shell(model, &faces)?.shape;
    Ok(make_solid(model, &[shell])?.shape)
}

/// A unit vector square to `n`.
fn any_square_to(n: Vector) -> Vector {
    let helper = if n.x.abs() < 0.9 {
        Vector::new(1.0, 0.0, 0.0)
    } else {
        Vector::new(0.0, 1.0, 0.0)
    };
    let s = n.cross(helper);
    s / s.magnitude()
}
