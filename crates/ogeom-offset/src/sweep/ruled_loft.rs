//! The ruled loft between two parallel sections: planes, cones and bilinear walls.

use super::*;

/// Loft two parallel closed sections into a solid, ruled.
///
/// Two coaxial circles give the cylinder or the cone frustum; two polygons
/// with the same corner count give planar walls. The sections pair edge by
/// edge in traversal order.
///
/// A wall between two segments that are not coplanar is the bilinear patch
/// through its four corners (the ruled surface between them, exact), so
/// sections may be turned against each other or differ in shape.
///
/// The history records each section edge as generating the walls it
/// lies on and each section vertex the edges through it; the start cap
/// carries `SWEEP_BOTTOM` from the first section and the end cap
/// `SWEEP_TOP` from the last.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the sections
/// are not both circles or both polygons of the same count, or are not on
/// parallel planes.
pub fn make_loft(
    model: &mut Model,
    bottom: &Shape,
    top: &Shape,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let built = loft_plain(model, bottom, top, tol)?;
    traced_loft(
        model,
        built,
        &[bottom.clone(), top.clone()],
        tol.confusion(),
        tol,
    )
}

/// [`make_loft`], its records left as the construction made them: a loft
/// built as a step of another operation, whose own records are what that
/// operation reports.
pub(crate) fn loft_plain(
    model: &mut Model,
    bottom: &Shape,
    top: &Shape,
    tol: Tolerances,
) -> OgeomResult<Built> {
    // A vertex for either section is the loft to a point: a cone over a
    // circle, an exact pyramid over a polygon.
    match (model.kind_of(bottom)?, model.kind_of(top)?) {
        (ShapeType::Wire, ShapeType::Vertex) => {
            return loft_to_point(model, bottom, top, tol);
        }
        (ShapeType::Vertex, ShapeType::Wire) => {
            let mut built = loft_to_point(model, top, bottom, tol)?;
            // The apex was named first: the same solid, the history the same.
            built.history.generate(bottom, built.shape.clone());
            return Ok(built);
        }
        _ => {}
    }
    for wire in [bottom, top] {
        if model.kind_of(wire)? != ShapeType::Wire {
            ogeom_bail!(Construction, "a loft runs between wires");
        }
        if !ogeom_algo::is_wire_closed(model, wire, tol)? {
            ogeom_bail!(Construction, "a loft section must be closed");
        }
    }
    let circle_of = |model: &Model, wire: &Shape| -> OgeomResult<Option<Circle>> {
        let edges = explore(model, wire, Filter::OfType(ShapeType::Edge))?;
        if edges.len() != 1 {
            return Ok(None);
        }
        match ogeom_algo::placed_edge_curve(model, &edges[0], tol)? {
            Some((Curve::Circle(c), _)) => Ok(Some(c.circle())),
            _ => Ok(None),
        }
    };

    if let (Some(lower), Some(upper)) = (circle_of(model, bottom)?, circle_of(model, top)?) {
        // Coaxial circles: the revolved primitives already build these.
        let axis = lower.frame().z().vector();
        let rise = upper.centre() - lower.centre();
        let height = rise.dot(axis);
        if rise.cross(axis).magnitude() > tol.confusion() * 10.0 || height.abs() <= tol.confusion()
        {
            ogeom_bail!(
                Construction,
                "lofted circles must be coaxial on parallel planes; the \
                 oblique loft needs the sweep machinery; see the deferred \
                 table"
            );
        }
        let frame = if height > 0.0 {
            Frame::new(lower.centre(), lower.frame().z(), lower.frame().x(), tol)?
        } else {
            Frame::new(
                lower.centre(),
                lower.frame().z().reversed(),
                lower.frame().x(),
                tol,
            )?
        };
        let mut built = if (lower.radius() - upper.radius()).abs() <= tol.confusion() {
            make_cylinder(model, frame, lower.radius(), height.abs(), tol)?
        } else {
            make_cone(
                model,
                frame,
                lower.radius(),
                upper.radius(),
                height.abs(),
                tol,
            )?
        };
        built.history.generate(bottom, built.shape.clone());
        built.history.generate(top, built.shape.clone());
        return Ok(built);
    }

    // Polygonal sections: matched corners, planar walls.
    let corners_of = |model: &Model, wire: &Shape| -> OgeomResult<Vec<Point>> {
        let mut out = Vec::new();
        for edge in explore(model, wire, Filter::OfType(ShapeType::Edge))? {
            let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                ogeom_bail!(Construction, "a section edge holds no data");
            };
            let Some(EdgeRepr::Curve3d { curve, .. }) = data.curve3d() else {
                ogeom_bail!(Construction, "a section edge has no curve");
            };
            let Some(Curve::Line(_)) = model.geometry().curve(*curve) else {
                ogeom_bail!(
                    Construction,
                    "a mixed or curved section needs the skinning machinery; see \
                     docs/CAPABILITIES.md, offset.sweeps"
                );
            };
            let Some((sv, _)) = edge_vertices(model, &edge)? else {
                ogeom_bail!(Construction, "a section edge has no vertices");
            };
            let Some(data) = model.node(&sv).and_then(|n| n.data().as_vertex()) else {
                ogeom_bail!(Construction, "a section vertex holds no point");
            };
            out.push(sv.transform(model.datums())?.apply(data.point));
        }
        Ok(out)
    };
    let low = corners_of(model, bottom)?;
    let high = corners_of(model, top)?;
    if low.len() != high.len() {
        ogeom_bail!(
            Construction,
            "lofted sections must have the same corner count, found {} and {}",
            low.len(),
            high.len()
        );
    }
    let n = low.len();
    let centroid = {
        let mut c = Vector::new(0.0, 0.0, 0.0);
        for p in low.iter().chain(high.iter()) {
            c += p.to_vector();
        }
        #[allow(clippy::cast_precision_loss)]
        let count = 2.0 * n as f64;
        Point::from_vector(c / count)
    };

    // Shared vertices and edges, then walls and caps referencing them.
    let vl: Vec<Shape> = low.iter().map(|p| make_vertex(model, *p).shape).collect();
    let vh: Vec<Shape> = high.iter().map(|p| make_vertex(model, *p).shape).collect();
    let seg = |model: &mut Model, a: (&Shape, Point), b: (&Shape, Point)| -> OgeomResult<Shape> {
        let line = LineCurve::segment(a.1, b.1, tol)?;
        let curve = Curve::Line(line);
        let domain = curve.domain();
        Ok(make_edge_between(model, curve, domain, a.0, b.0, tol)?.shape)
    };
    let mut low_edges = Vec::with_capacity(n);
    let mut high_edges = Vec::with_capacity(n);
    let mut rails = Vec::with_capacity(n);
    for i in 0..n {
        let j = (i + 1) % n;
        low_edges.push(seg(model, (&vl[i], low[i]), (&vl[j], low[j]))?);
        high_edges.push(seg(model, (&vh[i], high[i]), (&vh[j], high[j]))?);
        rails.push(seg(model, (&vl[i], low[i]), (&vh[i], high[i]))?);
    }

    let planar = |model: &mut Model, corners: &[Point], edges: Vec<Shape>| -> OgeomResult<Shape> {
        let normal = {
            let mut n = (corners[1] - corners[0]).cross(corners[2] - corners[0]);
            let m = n.magnitude();
            if m <= tol.confusion() {
                ogeom_bail!(Construction, "a loft wall is degenerate");
            }
            n /= m;
            if n.dot(corners[0] - centroid) < 0.0 {
                -n
            } else {
                n
            }
        };
        let skew = corners.iter().any(|p| {
            Plane::through(
                corners[0],
                Direction::new(normal, tol).unwrap_or(Direction::Z),
            )
            .distance_to(*p)
                > tol.confusion() * 10.0
        });
        if skew {
            // A wall between two segments that do not lie in one plane is
            // the ruled surface between them, and that is exact: bilinear
            // in the four corners, a B-spline of degree one each way.
            if corners.len() != 4 || edges.len() != 4 {
                ogeom_bail!(Construction, "a skew ruled wall has four corners");
            }
            return bilinear_wall(model, corners, &edges, centroid, tol);
        }
        let plane = Plane::through(corners[0], Direction::new(normal, tol)?);
        let mut reach = 1.0_f64;
        for p in corners {
            reach = reach.max(p.distance(corners[0]) * 2.0);
        }
        let surface: SurfaceGeometry =
            PlaneSurface::over(plane, (-reach, reach), (-reach, reach))?.into();
        // The ring keeps the material on its left about the outward normal:
        // one walking the corners clockwise about it is walked back.
        let turn = (0..corners.len())
            .map(|i| {
                corners[i]
                    .to_vector()
                    .cross(corners[(i + 1) % corners.len()].to_vector())
            })
            .fold(Vector::new(0.0, 0.0, 0.0), |sum, v| sum + v);
        let ring = if turn.dot(normal) < 0.0 {
            walked_back(&edges)
        } else {
            edges
        };
        Ok(make_face_with_pcurves(model, surface, &[ring], tol)?.shape)
    };

    let mut faces: Vec<Shape> = Vec::with_capacity(n + 2);
    for i in 0..n {
        let j = (i + 1) % n;
        faces.push(planar(
            model,
            &[low[i], low[j], high[j], high[i]],
            vec![
                low_edges[i].clone(),
                rails[j].clone(),
                high_edges[i].reversed(),
                rails[i].reversed(),
            ],
        )?);
    }
    faces.push(planar(model, &low, low_edges.clone())?);
    faces.push(planar(model, &high, high_edges.clone())?);

    let sewn = sew(model, &faces, tol)?;
    if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
        ogeom_bail!(Construction, "the loft did not close");
    }
    let mut built = make_solid(model, std::slice::from_ref(&sewn.shells[0]))?;
    built.history.generate(bottom, built.shape.clone());
    built.history.generate(top, built.shape.clone());
    Ok(built)
}

/// The ruled solid loft through coaxial circles where its ruled walls are
/// surfaces of revolution: a cone between circles of different radii, a
/// cylinder between equal ones, a planar annulus between two in one plane.
/// Each section is a closed edge or a wire of one, and the walls are the
/// ruled surfaces [`make_loft_surface`](crate::make_loft_surface) builds
/// through them, sampled and found on the meridian's segments to within a
/// confusion; pairing circles started at different angles or wound against
/// each other twists a wall off its cone, and that loft is `None`.
///
/// Two circles take [`make_loft`]'s cylinder or cone, the solid the
/// skinned loft gives them; more take the revolution of the meridian
/// through their rims, as the skinned loft revolves its spline. `None` too
/// where the heights fall back anywhere, the first or last pair stands in
/// one plane (its cap would lie on its wall), or two pairs in a row do.
pub(crate) fn ruled_circles_loft(
    model: &mut Model,
    sections: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    if sections.len() < 2 {
        return Ok(None);
    }
    let mut wires = Vec::with_capacity(sections.len());
    for section in sections {
        wires.push(match model.kind_of(section)? {
            ShapeType::Wire => section.clone(),
            ShapeType::Edge => {
                ogeom_algo::make_wire(model, std::slice::from_ref(section), tol)?.shape
            }
            _ => return Ok(None),
        });
    }
    let Some(stack) = coaxial_stack(model, &wires, tol)? else {
        return Ok(None);
    };
    let rises: Vec<f64> = stack.heights.windows(2).map(|w| w[1] - w[0]).collect();
    let flat = |rise: f64| rise.abs() <= tol.confusion();
    if rises.iter().any(|r| *r < -tol.confusion())
        || flat(rises[0])
        || flat(rises[rises.len() - 1])
        || rises.windows(2).any(|w| flat(w[0]) && flat(w[1]))
    {
        return Ok(None);
    }
    let Ok(walls) = crate::sheet::ruled_spans(model, sections, tol) else {
        return Ok(None);
    };
    let [walls] = walls.as_slice() else {
        return Ok(None);
    };
    let meridian: Vec<(f64, f64)> = stack
        .circles
        .iter()
        .zip(&stack.heights)
        .map(|(c, h)| (*h, c.radius()))
        .collect();
    for (k, wall) in walls.iter().enumerate() {
        if !on_meridian(wall, &stack, (meridian[k], meridian[k + 1]), tol)? {
            return Ok(None);
        }
    }
    let built = if wires.len() == 2 {
        loft_plain(model, &wires[0], &wires[1], tol)?
    } else {
        revolved_stack(model, &stack, None, tol)?
    };
    Ok(Some(built))
}

/// Whether `wall` lies on the surface the meridian segment `(from, to)`
/// sweeps about `stack`'s axis, each as `(height, radius)`: sampled over
/// its chart, every point within a confusion of the segment in the
/// meridian half-plane.
fn on_meridian(
    wall: &ogeom_geom::BSplineSurface,
    stack: &CoaxialStack,
    (from, to): ((f64, f64), (f64, f64)),
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Surface as _;
    const ROUND: u32 = 64;
    const ACROSS: u32 = 8;
    let ((u0, u1), (v0, v1)) = wall.domain();
    let (dh, dr) = (to.0 - from.0, to.1 - from.1);
    let length2 = dh.mul_add(dh, dr * dr);
    for i in 0..ROUND {
        let u = u0 + (u1 - u0) * f64::from(i) / f64::from(ROUND);
        for j in 0..=ACROSS {
            let v = v0 + (v1 - v0) * f64::from(j) / f64::from(ACROSS);
            let off = wall.point_at(u, v, tol)? - stack.base;
            let h = off.dot(stack.axis);
            let r = (off - stack.axis * h).magnitude();
            let t = (((h - from.0) * dh + (r - from.1) * dr) / length2).clamp(0.0, 1.0);
            let (fh, fr) = (from.0 + dh * t, from.1 + dr * t);
            if (h - fh).hypot(r - fr) > tol.confusion() {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The ruled wall between two straight segments that are not coplanar: the
/// bilinear patch through its four corners, exact, as a B-spline of degree
/// one each way.
///
/// `corners` run round the wall (low start, low end, high end, high
/// start) and `edges` walk them in that order, the third and fourth
/// reversed as the caller's wire has them. Each edge's pcurve is the chart
/// side it lies on, parameterized by the edge's own range so the two agree
/// point for point; the wall faces away from `centroid`.
fn bilinear_wall(
    model: &mut Model,
    corners: &[Point],
    edges: &[Shape],
    centroid: Point,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    use ogeom_geom::Surface as _;
    let (p00, p10, p11, p01) = (corners[0], corners[1], corners[2], corners[3]);
    let grid = ogeom_math::ControlGrid::new(vec![p00, p01, p10, p11], 2, 2)?;
    let line = ogeom_math::KnotVector::clamped_uniform(1, 2)?;
    let patch = ogeom_geom::BSplineSurface::new(line.clone(), line, &grid, tol)?;
    let outward = {
        let (du, dv) = patch.d1_at(0.5, 0.5, tol)?;
        let centre = patch.point_at(0.5, 0.5, tol)?;
        du.cross(dv).dot(centre - centroid) >= 0.0
    };
    let surface_id = model
        .geometry_mut()
        .add_surface(SurfaceGeometry::BSpline(patch));

    // Each edge's chart side, run in the edge's own direction over the
    // edge's own parameter range: a degree-one B-spline in the chart,
    // which is what makes the pcurve the edge's equal parameter for
    // parameter whatever length the edge has.
    let sides: [(Point2, Point2); 4] = [
        (Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)),
        (Point2::new(1.0, 0.0), Point2::new(1.0, 1.0)),
        (Point2::new(0.0, 1.0), Point2::new(1.0, 1.0)),
        (Point2::new(0.0, 0.0), Point2::new(0.0, 1.0)),
    ];
    for (edge, (from, to)) in edges.iter().zip(sides) {
        let range = {
            let Some(node) = model.node(edge) else {
                ogeom_bail!(Dangling, "a loft edge is not in this model");
            };
            let Some(data) = node.data().as_edge() else {
                ogeom_bail!(Construction, "a loft edge holds no edge data");
            };
            let Some(EdgeRepr::Curve3d { range, .. }) = data.curve3d() else {
                ogeom_bail!(Construction, "a loft edge has no curve");
            };
            *range
        };
        let knots = ogeom_math::KnotVector::new(vec![range.0, range.0, range.1, range.1], 1)?;
        let pcurve = ogeom_geom::BSpline2d::new(knots, vec![from, to], tol)?;
        ogeom_algo::attach_pcurve(
            model,
            edge,
            pcurve.into(),
            surface_id,
            ogeom_topo::Location::identity(),
            range,
        )?;
    }
    let wire = ogeom_algo::make_wire(model, edges, tol)?.shape;
    let face = ogeom_algo::make_face_on(model, surface_id, std::slice::from_ref(&wire), tol)?.shape;
    Ok(if outward { face } else { face.reversed() })
}
