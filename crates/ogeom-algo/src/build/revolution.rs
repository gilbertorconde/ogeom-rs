//! Revolution bands and caps, and the parallels of a revolved surface.

use super::*;

/// Whether a circle is a *parallel* of a revolved surface (its axis the
/// revolution axis, its centre on it) rather than a circle that merely
/// lies on the surface.
fn circle_is_parallel_of(
    circle: ogeom_math::Circle,
    surface: &ogeom_geom::SurfaceGeometry,
    axis_z: ogeom_math::Vector,
    tol: Tolerances,
) -> bool {
    if circle.frame().z().vector().cross(axis_z).magnitude() > tol.angular() {
        return false;
    }
    match surface_axis_origin(surface) {
        Some(origin) => {
            let off = circle.centre() - origin;
            let radial = off - axis_z * off.dot(axis_z);
            radial.magnitude() <= tol.confusion() * 10.0
        }
        None => true,
    }
}

/// Whether two closed ring edges are parallels of `surface`, so that
/// [`make_revolution_band`] can build a band between them. A reader asks
/// this first: a periodic face bounded by two closed circles that are *not*
/// parallels (a button head's rims, square to the screw on a sphere whose
/// chart runs along z) is a legitimate face on its own bounds, not a band
/// missing its seam, and deserves no warning.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if an edge is
/// not in the model.
pub fn rings_are_parallels(
    model: &Model,
    surface: &ogeom_geom::SurfaceGeometry,
    rings: &[&Shape],
    tol: Tolerances,
) -> OgeomResult<bool> {
    let Some(axis_z) = surface_iso_axis(surface) else {
        return Ok(false);
    };
    for ring in rings {
        let Some(node) = model.node(ring) else {
            ogeom_bail!(Dangling, "edge is not in this model");
        };
        let Some(data) = node.data().as_edge() else {
            return Ok(false);
        };
        if data.degenerate {
            continue;
        }
        let Some(EdgeRepr::Curve3d { curve, .. }) = data.curve3d() else {
            return Ok(false);
        };
        let Some(ogeom_geom::Curve::Circle(c)) = model.geometry().curve(*curve) else {
            return Ok(false);
        };
        if !circle_is_parallel_of(c.circle(), surface, axis_z, tol) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A point on the revolution axis of an analytic surface, where one is
/// stated: the frame origin of a cylinder, cone or torus, a sphere's centre.
pub(super) fn surface_axis_origin(surface: &ogeom_geom::SurfaceGeometry) -> Option<Point> {
    use ogeom_geom::SurfaceGeometry as S;
    match surface {
        S::Cylinder(c) => Some(c.cylinder().frame().origin()),
        S::Cone(c) => Some(c.cone().frame().origin()),
        S::Sphere(s) => Some(s.sphere().centre()),
        S::Torus(t) => Some(t.torus().frame().origin()),
        _ => None,
    }
}

/// Build the face of a revolution band: two closed rings joined by a
/// synthesised seam, pcurves attached window-coherently.
///
/// The one construction of a band's seam, for every caller. The chart walk
/// decides everything: the bottom ring is
/// traversed forward, and where its chart line *ends* is where the first
/// seam column stands; the top ring's occurrence direction is chosen so its
/// walk starts there (rings winding the same way traverse opposite, rings
/// winding opposite traverse alike), and the seam's two pcurves are assigned
/// to match which occurrence the triangulator will hand them to. The face is
/// built on a fresh copy of the surface, so no annotation left by an earlier
/// use of the same rings can apply.
///
/// One ring may be *degenerate* (an edge with no curve, both ends the same
/// vertex, flagged as such), standing for an apex or a pole: a rim of no
/// length that still bounds the face in parameter space. It takes the row
/// the collapsed point sits on and traverses the chart opposite the real
/// ring, exactly as native cones and spheres bound their tips.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a ring is
/// neither a circle nor degenerate, both rings are degenerate, the rings are
/// not rings of this surface, their vertices stand on different columns of
/// it, or the surface's iso-curve has no closed form. A refused band leaves
/// the rings' edges as they were.
pub fn make_revolution_band(
    model: &mut Model,
    surface: &ogeom_geom::SurfaceGeometry,
    ring_lo: &Shape,
    ring_hi: &Shape,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    revolution_band(model, surface, ring_lo, ring_hi, None, tol)
}

/// [`make_revolution_band`] on a curve revolved a whole turn about an
/// axis ([`RevolutionSurface`](ogeom_geom::RevolutionSurface)), its rings
/// the parallels through the profile's two ends.
///
/// The seam is the profile turned to the column of the first ring's
/// vertex, on the profile's own parameter, and each ring's row is the
/// profile's end it is the parallel of. The rings must be the parallels
/// through the profile's ends, each a circle about the axis.
///
/// # Errors
///
/// As [`make_revolution_band`], and
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// surface is not a whole turn of a revolution, or a ring is not the
/// parallel through an end of its profile.
pub fn make_profile_revolution_band(
    model: &mut Model,
    surface: &ogeom_geom::SurfaceGeometry,
    ring_lo: &Shape,
    ring_hi: &Shape,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    use ogeom_geom::Surface as _;
    let SurfaceGeometry::Revolution(revolved) = surface else {
        ogeom_bail!(
            Construction,
            "a profile's band asked of a surface no profile sweeps"
        );
    };
    let ((ua, ub), _) = surface.domain();
    if !surface.is_periodic_u() || ((ub - ua) - core::f64::consts::TAU).abs() > tol.angular() {
        ogeom_bail!(
            Construction,
            "a profile's band asked of less than a whole turn"
        );
    }
    revolution_band(model, surface, ring_lo, ring_hi, Some(revolved), tol)
}

/// Where a point on a whole turn of a revolved profile stands in its
/// chart: its angle about the axis from the profile's own half-plane, and
/// the profile's parameter at the end of it the point turns from. `None`
/// for a point on the parallel of neither end.
fn profile_chart_of(
    revolved: &ogeom_geom::RevolutionSurface,
    p: Point,
    tol: Tolerances,
) -> Option<ogeom_math::Point2> {
    use ogeom_geom::Curve3d as _;
    let axis = revolved.axis();
    let curve = revolved.curve();
    let (lo, hi) = curve.domain();
    // A point's height along the axis and its radius off it.
    let place = |q: Point| {
        let off = q - axis.location;
        let height = off.dot(axis.direction.vector());
        let radial = off - axis.direction.vector() * height;
        (height, radial)
    };
    let (height, radial) = place(p);
    let mut found = None;
    for end in [lo, hi] {
        let q = curve.point_at(end, tol).ok()?;
        let (h, r) = place(q);
        if (h - height).abs() <= tol.confusion()
            && (r.magnitude() - radial.magnitude()).abs() <= tol.confusion()
        {
            let z = axis.direction.vector();
            let x = r / r.magnitude();
            let y = z.cross(x);
            let angle = radial.dot(y).atan2(radial.dot(x));
            found = Some(ogeom_math::Point2::new(
                angle.rem_euclid(core::f64::consts::TAU),
                end,
            ));
            break;
        }
    }
    found
}

/// [`make_revolution_band`], or [`make_profile_revolution_band`] where
/// `profile` is the surface's own revolution.
fn revolution_band(
    model: &mut Model,
    surface: &ogeom_geom::SurfaceGeometry,
    ring_lo: &Shape,
    ring_hi: &Shape,
    profile: Option<&ogeom_geom::RevolutionSurface>,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    use ogeom_geom::Surface as _;

    let ((ua_dom, ub_dom), _) = surface.domain();
    let span = ub_dom - ua_dom;
    let axis_z = surface_iso_axis(surface)
        .or_else(|| profile.map(|r| r.axis().direction.vector()))
        .ok_or_else(|| {
            ogeom_core::ogeom_err!(Construction, "the surface has no revolution axis")
        })?;
    // The chart's closed-form inversion: the analytic kinds', or the
    // profile's at its ends.
    let chart_of = |p: Point| -> Option<ogeom_math::Point2> {
        match profile {
            Some(revolved) => profile_chart_of(revolved, p, tol),
            None => analytic_chart_of(surface, p),
        }
    };

    // Each ring's curve, range, winding, vertex, and chart row.
    struct Ring {
        edge: Shape,
        vertex: Shape,
        crange: (f64, f64),
        winding: f64,
        row: f64,
        degenerate: bool,
    }
    let mut rings = Vec::new();
    for used in [ring_lo, ring_hi] {
        // The caller's edges may carry orientation from their old wire uses;
        // the band is built on the curves' own directions, and the walk
        // chooses each occurrence's orientation itself.
        let edge = &if used.orientation() == ogeom_topo::Orientation::Reversed {
            used.reversed()
        } else {
            used.clone()
        };
        let Some((vertex, other)) = edge_vertices(model, edge)? else {
            ogeom_bail!(Construction, "a band ring has no vertex");
        };
        if !vertex.is_same(&other) {
            ogeom_bail!(Construction, "a band ring is not closed");
        }
        let at = {
            let Some(node) = model.node(&vertex) else {
                ogeom_bail!(Dangling, "vertex is not in this model");
            };
            let Some(data) = node.data().as_vertex() else {
                ogeom_bail!(Construction, "vertex node holds no vertex data");
            };
            data.point
        };
        let degenerate = {
            let Some(node) = model.node(edge) else {
                ogeom_bail!(Dangling, "edge is not in this model");
            };
            let Some(data) = node.data().as_edge() else {
                ogeom_bail!(Construction, "edge node holds no edge data");
            };
            data.degenerate
        };
        if degenerate {
            // An apex or a pole: no curve to read, no winding of its own.
            // Its row comes from the collapsed point, which sits on the
            // axis, where iterative projection has no nearest angle, so only
            // the closed-form inversion can place it.
            let Some(uv) = chart_of(at) else {
                ogeom_bail!(
                    Construction,
                    "a degenerate ring's row cannot be found on this surface"
                );
            };
            rings.push(Ring {
                edge: edge.clone(),
                vertex,
                crange: (0.0, span),
                winding: 0.0,
                row: uv.y,
                degenerate: true,
            });
            continue;
        }
        let (curve, crange) = {
            let Some(node) = model.node(edge) else {
                ogeom_bail!(Dangling, "edge is not in this model");
            };
            let Some(data) = node.data().as_edge() else {
                ogeom_bail!(Construction, "edge node holds no edge data");
            };
            let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                ogeom_bail!(Construction, "a band ring has no curve");
            };
            let Some(geometry) = model.geometry().curve(*curve) else {
                ogeom_bail!(Dangling, "curve is not in this model");
            };
            (geometry.clone(), *range)
        };
        let ogeom_geom::Curve::Circle(c) = &curve else {
            ogeom_bail!(Construction, "a band ring is not a circle");
        };
        // A ring of *this* surface is a parallel: its axis the revolution
        // axis, its centre on it. A circle merely lying on the surface
        // (a button head's rim, cut square to the screw while the sphere's
        // chart runs along z) is a closed loop in the chart, not a row of
        // it, and building a band on it would hand every rim a latitude
        // line it never follows. Refused here, so a reader falls through to
        // the face's own bounds, which triangulate as the nested loops they
        // are.
        let off_axis = profile.is_some_and(|r| {
            let off = c.circle().centre() - r.axis().location;
            (off - axis_z * off.dot(axis_z)).magnitude() > tol.confusion() * 10.0
        });
        if off_axis || !circle_is_parallel_of(c.circle(), surface, axis_z, tol) {
            ogeom_bail!(
                Construction,
                "a band ring is a circle on the surface but not a parallel \
                 of it; its axis or centre is off the revolution axis"
            );
        }
        // A circle turns about its frame's spin, and back about it where
        // the curve is reversed.
        let turned = if c.is_reversed() { -1.0 } else { 1.0 };
        let winding = turned * spin(&c.circle().frame()).dot(axis_z).signum();
        let row = match chart_of(at) {
            Some(uv) => uv.y,
            None => {
                crate::measure::project_on_surface(surface, at, 32, tol)?
                    .parameters
                    .1
            }
        };
        rings.push(Ring {
            edge: edge.clone(),
            vertex,
            crange,
            winding,
            row,
            degenerate: false,
        });
    }
    // A degenerate ring bounds nothing by itself, and the chart anchor must
    // come from a rim that has an angle: the real ring goes first, and the
    // degenerate one traverses opposite it.
    if rings[0].degenerate && rings[1].degenerate {
        ogeom_bail!(Construction, "both band rings are degenerate");
    }
    if rings[0].degenerate {
        rings.swap(0, 1);
    }
    if rings[1].degenerate {
        rings[1].winding = -rings[0].winding;
    }
    // A row on the seam of a chart periodic in `v` (a torus's outer
    // equator) reads at either end of it, and which one rounding picked
    // decides whether the band runs a quarter of the tube or the other
    // three. Such a row is taken at the end nearer the other ring's row.
    if surface.is_periodic_v() {
        let (_, (va, vb)) = surface.domain();
        let on_seam =
            |row: f64| (row - va).abs() <= tol.angular() || (vb - row).abs() <= tol.angular();
        for (this, other) in [(0, 1), (1, 0)] {
            if on_seam(rings[this].row) && !on_seam(rings[other].row) {
                let toward = rings[other].row;
                rings[this].row = if (toward - va).abs() <= (vb - toward).abs() {
                    va
                } else {
                    vb
                };
            }
        }
    }
    let anchor = {
        let Some(node) = model.node(&rings[0].vertex) else {
            ogeom_bail!(Dangling, "vertex is not in this model");
        };
        let Some(data) = node.data().as_vertex() else {
            ogeom_bail!(Construction, "vertex node holds no vertex data");
        };
        data.point
    };
    let ua = match chart_of(anchor) {
        Some(uv) => uv.x,
        None => {
            crate::measure::project_on_surface(surface, anchor, 32, tol)?
                .parameters
                .0
        }
    };
    if !rings[1].degenerate && circle_crossing_of(model, &rings[1].edge, anchor, tol)?.is_some() {
        ogeom_bail!(
            Construction,
            "the band rings' vertices stand on different columns, which no \
             seam joins; split_ring_on_column gives one rim a vertex on the \
             other's column"
        );
    }

    // The seam runs along the surface's own iso-curve at the anchor angle,
    // parameterized by `v`, built along increasing `v`.
    let (va, vb) = (rings[0].row, rings[1].row);
    let turned = match profile {
        Some(revolved) => {
            use ogeom_geom::Transformable as _;
            let turn = ogeom_math::Transform::rotation(revolved.axis(), ua);
            Some(revolved.curve().clone().transformed(&turn, tol)?)
        }
        None => seam_iso_u_curve(surface, ua, tol),
    };
    let Some(seam_curve) = turned else {
        ogeom_bail!(
            Construction,
            "the surface's iso-curve has no closed form; no seam can be built"
        );
    };
    let (range, from, to, downward) = if va <= vb {
        (
            (va, vb),
            rings[0].vertex.clone(),
            rings[1].vertex.clone(),
            false,
        )
    } else {
        (
            (vb, va),
            rings[1].vertex.clone(),
            rings[0].vertex.clone(),
            true,
        )
    };
    // The edge lives on the curve's own parameterization; the chart rows map
    // onto it linearly, which is exactly the rescale a pcurve range states.
    let curve_range = (
        iso_curve_parameter_at(surface, range.0),
        iso_curve_parameter_at(surface, range.1),
    );
    let seam = make_edge_between(model, seam_curve, curve_range, &from, &to, tol)?.shape;

    // Nothing above touches the rings, so a refusal (ring vertices on
    // different columns, which no seam joins) leaves them as they came,
    // with no pcurve on a surface no face uses.
    let surface_id = model.geometry_mut().add_surface(surface.clone());

    // Window-coherent ring pcurves: u(t) spans [ua, ua + span] whichever way
    // each ring winds.
    for ring in &rings {
        let u_start = if ring.winding > 0.0 { ua } else { ua + span };
        let origin =
            ogeom_math::Point2::new(ring.winding.mul_add(-ring.crange.0, u_start), ring.row);
        let pcurve: ogeom_geom::PlanarCurve = ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(
                origin,
                ogeom_math::Direction2::new(ogeom_math::Vector2::new(ring.winding, 0.0), tol)?,
            ),
            ring.crange.0,
            ring.crange.1,
        )?
        .into();
        attach_pcurve(
            model,
            &ring.edge,
            pcurve,
            surface_id,
            Location::identity(),
            ring.crange,
        )?;
    }

    // The walk closes only if the top ring's traversal starts where the
    // bottom's ends, and the seam sides sit at the columns the walk visits.
    let bottom_end = if rings[0].winding > 0.0 {
        ua + span
    } else {
        ua
    };
    let other_col = if rings[0].winding > 0.0 {
        ua
    } else {
        ua + span
    };
    let hi_reversed = (rings[1].winding - rings[0].winding).abs() < 0.5;
    let column = |u: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(
                ogeom_math::Point2::new(u, 0.0),
                ogeom_math::Direction2::new(ogeom_math::Vector2::new(0.0, 1.0), tol)?,
            ),
            range.0 - 1.0,
            range.1 + 1.0,
        )?
        .into())
    };
    // The walk runs counter-clockwise in the chart where the first ring
    // turns with `u` along the lower row, or against it along the upper; the
    // other way round, the ring is walked back, so the face keeps its
    // material on the left about the surface's normal.
    let counter_clockwise = (rings[0].winding > 0.0) == (va < vb);
    // The first seam occurrence in the wire is `up`; the triangulator hands
    // a Forward occurrence the `forward` pcurve. `up` is Forward exactly
    // when the seam was built upward, and it stands where the first ring's
    // walk ends, or where it starts when the ring is walked back.
    let (forward_col, reversed_col) = if downward == counter_clockwise {
        (other_col, bottom_end)
    } else {
        (bottom_end, other_col)
    };
    attach_seam(
        model,
        &seam,
        column(forward_col)?,
        column(reversed_col)?,
        surface_id,
        Location::identity(),
        range,
    )?;

    let up = if downward {
        seam.reversed()
    } else {
        seam.clone()
    };
    let top = if hi_reversed {
        rings[1].edge.reversed()
    } else {
        rings[1].edge.clone()
    };
    let ring = if counter_clockwise {
        vec![rings[0].edge.clone(), up.clone(), top, up.reversed()]
    } else {
        vec![
            rings[0].edge.reversed(),
            up.clone(),
            top.reversed(),
            up.reversed(),
        ]
    };
    let wire = make_wire(model, &ring, tol)?.shape;
    Ok(make_face_on(model, surface_id, &[wire], tol)?.shape)
}

/// Build the face of a revolution cap: one closed ring belting a cone, with
/// the apex the file never wrote synthesised as the degenerate ring the band
/// needs.
///
/// A cone face bounded by a single circle has exactly one other boundary the
/// geometry permits, the apex, because the region away from the apex is
/// unbounded. The apex becomes a vertex and a degenerate edge, and the rest
/// is [`make_revolution_band`], one authority for the seam either way.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the surface
/// is not a cone, or the ring resists the band construction.
pub fn make_apex_band(
    model: &mut Model,
    surface: &SurfaceGeometry,
    ring: &Shape,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let SurfaceGeometry::Cone(c) = surface else {
        ogeom_bail!(
            Construction,
            "only a cone has the single apex a one-ring cap implies"
        );
    };
    let apex = model.add_vertex(VertexData::new_in(c.cone().apex(), tol));
    let mut data = EdgeData::new_in(tol);
    data.degenerate = true;
    let edge = model.add_edge(data, &[apex.clone(), apex])?;
    make_revolution_band(model, surface, ring, &edge, tol)
}
