//! The band fitted along the crease and held to its hosts.

use super::*;

/// The band through each station's ball arc, fitted along the crease and
/// held to its hosts, with `varies` where the ball's radius follows a law
/// station by station: each station's arcs are then fitted, and its end
/// arcs measured, at its own radius, and `radius` is only the largest, the
/// scale every reach is taken at.
#[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
#[allow(clippy::too_many_lines, reason = "one wedge, assembled end to end")]
pub(crate) fn build_held_band_by(
    model: &mut Model,
    solid: &Shape,
    edge: Option<&Shape>,
    blend: &crate::march::MarchedBlend,
    guide: &Curve,
    hosts: [(&SurfaceGeometry, f64); 2],
    radius: f64,
    varies: bool,
    ruled: Option<Chord>,
    convex: bool,
    pinched: [bool; 2],
    walls: [Option<(Point, Vector)>; 2],
    aside: crate::support::Aside<'_>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    use ogeom_geom::Surface as _;
    let [(first, sign_first), (second, sign_second)] = hosts;
    let additive = !convex;
    if ruled.is_some() && pinched != [false, false] {
        ogeom_bail!(Construction, "a bevel's band does not pinch");
    }
    let n = blend.len();
    let fit_target = band_fit_target(tol);
    // The cap at each end stands in the end section's *own* plane: the
    // plane of the ball's arc, which holds both touch points exactly. The
    // march's guide condition holds only one point of the section to the
    // guide-normal plane, so that plane cannot close a cap. The cap's apex
    // is where the crease crosses the arc plane: a whisker off the end
    // parameter, found by one-dimensional Newton along the guide.
    let section_plane = |end: usize| -> OgeomResult<ogeom_math::Plane> {
        // A bevel's chord and the crease point stand in the section's
        // plane, square to the crease.
        if ruled.is_some() {
            let (a, b) = (blend.touch_first[end], blend.touch_second[end]);
            let crease = guide.point_at(blend.along[end], tol)?;
            let n = (b - a).cross(crease - a);
            let m = n.magnitude();
            if m <= tol.confusion() * (b - a).magnitude() {
                ogeom_bail!(Construction, "a run-out section has no plane to cap in");
            }
            return Ok(ogeom_math::Plane::through(
                a,
                ogeom_math::Direction::new(n / m, tol)?,
            ));
        }
        let centre = blend.spine[end];
        let a = (blend.touch_first[end] - centre) / radius;
        let b = (blend.touch_second[end] - centre) / radius;
        let n = a.cross(b);
        let m = n.magnitude();
        if m <= tol.angular() {
            ogeom_bail!(Construction, "a run-out section has no plane to cap in");
        }
        Ok(ogeom_math::Plane::through(
            centre,
            ogeom_math::Direction::new(n / m, tol)?,
        ))
    };
    let apex_on = |plane: &ogeom_math::Plane, near: f64| -> OgeomResult<f64> {
        let mut t = near;
        for _ in 0..40 {
            let f = plane.signed_distance_to(guide.point_at(t, tol)?);
            if f.abs() <= tol.confusion() * 0.01 {
                return Ok(t);
            }
            let df = plane.normal().vector().dot(guide.d1_at(t, tol)?);
            if df.abs() <= 1e-12 {
                break;
            }
            t -= f / df;
        }
        ogeom_bail!(
            Construction,
            "the crease does not cross a run-out cap's section plane"
        );
    };
    // A pinched end has no section plane: its apex is the pole itself,
    // at the station's own parameter.
    // An end whose section lies in a wall caps in the wall's own plane,
    // facing as the section's plane does, so the cap and the wall are one
    // plane to the boolean.
    let capped = |end: usize, wall: Option<(Point, Vector)>| -> OgeomResult<ogeom_math::Plane> {
        let own = section_plane(end)?;
        let Some((on, normal)) = wall else {
            return Ok(own);
        };
        let normal = if normal.dot(own.normal().vector()) < 0.0 {
            -normal
        } else {
            normal
        };
        Ok(ogeom_math::Plane::through(
            on,
            ogeom_math::Direction::new(normal, tol)?,
        ))
    };
    let plane0 = if pinched[0] {
        None
    } else {
        Some(capped(0, walls[0])?)
    };
    let plane1 = if pinched[1] {
        None
    } else {
        Some(capped(n - 1, walls[1])?)
    };
    // An asymmetric round's sections, where the band crosses conics.
    let conics = match ruled {
        Some(Chord::Conic(weight)) => {
            Some(conic_sections(blend, [first, second], guide, weight, tol)?)
        }
        _ => None,
    };
    let fitted = match (ruled, &conics) {
        (Some(_), Some(sections)) => fit_open_conic(sections, true, tol)?,
        (Some(_), None) => fit_open_ruled(blend, tol)?,
        (None, _) => fit_open_band_by(blend, (!varies).then_some(radius), pinched, tol)?,
    };
    let (u_knots, v_knots) = (fitted.u_knots().clone(), fitted.v_knots().clone());
    let (k_count, l_count, mut net) = {
        let grid = fitted.grid();
        let net: Vec<Point> = grid.points().iter().map(|w| (*w).point()).collect();
        (grid.u_count(), grid.v_count(), net)
    };
    // The fit holds each end row within its target of the end section but
    // not in the cap's plane, and where the cap stands flush with a face of
    // the solid (a crease running off the solid square to its side) a band
    // end straying from the plane grazes that face along a stretch the melt
    // does not resolve. A clamped border is the curve of its control row,
    // so each capped end row is set in its plane, with its ends on the
    // exact touch points: the band moves by no more than the fit's error.
    for (plane, j, station) in [(&plane0, 0, 0), (&plane1, l_count - 1, n - 1)] {
        if let Some(plane) = plane {
            for i in 0..k_count {
                let p = net[i * l_count + j];
                net[i * l_count + j] = p - plane.normal().vector() * plane.signed_distance_to(p);
            }
            net[j] = blend.touch_first[station];
            net[(k_count - 1) * l_count + j] = blend.touch_second[station];
        }
    }
    let surface = ogeom_geom::BSplineSurface::new(
        u_knots.clone(),
        v_knots.clone(),
        &ogeom_math::ControlGrid::new(net.clone(), k_count, l_count)?,
        tol,
    )?;
    let point_at = |i: usize, j: usize| -> Point { net[i * l_count + j] };
    let blend_geo: SurfaceGeometry = surface.into();
    let (u_dom, v_dom) = blend_geo.domain();
    let blend_id = model.geometry_mut().add_surface(blend_geo.clone());

    // Six shared vertices: the four band corners off the control net (
    // which the clamped borders interpolate exactly) and the crease's two
    // ends off the guide itself.
    let (t0, t1) = (
        match &plane0 {
            Some(plane) => apex_on(plane, blend.along[0])?,
            None => blend.along[0],
        },
        match &plane1 {
            Some(plane) => apex_on(plane, blend.along[n - 1])?,
            None => blend.along[n - 1],
        },
    );
    if t1 <= t0 {
        ogeom_bail!(Construction, "the run-out caps cross; nothing to blend");
    }
    let apex0 = guide.point_at(t0, tol)?;
    let apex1 = guide.point_at(t1, tol)?;
    let corner = |i: usize, j: usize| point_at(i, j);
    let va0 = ogeom_algo::make_vertex(model, apex0).shape;
    let va1 = ogeom_algo::make_vertex(model, apex1).shape;
    // At a pinched end the crease, both rails and the collapsed row all
    // stand on the pole: one vertex.
    let vc00 = if pinched[0] {
        va0.clone()
    } else {
        ogeom_algo::make_vertex(model, corner(0, 0)).shape
    };
    let vc01 = if pinched[1] {
        va1.clone()
    } else {
        ogeom_algo::make_vertex(model, corner(0, l_count - 1)).shape
    };
    let vc10 = if pinched[0] {
        va0.clone()
    } else {
        ogeom_algo::make_vertex(model, corner(k_count - 1, 0)).shape
    };
    let vc11 = if pinched[1] {
        va1.clone()
    } else {
        ogeom_algo::make_vertex(model, corner(k_count - 1, l_count - 1)).shape
    };
    // The corners stand a fit error from the exact touch points the
    // connectors end at; the vertices own that slop.
    for v in [&vc00, &vc01, &vc10, &vc11] {
        model.widen(v, ogeom_core::Tolerance::new_in(fit_target, tol)?)?;
    }

    // The band's borders, straight off the control net.
    let border = |i: usize| -> OgeomResult<Curve> {
        let control: Vec<Point> = (0..l_count).map(|j| point_at(i, j)).collect();
        Ok(Curve::BSpline(ogeom_geom::BSplineCurve::new(
            v_knots.clone(),
            control,
            tol,
        )?))
    };
    let end_arc = |j: usize| -> OgeomResult<Curve> {
        let control: Vec<Point> = (0..k_count).map(|i| point_at(i, j)).collect();
        Ok(Curve::BSpline(ogeom_geom::BSplineCurve::new(
            u_knots.clone(),
            control,
            tol,
        )?))
    };
    let rail_first =
        ogeom_algo::make_edge_between(model, border(0)?, v_dom, &vc00, &vc01, tol)?.shape;
    let rail_second =
        ogeom_algo::make_edge_between(model, border(k_count - 1)?, v_dom, &vc10, &vc11, tol)?.shape;
    // A pinched end's arc is the collapsed row: a degenerate edge, which
    // carries its chart image and no curve.
    let collapsed = |model: &mut Model, at: &Shape| -> OgeomResult<Shape> {
        let mut data = ogeom_topo::EdgeData::new_in(tol);
        data.degenerate = true;
        model.add_edge(data, &[at.clone(), at.clone()])
    };
    let arc_start = if pinched[0] {
        collapsed(model, &vc00)?
    } else {
        ogeom_algo::make_edge_between(model, end_arc(0)?, u_dom, &vc00, &vc10, tol)?.shape
    };
    let arc_end = if pinched[1] {
        collapsed(model, &vc01)?
    } else {
        ogeom_algo::make_edge_between(model, end_arc(l_count - 1)?, u_dom, &vc01, &vc11, tol)?.shape
    };
    for rail in [&rail_first, &rail_second] {
        widen_edge(model, rail, fit_target)?;
    }
    // An end arc lies in its cap's plane and ends on the exact touch
    // points, so it owns only its measured distance from the ball's arc,
    // not the whole fit target: an arc held that loosely reads as running
    // along a straight edge it is tangent to (the top edge of a side its
    // cap is flush with) over a stretch either side of the touch.
    for (arc, j, station, collapsed) in [
        (&arc_start, 0, 0, pinched[0]),
        (&arc_end, l_count - 1, n - 1, pinched[1]),
    ] {
        if collapsed {
            continue;
        }
        let curve = end_arc(j)?;
        let (lo, hi) = curve.domain();
        let centre = blend.spine[station];
        let ball = if varies {
            blend.touch_first[station].distance(centre)
        } else {
            radius
        };
        // A bevel's end is measured from its chord, a ball's from its arc.
        let (a, b) = (blend.touch_first[station], blend.touch_second[station]);
        let chord = (b - a) / (b - a).magnitude();
        let mut off: f64 = 0.0;
        for k in 0..=64 {
            let t = lo + (hi - lo) * f64::from(k) / 64.0;
            let p = curve.point_at(t, tol)?;
            let from = if let Some(sections) = &conics {
                // The exact conic, read on a fine polygon of it.
                let (q, w) = sections[station];
                (0..=256)
                    .map(|i| conic_point(q, w, f64::from(i) / 256.0).distance(p))
                    .fold(f64::INFINITY, f64::min)
            } else if ruled.is_some() {
                let along = p - a;
                (along - chord * along.dot(chord)).magnitude()
            } else {
                (p.distance(centre) - ball).abs()
            };
            off = off.max(from);
        }
        widen_edge(model, arc, off * 2.0)?;
    }

    // The crease over the marched window. On a periodic guide the unwrapped
    // window may stand past the stored domain; the curve is the same turn
    // either way, so shift it back in.
    let apex_edge = {
        let (lo, hi) = guide.domain();
        let mut window = (t0, t1);
        if guide.is_periodic() {
            let period = hi - lo;
            while window.1 > hi {
                window = (window.0 - period, window.1 - period);
            }
            while window.0 < lo {
                window = (window.0 + period, window.1 + period);
            }
        }
        ogeom_algo::make_edge_between(model, guide.clone(), window, &va0, &va1, tol)?.shape
    };

    // One connector per host per end: the host's own section in the cap's
    // plane, from the crease to the touch rail. A pinched end has none.
    let connector = |model: &mut Model,
                     host: &SurfaceGeometry,
                     plane: Option<ogeom_math::Plane>,
                     apex: (&Shape, Point),
                     touch: (&Shape, Point)|
     -> OgeomResult<Option<Shape>> {
        match plane {
            Some(plane) => Ok(Some(section_connector(
                model, host, plane, apex, touch, radius, fit_target, tol,
            )?)),
            None => Ok(None),
        }
    };
    let conn_first_0 = connector(model, first, plane0, (&va0, apex0), (&vc00, corner(0, 0)))?;
    let conn_first_1 = connector(
        model,
        first,
        plane1,
        (&va1, apex1),
        (&vc01, corner(0, l_count - 1)),
    )?;
    let conn_second_0 = connector(
        model,
        second,
        plane0,
        (&va0, apex0),
        (&vc10, corner(k_count - 1, 0)),
    )?;
    let conn_second_1 = connector(
        model,
        second,
        plane1,
        (&va1, apex1),
        (&vc11, corner(k_count - 1, l_count - 1)),
    )?;

    // The band face: same-parameter iso pcurves on its own chart, no seam.
    let row_line = |v: f64| -> OgeomResult<PlanarCurve> {
        Ok(ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(Point2::new(0.0, v), ogeom_math::Direction2::X),
            u_dom.0 - 1.0,
            u_dom.1 + 1.0,
        )?
        .into())
    };
    let column_line = |u: f64| -> OgeomResult<PlanarCurve> {
        Ok(ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(Point2::new(u, 0.0), ogeom_math::Direction2::Y),
            v_dom.0 - 1.0,
            v_dom.1 + 1.0,
        )?
        .into())
    };
    ogeom_algo::attach_pcurve(
        model,
        &rail_first,
        column_line(u_dom.0)?,
        blend_id,
        ogeom_topo::Location::identity(),
        v_dom,
    )?;
    ogeom_algo::attach_pcurve(
        model,
        &rail_second,
        column_line(u_dom.1)?,
        blend_id,
        ogeom_topo::Location::identity(),
        v_dom,
    )?;
    ogeom_algo::attach_pcurve(
        model,
        &arc_start,
        row_line(v_dom.0)?,
        blend_id,
        ogeom_topo::Location::identity(),
        u_dom,
    )?;
    ogeom_algo::attach_pcurve(
        model,
        &arc_end,
        row_line(v_dom.1)?,
        blend_id,
        ogeom_topo::Location::identity(),
        u_dom,
    )?;
    let blend_face = {
        let wire = ogeom_algo::make_wire(
            model,
            &[
                arc_start.clone(),
                rail_second.clone(),
                arc_end.reversed(),
                rail_first.reversed(),
            ],
            tol,
        )?
        .shape;
        let face =
            ogeom_algo::make_face_on(model, blend_id, std::slice::from_ref(&wire), tol)?.shape;
        let mid_u = f64::midpoint(u_dom.0, u_dom.1);
        let mid_v = f64::midpoint(v_dom.0, v_dom.1);
        let p = blend_geo.point_at(mid_u, mid_v, tol)?;
        let (du, dv) = blend_geo.d1_at(mid_u, mid_v, tol)?;
        // A bevel's wedge lies between it and the crease: its outward
        // points away from the crease, as a ball's centre lies.
        let reference = if ruled.is_some() {
            let nearest = blend
                .spine
                .iter()
                .enumerate()
                .min_by(|a, b| a.1.distance(p).total_cmp(&b.1.distance(p)))
                .map_or(0, |(i, _)| i);
            p + (p - guide.point_at(blend.along[nearest], tol)?)
        } else {
            touching_ball(&blend.spine, p)
        };
        let towards_centre = (reference - p).dot(du.cross(dv)) > 0.0;
        if towards_centre {
            face
        } else {
            face.reversed()
        }
    };

    // The legs: each host's own surface between the crease and its rail,
    // closed at the ends by the connectors. The ring runs the crease
    // forward, which keeps the leg on its left about the host's normal
    // where, at the middle station, the rail stands to the crease's left;
    // the ring is walked back where it stands to the right.
    let mid = n / 2;
    let crease_mid = guide.point_at(blend.along[mid], tol)?;
    let crease_dir = guide.d1_at(blend.along[mid], tol)?;
    let leg = |model: &mut Model,
               host: &SurfaceGeometry,
               rail: &Shape,
               ends: [&Option<Shape>; 2],
               (touch, (u, v)): (Point, (f64, f64))|
     -> OgeomResult<Shape> {
        let mut edges = vec![apex_edge.clone()];
        edges.extend(ends[1].clone());
        edges.push(rail.reversed());
        edges.extend(ends[0].as_ref().map(Shape::reversed));
        let (du, dv) = host.d1_at(u, v, tol)?;
        if du.cross(dv).dot(crease_dir.cross(touch - crease_mid)) < 0.0 {
            edges = edges.iter().rev().map(Shape::reversed).collect();
        }
        face_from_edges(model, host.clone(), &edges, tol)
    };
    let leg_first = leg(
        model,
        first,
        &rail_first,
        [&conn_first_0, &conn_first_1],
        (blend.touch_first[mid], blend.on_first[mid]),
    )?;
    let leg_second = leg(
        model,
        second,
        &rail_second,
        [&conn_second_0, &conn_second_1],
        (blend.touch_second[mid], blend.on_second[mid]),
    )?;

    // The caps: the section planes, bounded by connector, arc, connector.
    // Outward is out of the marched window: against the guide at the
    // start, along it at the end. The ring runs crease, first touch,
    // second touch, and is walked back where those corners turn against
    // the plane's normal: the arc and the connectors bow toward the
    // crease and never past it, so the corners' turn is the ring's.
    let cap = |model: &mut Model,
               plane: ogeom_math::Plane,
               edges: &[Shape],
               [p, q, r]: [Point; 3],
               outward: Vector|
     -> OgeomResult<Shape> {
        let reach = (radius * 4.0).max(1.0);
        let surface: SurfaceGeometry =
            ogeom_geom::PlaneSurface::over(plane, (-reach, reach), (-reach, reach))?.into();
        let turn = (q - p).cross(r - p).dot(plane.normal().vector());
        let edges: Vec<Shape> = if turn < 0.0 {
            edges.iter().rev().map(Shape::reversed).collect()
        } else {
            edges.to_vec()
        };
        let face = face_from_edges(model, surface, &edges, tol)?;
        if plane.normal().vector().dot(outward) > 0.0 {
            Ok(face)
        } else {
            Ok(face.reversed())
        }
    };
    // The second side's connector back from the rail to the crease.
    let back = |host: &Option<Shape>| host.as_ref().map(|h| vec![h.reversed()]);
    let mut caps = Vec::new();
    if let (Some(plane), Some(c1), Some(c2)) = (plane0, &conn_first_0, back(&conn_second_0)) {
        let mut edges = vec![c1.clone(), arc_start.clone()];
        edges.extend(c2);
        caps.push(cap(
            model,
            plane,
            &edges,
            [apex0, corner(0, 0), corner(k_count - 1, 0)],
            -guide.d1_at(t0, tol)?,
        )?);
    }
    if let (Some(plane), Some(c1), Some(c2)) = (plane1, &conn_first_1, back(&conn_second_1)) {
        let mut edges = vec![c1.clone(), arc_end.clone()];
        edges.extend(c2);
        caps.push(cap(
            model,
            plane,
            &edges,
            [
                apex1,
                corner(0, l_count - 1),
                corner(k_count - 1, l_count - 1),
            ],
            guide.d1_at(t1, tol)?,
        )?);
    }

    let orient = |face: Shape, host_sign: f64| -> Shape {
        let aligned = if additive { -host_sign } else { host_sign };
        if aligned > 0.0 { face } else { face.reversed() }
    };
    let mut faces = vec![
        orient(leg_first, sign_first),
        orient(leg_second, sign_second),
    ];
    faces.push(blend_face);
    faces.extend(caps);
    if let Some(edge) = edge {
        note_rails(
            model, solid, edge, blend_id, &blend_geo, blend, fit_target, tol,
        )?;
    }
    crate::support::finish_wedge(model, solid, edge, &faces, additive, aside, tol)
}

/// Tell the boolean that the band on `band` meets each face of `solid` at
/// `edge` it was built against only along its rail, where that holds: the
/// rail, the band's border at the face, lies on the face's surface within
/// `fit`, and no point of the band stands past that surface from the side
/// its ball rolls on. The wedge's leg on the face splits it along the rail,
/// so the contact the two would be intersected for is known, and on a
/// fitted band, touching its host only within its fit, it is no smooth
/// curve to walk.
#[allow(
    clippy::too_many_arguments,
    reason = "the band, its march and the solid it rounds"
)]
fn note_rails(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    band: ogeom_topo::SurfaceId,
    surface: &SurfaceGeometry,
    blend: &crate::march::MarchedBlend,
    fit: f64,
    tol: Tolerances,
) -> OgeomResult<()> {
    use ogeom_geom::Surface as _;
    const ALONG: u32 = 32;
    let ((u0, u1), (v0, v1)) = surface.domain();
    let along = |k: u32| v0 + (v1 - v0) * f64::from(k) / f64::from(ALONG);
    let mid = blend.len() / 2;
    for face in ogeom_topo::ancestors_of(model, solid, edge, ShapeType::Face)? {
        if !face.location().is_identity() {
            continue;
        }
        let Some(host_id) = model
            .node(&face)
            .and_then(|n| n.data().as_face())
            .map(|d| d.surface)
        else {
            continue;
        };
        let Some(host) = model.geometry().surface(host_id) else {
            continue;
        };
        // The nearest point of the host, where it stands inside the host's
        // domain: a point whose nearest one lies on a bound stands past the
        // host's extent, where there is nothing to meet.
        let ((hu0, hu1), (hv0, hv1)) = host.domain();
        let foot = |p: Point| -> OgeomResult<Option<(Point, f64)>> {
            let found = ogeom_geom::project_on_surface(host, p, 16, tol)?;
            let (u, v) = found.parameters;
            let slack = tol.parametric();
            let on_bound = |x: f64, lo: f64, hi: f64, periodic: bool| {
                !periodic && ((x - lo).abs() <= slack || (x - hi).abs() <= slack)
            };
            if on_bound(u, hu0, hu1, host.is_periodic_u())
                || on_bound(v, hv0, hv1, host.is_periodic_v())
            {
                return Ok(None);
            }
            let side = (p - found.point).dot(host.normal_at(u, v, tol)?.vector());
            Ok(Some((found.point, side)))
        };
        // The border lying on this face, wherever the face's surface
        // reaches it, and over most of the band.
        let mut rail = None;
        for (u, touch) in [(u0, blend.touch_first[mid]), (u1, blend.touch_second[mid])] {
            let (mut inside, mut on) = (0, true);
            for k in 0..=ALONG {
                let p = surface.point_at(u, along(k), tol)?;
                if let Some((q, _)) = foot(p)? {
                    inside += 1;
                    on &= q.distance(p) <= fit;
                }
            }
            if on && inside * 2 > ALONG {
                rail = Some(touch);
                break;
            }
        }
        let Some(touch) = rail else { continue };
        // The ball's side of the host, read at its centre over the middle
        // station's touch.
        let (Some((_, ball)), Some((q, _))) = (foot(blend.spine[mid])?, foot(touch)?) else {
            continue;
        };
        if ball.abs() <= fit || q.distance(touch) > fit {
            continue;
        }
        let mut clear = true;
        'band: for i in 1..8 {
            let u = u0 + (u1 - u0) * f64::from(i) / 8.0;
            for k in 0..=ALONG {
                if let Some((_, side)) = foot(surface.point_at(u, along(k), tol)?)?
                    && side * ball.signum() < -fit
                {
                    clear = false;
                    break 'band;
                }
            }
        }
        if clear {
            ogeom_bool::note_meeting_along_edge(model, band, host_id, tol)?;
        }
    }
    Ok(())
}

/// The host's own curve in a cap's section plane, from the crease vertex to
/// the touch-rail corner: a segment on a planar host, the exact conic the
/// plane cuts from a drum, always the short way round.
#[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
fn section_connector(
    model: &mut Model,
    host: &SurfaceGeometry,
    plane: ogeom_math::Plane,
    from: (&Shape, Point),
    to: (&Shape, Point),
    radius: f64,
    slack: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    if matches!(host, SurfaceGeometry::Plane(_)) {
        return crate::support::segment_between(model, from, to, tol);
    }
    let reach = (radius * 8.0).max(from.1.distance(to.1) * 4.0);
    let section: SurfaceGeometry =
        ogeom_geom::PlaneSurface::over(plane, (-reach, reach), (-reach, reach))?.into();
    // The exact conic where the plane cuts an analytic host; a marched
    // section where the host is a patch and no closed form exists.
    let curves: Vec<Curve> = match ogeom_intersect::surface::surface_surface(&section, host, tol) {
        Ok(ogeom_intersect::surface::Meeting::Along(curves)) => curves,
        Ok(_) => ogeom_bail!(
            Construction,
            "a run-out cap's plane does not cut its host in a curve"
        ),
        Err(ogeom_core::OgeomError::NotDone(_)) => {
            match ogeom_intersect::intersect_surfaces(
                &section,
                host,
                ogeom_intersect::IntersectOptions::default(),
                tol,
            )? {
                ogeom_intersect::SurfaceIntersection::Along(sections) => {
                    sections.into_iter().map(|s| s.curve).collect()
                }
                _ => ogeom_bail!(
                    Construction,
                    "a run-out cap's plane does not cut its host in a curve"
                ),
            }
        }
        Err(e) => return Err(e),
    };
    for curve in curves {
        let pa = ogeom_algo::project_on_curve(&curve, from.1, 64, tol)?;
        let pb = ogeom_algo::project_on_curve(&curve, to.1, 64, tol)?;
        // The rail corner stands a fit error off the exact touch point; the
        // section still owns it, at the band's own slack.
        let slack = slack.max(tol.confusion() * 100.0);
        if pa.distance > slack || pb.distance > slack {
            continue;
        }
        // A conic so long that its ends sit within a few parameter steps of
        // each other (a plane all but along a drum's axis) gives an edge too
        // short in its parameter to sample: the chord below stands for it.
        let span = if curve.is_periodic() {
            let (lo, hi) = curve.domain();
            let d = (pb.parameter - pa.parameter).rem_euclid(hi - lo);
            d.min(hi - lo - d)
        } else {
            (pb.parameter - pa.parameter).abs()
        };
        if span <= tol.parametric() * 1e3 && from.1.distance(to.1) > tol.confusion() {
            break;
        }
        // A long conic (a plane nearly along a drum's axis) places its
        // ends only as finely as its parameter steps; the ends own that.
        for (end, found) in [(from.0, pa.distance), (to.0, pb.distance)] {
            if found > tol.confusion() * 0.5 {
                model.widen(end, ogeom_core::Tolerance::new_in(found * 2.0, tol)?)?;
            }
        }
        let (pa, pb) = (pa.parameter, pb.parameter);
        if curve.is_periodic() {
            let (lo, hi) = curve.domain();
            let period = hi - lo;
            let d = (pb - pa).rem_euclid(period);
            if d <= period - d {
                return Ok(ogeom_algo::make_edge_between(
                    model,
                    curve,
                    (pa, pa + d),
                    from.0,
                    to.0,
                    tol,
                )?
                .shape);
            }
            return Ok(ogeom_algo::make_edge_between(
                model,
                curve,
                (pb, pb + (period - d)),
                to.0,
                from.0,
                tol,
            )?
            .shape
            .reversed());
        }
        if pa <= pb {
            return Ok(
                ogeom_algo::make_edge_between(model, curve, (pa, pb), from.0, to.0, tol)?.shape,
            );
        }
        return Ok(
            ogeom_algo::make_edge_between(model, curve, (pb, pa), to.0, from.0, tol)?
                .shape
                .reversed(),
        );
    }
    // A plane through a drum's axis cuts it along straight lines, and one
    // a hair off the axis in an ellipse so long that its parameter cannot
    // place the corner. Where the chord between the two ends stays on the
    // host within the slack, the chord is the section.
    let slack = slack.max(tol.confusion() * 100.0);
    let mut off: f64 = 0.0;
    for k in 1..8 {
        let p = from.1 + (to.1 - from.1) * (f64::from(k) / 8.0);
        off = off.max(ogeom_algo::project_on_surface(host, p, 32, tol)?.distance);
    }
    if off <= slack {
        let chord = crate::support::segment_between(model, from, to, tol)?;
        model.widen(
            &chord,
            ogeom_core::Tolerance::new_in(off.max(tol.confusion()), tol)?,
        )?;
        return Ok(chord);
    }
    ogeom_bail!(
        Construction,
        "a run-out cap's section does not pass through its own corner"
    )
}
