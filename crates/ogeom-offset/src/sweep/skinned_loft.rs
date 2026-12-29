//! Lofts through many sections, skinned: to a point, aligned, closed, along a motion.

use super::*;

/// The loft to a point: a wire section closing onto a single apex vertex.
///
/// A circle takes the cone the revolved primitives already build, apex on
/// its axis or refused; a polygon takes exact planar triangle walls, sound
/// for *any* apex: a skew pyramid's walls are still triangles.
pub(super) fn loft_to_point(
    model: &mut Model,
    section: &Shape,
    apex: &Shape,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !ogeom_algo::is_wire_closed(model, section, tol)? {
        ogeom_bail!(Construction, "a loft section must be closed");
    }
    let apex_point = {
        let Some(data) = model.node(apex).and_then(|n| n.data().as_vertex()) else {
            ogeom_bail!(Construction, "the apex vertex holds no data");
        };
        apex.transform(model.datums())?.apply(data.point)
    };

    // The circular case: a cone, apex on the axis.
    let edges = explore(model, section, Filter::OfType(ShapeType::Edge))?;
    if edges.len() == 1
        && let Some((Curve::Circle(c), _)) = ogeom_algo::placed_edge_curve(model, &edges[0], tol)?
    {
        let circle = c.circle();
        let axis = circle.frame().z().vector();
        let rise = apex_point - circle.centre();
        let height = rise.dot(axis);
        if rise.cross(axis).magnitude() > tol.confusion() * 10.0 {
            ogeom_bail!(
                Construction,
                "a circle lofts to a point on its own axis; the oblique cone \
                 needs the skinned machinery; see docs/CAPABILITIES.md, offset.loft"
            );
        }
        if height.abs() <= tol.confusion() {
            ogeom_bail!(Construction, "the apex sits in the section's own plane");
        }
        let base = if height > 0.0 {
            circle.frame()
        } else {
            Frame::new(
                circle.centre(),
                -circle.frame().z(),
                circle.frame().x(),
                tol,
            )?
        };
        let mut built =
            ogeom_algo::make_cone(model, base, circle.radius(), 0.0, height.abs(), tol)?;
        built.history.generate(section, built.shape.clone());
        built.history.generate(apex, built.shape.clone());
        return Ok(built);
    }

    // The polygonal case: exact triangle walls to a shared apex.
    let mut corners: Vec<Point> = Vec::new();
    for edge in model.ordered_children_of(section)? {
        let Some((curve, range)) = ogeom_algo::placed_edge_curve(model, &edge, tol)? else {
            ogeom_bail!(Construction, "a section edge has no curve");
        };
        let Curve::Line(line) = curve else {
            ogeom_bail!(
                Construction,
                "a mixed or curved section lofts to a point through the \
                 skinned machinery; see docs/CAPABILITIES.md, offset.loft"
            );
        };
        let t = if edge.orientation() == ogeom_topo::Orientation::Reversed {
            range.1
        } else {
            range.0
        };
        corners.push(ogeom_geom::Curve::Line(line).point_at(t, tol)?);
    }
    if corners.len() < 3 {
        ogeom_bail!(Construction, "a pyramid needs at least three base corners");
    }
    let apex_vertex = ogeom_algo::make_vertex(model, apex_point).shape;
    let base_vertices: Vec<Shape> = corners
        .iter()
        .map(|p| ogeom_algo::make_vertex(model, *p).shape)
        .collect();
    let segment =
        |model: &mut Model, from: (&Shape, Point), to: (&Shape, Point)| -> OgeomResult<Shape> {
            let line = ogeom_geom::LineCurve::segment(from.1, to.1, tol)?;
            let curve: Curve = line.into();
            let domain = curve.domain();
            Ok(make_edge_between(model, curve, domain, from.0, to.0, tol)?.shape)
        };
    let count = corners.len();
    let mut base_edges = Vec::with_capacity(count);
    let mut rails = Vec::with_capacity(count);
    for i in 0..count {
        let next = (i + 1) % count;
        base_edges.push(segment(
            model,
            (&base_vertices[i], corners[i]),
            (&base_vertices[next], corners[next]),
        )?);
        rails.push(segment(
            model,
            (&base_vertices[i], corners[i]),
            (&apex_vertex, apex_point),
        )?);
    }
    let centroid = {
        let mut c = Vector::new(0.0, 0.0, 0.0);
        for p in &corners {
            c += p.to_vector();
        }
        #[allow(clippy::cast_precision_loss)]
        Point::from_vector(c / count as f64 / 4.0 * 3.0 + apex_point.to_vector() / 4.0)
    };
    let planar = |model: &mut Model, pts: [Point; 3], walk: Vec<Shape>| -> OgeomResult<Shape> {
        let n = (pts[1] - pts[0]).cross(pts[2] - pts[0]);
        let m = n.magnitude();
        if m <= tol.confusion() {
            ogeom_bail!(Construction, "a wall of the pyramid is degenerate");
        }
        let mut outward = n / m;
        // The walk runs round `n`; where that points into the pyramid (a
        // section wound the other way about the apex, as a mirror leaves
        // it) the walk is turned round, so the wall's ring runs
        // counterclockwise about its outward normal.
        let walk = if outward.dot(pts[0] - centroid) < 0.0 {
            outward = -outward;
            walk.iter().rev().map(Shape::reversed).collect()
        } else {
            walk
        };
        let plane = ogeom_math::Plane::through(pts[0], Direction::new(outward, tol)?);
        let mut reach = 1.0_f64;
        for p in pts {
            reach = reach.max(p.distance(pts[0]) * 2.0);
        }
        let surface: SurfaceGeometry =
            PlaneSurface::over(plane, (-reach, reach), (-reach, reach))?.into();
        let id = model.geometry_mut().add_surface(surface.clone());
        let signed = {
            let (du, dv) = {
                use ogeom_geom::Surface as _;
                surface.d1_at(0.0, 0.0, tol)?
            };
            du.cross(dv).dot(outward) >= 0.0
        };
        let mut wired = Vec::with_capacity(walk.len());
        for used in &walk {
            let (curve, range) = spine_curve_of(model, used)?;
            let Some(pcurve) = ogeom_intersect::exact_pcurve_of(&curve, &surface, tol) else {
                ogeom_bail!(Construction, "a wall edge has no closed-form pcurve");
            };
            ogeom_algo::attach_pcurve(
                model,
                used,
                pcurve,
                id,
                ogeom_topo::Location::identity(),
                range,
            )?;
            wired.push(used.clone());
        }
        let wire = ogeom_algo::make_wire(model, &wired, tol)?.shape;
        let face = ogeom_algo::make_face_on(model, id, std::slice::from_ref(&wire), tol)?.shape;
        Ok(if signed { face } else { face.reversed() })
    };
    let mut faces = Vec::with_capacity(count + 1);
    for i in 0..count {
        let next = (i + 1) % count;
        faces.push(planar(
            model,
            [corners[i], corners[next], apex_point],
            vec![
                base_edges[i].clone(),
                rails[next].clone(),
                rails[i].reversed(),
            ],
        )?);
    }
    // The base cap: all corners, its ring counterclockwise about its
    // outward normal, which runs it against the walls.
    faces.push({
        let n = (corners[1] - corners[0]).cross(corners[2] - corners[0]);
        let mut outward = n / n.magnitude();
        if outward.dot(corners[0] - centroid) < 0.0 {
            outward = -outward;
        }
        // Twice the base's vector area, as its corners run (Newell).
        let mut winding = Vector::new(0.0, 0.0, 0.0);
        for i in 0..count {
            winding += corners[i]
                .to_vector()
                .cross(corners[(i + 1) % count].to_vector());
        }
        let base_walk: Vec<Shape> = if winding.dot(outward) < 0.0 {
            (0..count).rev().map(|i| base_edges[i].reversed()).collect()
        } else {
            base_edges.clone()
        };
        let plane = ogeom_math::Plane::through(corners[0], Direction::new(outward, tol)?);
        let mut reach = 1.0_f64;
        for p in &corners {
            reach = reach.max(p.distance(corners[0]) * 2.0);
        }
        let surface: SurfaceGeometry =
            PlaneSurface::over(plane, (-reach, reach), (-reach, reach))?.into();
        let id = model.geometry_mut().add_surface(surface.clone());
        for used in &base_walk {
            let (curve, range) = spine_curve_of(model, used)?;
            let Some(pcurve) = ogeom_intersect::exact_pcurve_of(&curve, &surface, tol) else {
                ogeom_bail!(Construction, "a base edge has no closed-form pcurve");
            };
            ogeom_algo::attach_pcurve(
                model,
                used,
                pcurve,
                id,
                ogeom_topo::Location::identity(),
                range,
            )?;
        }
        let wire = ogeom_algo::make_wire(model, &base_walk, tol)?.shape;
        let face = ogeom_algo::make_face_on(model, id, std::slice::from_ref(&wire), tol)?.shape;
        let signed = {
            use ogeom_geom::Surface as _;
            let (du, dv) = surface.d1_at(0.0, 0.0, tol)?;
            du.cross(dv).dot(outward) >= 0.0
        };
        if signed { face } else { face.reversed() }
    });

    let sewn = sew(model, &faces, tol)?;
    if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
        ogeom_bail!(Construction, "the pyramid did not close");
    }
    let mut built = make_solid(model, std::slice::from_ref(&sewn.shells[0]))?;
    built.history.generate(section, built.shape.clone());
    built.history.generate(apex, built.shape.clone());
    Ok(built)
}

/// Loft through sections with the start of each row named by the caller.
///
/// [`make_loft_skinned`] leaves alignment to each section's own traversal
/// start; this sibling takes one hint per section (a point near where its
/// row should begin) and rotates each sampling there, which is how a
/// caller untwists a loft whose wires happen to start in different places.
///
/// History as [`make_loft_skinned`]'s. The wall is one fitted face round
/// the loop, so every edge of each section generates it and it carries
/// `SWEEP_SIDE` derived from all the first section's edges; a section
/// vertex has a path edge only where the wall's seam runs from it.
///
/// # Errors
///
/// As [`make_loft_skinned`], and additionally if the hints do not pair up
/// with the sections.
pub fn make_loft_skinned_aligned(
    model: &mut Model,
    sections: &[Shape],
    hints: &[Point],
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if hints.len() != sections.len() {
        ogeom_bail!(
            Construction,
            "{} hints against {} sections; each section names its own start",
            hints.len(),
            sections.len()
        );
    }
    if sections.len() < 2 {
        ogeom_bail!(Construction, "a loft needs at least two sections");
    }
    let mut loops: Vec<Section> = Vec::with_capacity(sections.len());
    let mut planes: Vec<Plane> = Vec::with_capacity(sections.len());
    for (wire, hint) in sections.iter().zip(hints) {
        if model.kind_of(wire)? != ShapeType::Wire {
            ogeom_bail!(Construction, "a loft section is a closed wire");
        }
        if !ogeom_algo::is_wire_closed(model, wire, tol)? {
            ogeom_bail!(Construction, "a loft section must be closed");
        }
        let Some(plane) = ogeom_algo::find_plane(model, wire, tol)? else {
            ogeom_bail!(Construction, "a loft section must be planar");
        };
        planes.push(plane);
        loops.push(Section::Loop(section_loop(model, wire, Some(*hint), tol)?));
    }
    let skin = Skin::sections(loops, false)?;
    let rows = &skin.rows;
    let outward0 = {
        let towards = rows[1][0] - rows[0][0];
        let n = planes[0].normal().vector();
        if n.dot(towards) > 0.0 { -n } else { n }
    };
    let outward1 = {
        let towards = rows[rows.len() - 2][0] - rows[rows.len() - 1][0];
        let n = planes[planes.len() - 1].normal().vector();
        if n.dot(towards) > 0.0 { -n } else { n }
    };
    let mut built = skinned_solid(
        model,
        &skin,
        (EndCap::Plane(outward0), EndCap::Plane(outward1)),
        tolerance,
        tol,
    )?;
    for section in sections {
        built.history.generate(section, built.shape.clone());
    }
    state_new_gaps(model, sections, &built.shape, tol)?;
    traced_loft(model, built, sections, tolerance, tol)
}

/// Loft a ring through closed planar sections that loop back to the first.
///
/// [`make_loft_skinned`]'s closed sibling: the sections are sampled the same
/// way, the skin runs through all of them and back to the start, C1 across
/// the loop, and there are no caps: the result bounds itself the way a
/// torus does. The sections are *not* repeated: the loop-back is the
/// construction's own.
///
/// The closed join costs freedom: a sparse loop fits only loosely, and the
/// refusal quotes the deviation it honestly reached. A loop that wants a
/// tight tolerance wants sections dense enough to bend around: in
/// practice, a dozen and up.
///
/// History: the one face is generated by every edge of each section and
/// carries `SWEEP_SIDE` derived from the first section's edges; the seam
/// running round the loop from the first section's start is its start
/// vertex's path, with `SWEEP_RAIL`.
///
/// # Errors
///
/// As [`make_loft_skinned`], needing at least three sections;
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if the closed
/// skin cannot reach the tolerance.
pub fn make_loft_skinned_closed(
    model: &mut Model,
    sections: &[Shape],
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if sections.len() < 3 {
        ogeom_bail!(Construction, "a closed loft needs at least three sections");
    }
    let mut loops: Vec<Section> = Vec::with_capacity(sections.len());
    for wire in sections {
        if model.kind_of(wire)? != ShapeType::Wire {
            ogeom_bail!(Construction, "a loft section is a closed wire");
        }
        if !ogeom_algo::is_wire_closed(model, wire, tol)? {
            ogeom_bail!(Construction, "a loft section must be closed");
        }
        if ogeom_algo::find_plane(model, wire, tol)?.is_none() {
            ogeom_bail!(Construction, "a loft section must be planar");
        }
        loops.push(Section::Loop(section_loop(model, wire, None, tol)?));
    }
    let skin = Skin::sections(loops, true)?;
    let mut built = closed_skinned_solid(model, &skin, tolerance, tol)?;
    for section in sections {
        built.history.generate(section, built.shape.clone());
    }
    state_new_gaps(model, sections, &built.shape, tol)?;
    traced_rings(model, built, sections, true, tolerance, tol)
}

/// A loft through circles standing coaxial on parallel planes: the solid of
/// revolution of the meridian through their radii, a spline through them
/// in the half-plane of the first circle's start. `None` where the
/// sections are anything else.
fn coaxial_circles_loft(
    model: &mut Model,
    sections: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let Some(stack) = coaxial_stack(model, sections, tol)? else {
        return Ok(None);
    };
    if stack
        .heights
        .windows(2)
        .any(|w| w[1] <= w[0] + tol.confusion())
    {
        return Ok(None);
    }
    let meridian = stack.meridian();
    let degree = (meridian.len() - 1).min(3);
    let fitted = ogeom_geom::fit::fit_points(&meridian, degree, tol.confusion() * 1e-3, tol)?;
    revolved_stack(model, &stack, Some(fitted.curve.into()), tol).map(Some)
}

/// Circles standing coaxial on parallel planes, one per section, each
/// section a wire of one circular edge.
pub(super) struct CoaxialStack {
    /// The circles, placed.
    pub(super) circles: Vec<Circle>,
    /// The first circle's centre.
    pub(super) base: Point,
    /// The unit axis, from the first circle's centre to the last's.
    pub(super) axis: Vector,
    /// The first circle's own `x`: the half-plane the meridian lies in.
    pub(super) x: Vector,
    /// Each circle's height along `axis` above `base`.
    pub(super) heights: Vec<f64>,
}

impl CoaxialStack {
    /// The meridian's points: each circle's rim in the half-plane of `x`.
    pub(super) fn meridian(&self) -> Vec<Point> {
        self.circles
            .iter()
            .zip(&self.heights)
            .map(|(c, h)| self.base + self.axis * *h + self.x * c.radius())
            .collect()
    }
}

/// The sections as a [`CoaxialStack`]: every section a wire of one
/// circular edge, the circles' centres on one line and their planes square
/// to it. The heights are in the sections' order, whatever that is. `None`
/// where the sections are anything else, or the first and last circles
/// stand on one plane.
pub(super) fn coaxial_stack(
    model: &Model,
    sections: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Option<CoaxialStack>> {
    let mut circles = Vec::with_capacity(sections.len());
    for wire in sections {
        if model.kind_of(wire)? != ShapeType::Wire {
            return Ok(None);
        }
        let edges = model.ordered_children_of(wire)?;
        let [edge] = edges.as_slice() else {
            return Ok(None);
        };
        let Some((Curve::Circle(c), _)) = ogeom_algo::placed_edge_curve(model, edge, tol)? else {
            return Ok(None);
        };
        circles.push(c.circle());
    }
    let first = circles[0].frame();
    let (c0, z0) = (first.origin(), first.z().vector());
    let last = circles[circles.len() - 1].centre();
    let rise = last - c0;
    if rise.magnitude() <= tol.confusion() {
        return Ok(None);
    }
    let z = rise / rise.magnitude();
    if z.cross(z0).magnitude() > tol.angular() {
        return Ok(None);
    }
    let mut heights = Vec::with_capacity(circles.len());
    for c in &circles {
        let off = c.centre() - c0;
        if off.cross(z).magnitude() > tol.confusion() * 10.0
            || c.frame().z().vector().cross(z).magnitude() > tol.angular()
        {
            return Ok(None);
        }
        heights.push(off.dot(z));
    }
    Ok(Some(CoaxialStack {
        circles,
        base: c0,
        axis: z,
        x: first.x().vector(),
        heights,
    }))
}

/// The solid of revolution of `stack`'s profile: the axis between its end
/// heights, the radii out to its end circles, and between them `side`
/// from the first rim to the last, or, without one, the straight segments
/// through every rim of the meridian.
pub(super) fn revolved_stack(
    model: &mut Model,
    stack: &CoaxialStack,
    side: Option<ogeom_geom::Curve>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let (c0, z, x) = (stack.base, stack.axis, stack.x);
    let heights = &stack.heights;
    let meridian = stack.meridian();
    let top = c0 + z * heights[heights.len() - 1];
    let vertex = |model: &mut Model, p: Point| ogeom_algo::make_vertex(model, p).shape;
    let (v_axis0, v_axis1) = (vertex(model, c0), vertex(model, top));
    let segment =
        |model: &mut Model, a: (&Shape, Point), b: (&Shape, Point)| -> OgeomResult<Shape> {
            let line: ogeom_geom::Curve = LineCurve::segment(a.1, b.1, tol)?.into();
            let range = line.domain();
            Ok(make_edge_between(model, line, range, a.0, b.0, tol)?.shape)
        };
    let mut ring = Vec::with_capacity(meridian.len() + 2);
    let v_rim1 = match side {
        Some(spline) => {
            let (v_rim0, v_rim1) = (
                vertex(model, meridian[0]),
                vertex(model, meridian[meridian.len() - 1]),
            );
            ring.push(segment(model, (&v_axis0, c0), (&v_rim0, meridian[0]))?);
            let domain = spline.domain();
            ring.push(make_edge_between(model, spline, domain, &v_rim0, &v_rim1, tol)?.shape);
            v_rim1
        }
        None => {
            let rims: Vec<Shape> = meridian.iter().map(|p| vertex(model, *p)).collect();
            ring.push(segment(model, (&v_axis0, c0), (&rims[0], meridian[0]))?);
            for k in 0..meridian.len() - 1 {
                ring.push(segment(
                    model,
                    (&rims[k], meridian[k]),
                    (&rims[k + 1], meridian[k + 1]),
                )?);
            }
            rims[rims.len() - 1].clone()
        }
    };
    ring.push(segment(
        model,
        (&v_rim1, meridian[meridian.len() - 1]),
        (&v_axis1, top),
    )?);
    ring.push(segment(model, (&v_axis1, top), (&v_axis0, c0))?);
    let wire = ogeom_algo::make_wire(model, &ring, tol)?.shape;
    // Framed from a point inside the profile: a plane's own origin is
    // where its face is read when it carries no trims.
    let inside = c0
        + z * (heights[heights.len() - 1] * 0.5)
        + x * (stack
            .circles
            .iter()
            .map(|c| c.radius())
            .fold(f64::INFINITY, f64::min)
            * 0.5);
    let plane = Plane::new(Frame::new(
        inside,
        Direction::new(z.cross(x), tol)?,
        Direction::new(x, tol)?,
        tol,
    )?);
    let face = ogeom_algo::make_face(model, PlaneSurface::new(plane).into(), &[wire], tol)?.shape;
    let axis = ogeom_math::Axis {
        location: c0,
        direction: Direction::new(z, tol)?,
    };
    ogeom_algo::make_revolution(model, &face, axis, core::f64::consts::TAU, tol)
}

/// A loft through sections of one edge count, every vertex a corner: one
/// strip per edge through all the sections, meeting its neighbours along
/// seams through the matched corners, each strip a plane wherever its rows
/// share one. `None` where the sections do not pair edge for edge. Where
/// `along` moves the first section onto the others, the strips are held to
/// that motion between the sections too.
fn cornered_loft(
    model: &mut Model,
    sections: &[Shape],
    along: Option<SectionMotion<'_>>,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let mut rings: Vec<Vec<Shape>> = Vec::with_capacity(sections.len());
    for wire in sections {
        if model.kind_of(wire)? != ShapeType::Wire || !ogeom_algo::is_wire_closed(model, wire, tol)?
        {
            return Ok(None);
        }
        rings.push(model.ordered_children_of(wire)?);
    }
    let count = rings[0].len();
    if count < 2 || rings.iter().any(|r| r.len() != count) {
        return Ok(None);
    }
    let (Some(plane0), Some(plane1)) = (
        ogeom_algo::find_plane(model, &sections[0], tol)?,
        ogeom_algo::find_plane(model, &sections[sections.len() - 1], tol)?,
    ) else {
        return Ok(None);
    };
    const ALONG: usize = 16;
    // Every edge of every section, read in its ring's sense at a fraction
    // of its parameter range.
    let mut edge_curves: Vec<Vec<(ogeom_geom::Curve, (f64, f64))>> =
        Vec::with_capacity(rings.len());
    for ring in &rings {
        let mut per_edge = Vec::with_capacity(count);
        for edge in ring {
            let Some((curve, range)) = ogeom_algo::placed_edge_curve(model, edge, tol)? else {
                ogeom_bail!(Construction, "a section edge has no curve");
            };
            let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
            per_edge.push((curve, if reversed { (range.1, range.0) } else { range }));
        }
        edge_curves.push(per_edge);
    }
    let edge_at = |s: usize, e: usize, f: f64| -> OgeomResult<Point> {
        let (curve, (a, b)) = &edge_curves[s][e];
        curve.point_at(a + (b - a) * f, tol)
    };
    let samples: Vec<Vec<Vec<Point>>> = (0..rings.len())
        .map(|s| {
            (0..count)
                .map(|e| fractions(ALONG).iter().map(|f| edge_at(s, e, *f)).collect())
                .collect()
        })
        .collect::<OgeomResult<_>>()?;
    let corners = |model: &mut Model, s: usize| -> Vec<Shape> {
        (0..count)
            .map(|e| ogeom_algo::make_vertex(model, samples[s][e][0]).shape)
            .collect()
    };
    let (from, to) = (corners(model, 0), corners(model, sections.len() - 1));
    let middle = &samples[sections.len() / 2];
    let hint = {
        let all: Vec<Point> = middle.iter().flatten().copied().collect();
        #[allow(clippy::cast_precision_loss)]
        let n = all.len() as f64;
        Point::from_vector(
            all.iter()
                .fold(Vector::new(0.0, 0.0, 0.0), |acc, p| acc + p.to_vector())
                / n,
        )
    };
    let mut faces = Vec::with_capacity(count + 2);
    let (mut bottoms, mut tops) = (Vec::with_capacity(count), Vec::with_capacity(count));
    let mut first_rail: Option<Shape> = None;
    let mut prev_rail: Option<Shape> = None;
    for e in 0..count {
        let skin = match along {
            Some(motion) => Skin::swept(
                move |f, s| {
                    if s.fract() == 0.0 {
                        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                        let i = s as usize;
                        return edge_at(i, e, f);
                    }
                    Ok(motion(s)?.apply(edge_at(0, e, f)?))
                },
                fractions(ALONG),
                (0, rings.len() - 1),
                false,
            )?,
            None => Skin::columns(
                |f| (0..rings.len()).map(|s| edge_at(s, e, f)).collect(),
                fractions(ALONG),
                false,
                true,
                false,
            )?,
        };
        let next = (e + 1) % count;
        let last_rail = if e + 1 == count {
            first_rail.clone()
        } else {
            None
        };
        let strip = skinned_strip(
            model,
            &skin,
            (&from[e], &from[next], &to[e], &to[next]),
            [None, None, prev_rail.as_ref(), last_rail.as_ref()],
            hint,
            false,
            tolerance,
            tol,
        )?;
        if e == 0 {
            first_rail = Some(strip.rail0.clone());
        }
        prev_rail = Some(strip.rail1.clone());
        faces.push(strip.face.clone());
        bottoms.push(strip.bottom);
        tops.push(strip.top);
    }
    let towards = hint - samples[0][0][0];
    let n0 = plane0.normal().vector();
    let n0 = if n0.dot(towards) > 0.0 { -n0 } else { n0 };
    let away = hint - samples[sections.len() - 1][0][0];
    let n1 = plane1.normal().vector();
    let n1 = if n1.dot(away) > 0.0 { -n1 } else { n1 };
    faces.push(plane_cap(model, samples[0][0][0], n0, &[bottoms], tol)?);
    faces.push(plane_cap(
        model,
        samples[sections.len() - 1][0][0],
        n1,
        &[tops],
        tol,
    )?);
    let sewn = sew(model, &faces, tol)?;
    if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
        ogeom_bail!(Construction, "the cornered loft did not close");
    }
    Ok(Some(make_solid(model, &sewn.shells)?))
}

/// A planar cap through `at`, facing `outward`, bounded by loops of spline
/// or line edges lying in it; each edge's trim is its exact projection into
/// the plane's chart.
fn plane_cap(
    model: &mut Model,
    at: Point,
    outward: Vector,
    loops: &[Vec<Shape>],
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let cap_plane = Plane::through(at, Direction::new(outward, tol)?);
    let mut reach = 1.0_f64;
    for edges in loops {
        for edge in edges {
            let (curve, range) = spine_curve_of(model, edge)?;
            for k in 0..8 {
                let p = curve.point_at(range.0 + (range.1 - range.0) * f64::from(k) / 8.0, tol)?;
                reach = reach.max(p.distance(at) * 2.0);
            }
        }
    }
    let surface: SurfaceGeometry =
        PlaneSurface::over(cap_plane, (-reach, reach), (-reach, reach))?.into();
    // Each loop keeps the material on its left about `outward`: the one
    // enclosing the most turns positively, any other negatively, and a loop
    // walked against that is walked back.
    let turns: Vec<f64> = loops
        .iter()
        .map(|edges| ring_turning(model, edges, outward, tol))
        .collect::<OgeomResult<_>>()?;
    let outer = turns
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))
        .map_or(0, |(i, _)| i);
    let mut wires = Vec::with_capacity(loops.len());
    for (i, (edges, turn)) in loops.iter().zip(&turns).enumerate() {
        let ring = if (*turn > 0.0) == (i == outer) {
            edges.clone()
        } else {
            walked_back(edges)
        };
        wires.push(ogeom_algo::make_wire(model, &ring, tol)?.shape);
    }
    let face = ogeom_algo::make_face(model, surface, &wires, tol)?.shape;
    let cap_id = {
        let Some(ogeom_topo::NodeData::Face(data)) = model.node(&face).map(|n| n.data()) else {
            ogeom_bail!(Construction, "the cap holds no face data");
        };
        data.surface
    };
    let frame = cap_plane.frame();
    let flat = |p: Point| {
        let local = frame.to_local(p);
        Point2::new(local.x, local.y)
    };
    for edges in loops {
        for edge in edges {
            let (curve, range) = spine_curve_of(model, edge)?;
            let pcurve: ogeom_geom::PlanarCurve = match &curve {
                ogeom_geom::Curve::BSpline(bs) => {
                    let control2: Vec<Point2> = bs
                        .control_points()
                        .iter()
                        .map(|w| flat(w.point()))
                        .collect();
                    ogeom_geom::BSpline2d::new(bs.knots().clone(), control2, tol)?.into()
                }
                ogeom_geom::Curve::Line(line) => {
                    let axis = line.axis();
                    let origin = flat(axis.location);
                    let ahead = flat(axis.location + axis.direction.vector());
                    ogeom_geom::Line2d::over(
                        ogeom_math::Axis2::through(origin, ahead, tol)?,
                        range.0,
                        range.1,
                    )?
                    .into()
                }
                _ => ogeom_bail!(Construction, "a cap edge is neither a spline nor a line"),
            };
            ogeom_algo::attach_pcurve(
                model,
                edge,
                pcurve,
                cap_id,
                ogeom_topo::Location::identity(),
                range,
            )?;
        }
    }
    Ok(face)
}

/// Loft a solid through many closed planar sections, skinned smoothly.
///
/// The sections are sampled at matched arc-length fractions from their own
/// traversal starts (aligning those starts is the caller's authorship),
/// and the skin holds every section to `tolerance`, between the samples as
/// well as at them: the sampling round a section is refined where the skin
/// misses it. The caps are the first and last sections' own planes.
///
/// A trailing vertex closes the solid on that point instead of a last cap.
/// The skin runs smoothly on to it wherever that wall stays unfolded
/// between the last section and the point; where it would fold through
/// itself (sections turned against each other bend its rows into a figure
/// eight there), the last section reaches the point by the straight cone
/// over it instead, with an edge where the two meet.
///
/// The history records each section edge as generating the walls it
/// lies on and each section vertex the edges through it; the start cap
/// carries `SWEEP_BOTTOM` from the first section and the end cap
/// `SWEEP_TOP` from the last.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if fewer than
/// two sections, a section is open or not planar;
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if
/// the skin cannot reach the tolerance.
pub fn make_loft_skinned(
    model: &mut Model,
    sections: &[Shape],
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let built = loft_skinned_along(model, sections, None, false, tolerance, tol)?;
    state_new_gaps(model, sections, &built.shape, tol)?;
    traced_loft(model, built, sections, tolerance, tol)
}

/// A loft's records traced per section edge (see [`traced::traced`]): each
/// closed section's edges generate the walls they lie on and each of its
/// vertices the rail through it; the first section's face is the start
/// cap and the last's the end cap, each named after its own section. A
/// section is a wire or a closed edge; a trailing vertex is the apex.
pub(crate) fn traced_loft(
    model: &mut Model,
    built: Built,
    sections: &[Shape],
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    traced_rings(model, built, sections, false, tolerance, tol)
}

/// [`traced_loft`], or where `closed` the loft loops back to its first
/// section and has no caps.
fn traced_rings(
    model: &mut Model,
    mut built: Built,
    sections: &[Shape],
    closed: bool,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let rings: Vec<&Shape> = sections
        .iter()
        .filter(|s| {
            model
                .kind_of(s)
                .is_ok_and(|k| matches!(k, ShapeType::Wire | ShapeType::Edge))
        })
        .collect();
    let (Some(first), Some(last)) = (rings.first().copied(), rings.last().copied()) else {
        return Ok(built);
    };
    let far = match sections.last() {
        Some(s) if !closed && s.is_same(last) && !last.is_same(first) => {
            ogeom_topo::explore_unique(model, last, ShapeType::Vertex)?
                .first()
                .map(|v| traced::point_of(model, v))
                .transpose()?
        }
        _ => None,
    };
    for (k, ring) in rings.iter().enumerate() {
        let ends = traced::SweepEnds {
            start: ogeom_algo::find_plane(model, ring, tol)?,
            far: if k == 0 { far } else { None },
            caps: k == 0,
            carried: Vec::new(),
            further: Vec::new(),
            images_on_earlier_caps: false,
        };
        built = traced::traced(model, built, ring, ring, &ends, tolerance, tol)?;
    }
    // The end cap is the last section's.
    if far.is_some() {
        for face in ogeom_topo::explore_unique(model, &built.shape, ShapeType::Face)? {
            let top = model
                .provenance_of(&face)
                .and_then(ogeom_core::Provenance::role)
                == Some(ogeom_algo::sweep::roles::SWEEP_TOP);
            if top {
                model.set_derived(
                    &face,
                    std::slice::from_ref(last),
                    ogeom_algo::sweep::roles::SWEEP_TOP,
                )?;
                built.history.generate(last, face);
            }
        }
    }
    Ok(built)
}

/// The motion carrying a loft's first section to where the sections stand
/// at `s`, a section's index (a fraction of the way between two sections
/// between them): the sections of a sweep are one section moved.
pub(super) type SectionMotion<'a> = &'a dyn Fn(f64) -> OgeomResult<Transform>;

/// [`make_loft_skinned`], and where `along` is given the sections are the
/// first one moved by it and the skin is held to that motion between them
/// as well as to the sections. Where `exact_ends` asks it too, a loop of
/// one edge with an exact rational form is carried in that form, so the
/// skin's end rows are the end sections exactly (see [`Carried`]).
pub(super) fn loft_skinned_along(
    model: &mut Model,
    sections: &[Shape],
    along: Option<SectionMotion<'_>>,
    exact_ends: bool,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if sections.len() < 2 {
        ogeom_bail!(Construction, "a loft needs at least two sections");
    }
    let last = &sections[sections.len() - 1];
    let apex = if model.kind_of(last)? == ShapeType::Vertex {
        Some(traced::point_of(model, last)?)
    } else {
        None
    };
    // The smooth skin through two sections is the ruled one, and that is
    // built exactly: a drum or cone between circles, planes between
    // polygons.
    if sections.len() == 2
        && apex.is_none()
        && along.is_none()
        && let Ok(built) = loft_plain(model, &sections[0], &sections[1], tol)
    {
        return Ok(built);
    }
    if sections.len() > 2 && apex.is_none() {
        if let Some(built) = coaxial_circles_loft(model, sections, tol)? {
            return Ok(built);
        }
        if let Some(built) = cornered_loft(model, sections, along, tolerance, tol)? {
            return Ok(built);
        }
    }
    // A trailing vertex is the apex form: the skin narrows to a point and
    // the solid closes there without a cap.
    let wires = &sections[..sections.len() - usize::from(apex.is_some())];
    let mut loops: Vec<Section> = Vec::with_capacity(sections.len() + 1);
    let mut cap_planes: Vec<Option<Plane>> = Vec::with_capacity(wires.len());
    for wire in wires {
        if model.kind_of(wire)? != ShapeType::Wire {
            ogeom_bail!(Construction, "a loft section is a wire");
        }
        if !ogeom_algo::is_wire_closed(model, wire, tol)? {
            ogeom_bail!(Construction, "a loft section must be closed");
        }
        // Planarity is a *cap's* requirement, not the fit's: only the
        // sections a cap will stand on must hold a plane. A wavy middle
        // section skins fine.
        cap_planes.push(ogeom_algo::find_plane(model, wire, tol)?);
        loops.push(Section::Loop(section_loop(model, wire, None, tol)?));
    }
    // Sections moved along a path are one section, wound alike already; a
    // loft to a point settles for itself what a section turned against the
    // ones before it makes.
    if along.is_none() && apex.is_none() {
        wound_alike(&mut loops);
    }
    // A planar end is capped by its plane; one that is not (a wavy rim),
    // by a patch skinned from the ring to a point inside it.
    let outward_at = |rows: &[Vec<Point>], planes: &[Option<Plane>], end: bool| -> EndCap {
        let (i, j) = if end {
            (rows.len() - 1, rows.len() - 2)
        } else {
            (0, 1)
        };
        let Some(plane) = &planes[i] else {
            return EndCap::Skinned;
        };
        let towards = rows[j][0] - rows[i][0];
        let n = plane.normal().vector();
        EndCap::Plane(if n.dot(towards) > 0.0 { -n } else { n })
    };
    let mut built = if let Some(apex) = apex {
        // The skin runs smoothly through the sections and on to the point,
        // where that holds: past a section turned against the ones before
        // it, its rows shrink through a figure eight and come out wound the
        // other way, the wall near the point folded through itself and
        // facing into the material there. Such a skin is not built; the
        // last section closes on the point by the straight cone over it
        // instead, which cannot fold.
        let sections_only = (loops.len() >= 2).then(|| loops.clone());
        if sections_only.is_none()
            && let Some(Section::Loop(ring)) = loops.first()
        {
            // One ring to a point is exact machinery's job when it can be;
            // the skin still needs two rows to shape the wall, so a middle
            // row is interpolated halfway toward the apex. That skin is
            // the cone already.
            let half = Section::Halfway(ring.clone(), apex);
            loops.push(half);
        }
        loops.push(Section::Point(apex));
        let skin = Skin::sections(loops, false)?;
        let smooth = match outward_at(&skin.rows, &cap_planes, false) {
            EndCap::Plane(outward0) => {
                let unfolded_from = match sections_only {
                    Some(_) => {
                        let vs = skin.row_parameters()?;
                        Some(vs[vs.len() - 2])
                    }
                    None => None,
                };
                skinned_solid_to_apex(model, &skin, outward0, unfolded_from, tolerance, tol)?
            }
            EndCap::Skinned | EndCap::Apex(_) => {
                ogeom_bail!(
                    Construction,
                    "a loft to a point starts from a planar section; a cap stands on it"
                );
            }
        };
        match (smooth, sections_only) {
            (Some(built), _) => built,
            (None, Some(sections)) => {
                let skin = Skin::sections(sections, false)?;
                let outward0 = outward_at(&skin.rows, &cap_planes, false);
                skinned_solid(model, &skin, (outward0, EndCap::Apex(apex)), tolerance, tol)?
            }
            (None, None) => {
                ogeom_bail!(Construction, "a cone over one section folded");
            }
        }
    } else {
        let skin = match along {
            Some(motion) => {
                let Some(Section::Loop(first)) = loops.first().cloned() else {
                    ogeom_bail!(Construction, "a loft's first section is a loop");
                };
                let carried = if exact_ends {
                    carried_section(model, sections, motion, tol)?
                } else {
                    None
                };
                let mut skin = Skin::swept(
                    move |f, s| {
                        if s.fract() == 0.0 {
                            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                            let i = s as usize;
                            return Ok(loops[i].at(f));
                        }
                        Ok(motion(s)?.apply(first.at(f)))
                    },
                    fractions(AROUND_SECTION),
                    (0, sections.len() - 1),
                    true,
                )?;
                skin.carried = carried;
                skin
            }
            None => Skin::sections(loops, false)?,
        };
        let outward0 = outward_at(&skin.rows, &cap_planes, false);
        let outward1 = outward_at(&skin.rows, &cap_planes, true);
        skinned_solid(model, &skin, (outward0, outward1), tolerance, tol)?
    };
    for section in sections {
        built.history.generate(section, built.shape.clone());
    }
    Ok(built)
}
