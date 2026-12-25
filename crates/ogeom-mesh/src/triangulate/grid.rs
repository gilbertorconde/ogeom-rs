//! The interior points of a region: a grid refined against the surface's sag.

use super::*;

/// Add interior points wherever the surface deviates from flat by more than the
/// deflection allows.
///
/// The two parameter directions are refined *independently*, and that is not an
/// optimization; it is the difference between converging and not. A uniform
/// grid on a sphere puts as many meridians through the pole as through the
/// equator, so the triangles there become arbitrarily thin slivers in space.
/// The summed area of such a mesh does not approach the sphere's; it grows
/// without bound as the grid tightens. (Schwarz's lantern is the standard
/// example: an inscribed polyhedron whose area diverges under refinement.)
///
/// Refining each direction by its own measured sag fixes it at the source. Near
/// a pole the circle of latitude has almost no radius, so a chord right across
/// it sags by almost nothing and the direction stops subdividing after one or
/// two steps, while the meridian direction, whose curvature does not change,
/// keeps refining. The mesh degenerates into a fan, which is the right shape.
#[allow(
    clippy::too_many_arguments,
    reason = "one region's chart, boundary and node admission"
)]
pub(super) fn add_interior_points(
    cdt: &mut ConstrainedDelaunayTriangulation<SpadePoint<f64>>,
    rings: &[Vec<Point2>],
    surface: &SurfaceGeometry,
    deflection: Deflection,
    scale: ChartScale,
    rows_kept: Rows,
    admission: &SphereTrim,
    spacing: &mut sizing::Spacing<'_>,
    tol: Tolerances,
) -> OgeomResult<()> {
    // A plane is flat everywhere; sampling it would add points that buy nothing.
    if matches!(surface.kind(), ogeom_geom::SurfaceKind::Plane) {
        return Ok(());
    }
    // Up to half a million grid points each asking the whole boundary: the
    // banded index answers the same exact test from one band's edges.
    let region = RingBands::over(rings);

    let bound = rings
        .iter()
        .flatten()
        .fold(ogeom_math::Aabb::EMPTY, |acc, p| {
            acc.with_point(Point::new(p.x, p.y, 0.0))
        });
    let (Some(low), Some(high)) = (bound.low(), bound.high()) else {
        return Ok(());
    };
    // Within this of a boundary vertex or segment is on it: a hair's width
    // at the scaled chart's scale, the same reach the repair pass keeps.
    let reach = ((high.x - low.x) * scale.su)
        .max((high.y - low.y) * scale.sv)
        .max(1.0)
        * 1e-9;

    // The v resolution has to hold everywhere the region reaches, so its sag is
    // the worst over a spread of u probes rather than the sag along one line.
    // A surface of revolution is the same at every u and a lofted one is not.
    #[allow(clippy::cast_precision_loss)]
    let probes: Vec<f64> = (0..=U_PROBES)
        .map(|i| low.x + (high.x - low.x) * i as f64 / U_PROBES as f64)
        .collect();
    let met = std::cell::Cell::new(true);
    let (rows, row_samples) = refine_lines(
        surface,
        (low.y, high.y),
        &probes,
        |u, v| (u, v),
        deflection,
        &met,
        tol,
    );

    // Sag alone leaves a cylinder one row: it is straight along its axis, so
    // nothing along `v` ever sags. But the triangulation is Delaunay in the
    // chart, and a bore four hundred millimetres long with one row in the
    // middle hands it two-hundred-millimetre spans from each rim to that
    // row. Delaunay bridges those however it likes, and the repair below
    // fires only at three chords: a triangle a quarter turn wide on a two
    // millimetre bore sags less than that, so it stays, and the bore draws
    // as a square between its holes. Cells are held to a bounded aspect
    // instead: rows close enough, measured in space through the surface,
    // that no triangle between two rows can reach across more than a few
    // columns. Rows are added, never removed, and spread evenly, so a grid
    // that was symmetric stays symmetric. The same the other way round.
    // How far apart two chart points are in space, where the surface says.
    let span = |p: (f64, f64), q: (f64, f64)| -> f64 {
        use ogeom_geom::Surface as _;
        match (
            surface.point_at(p.0, p.1, tol),
            surface.point_at(q.0, q.1, tol),
        ) {
            (Ok(a), Ok(b)) => a.distance(b),
            _ => 0.0,
        }
    };
    // With both limits a grid line can be split for length alone, and a
    // point the floor drops there costs neither chord nor angle. The grid
    // refined for curvature alone is the part of this one they ask for:
    // each interval splits there only where it errs, and errs here too,
    // so its lines are lines here. A node of that grid the floor drops
    // leaves the face short of its deflection. Without a ceiling every
    // split is the curvature's.
    let length_splits = deflection.max_edge.is_some() && deflection.min_edge.is_some();
    let curvature = Deflection {
        max_edge: None,
        ..deflection
    };
    let curvature_met = std::cell::Cell::new(true);
    let curved_row_values: Vec<f64> = if length_splits {
        refine_lines(
            surface,
            (low.y, high.y),
            &probes,
            |u, v| (u, v),
            curvature,
            &curvature_met,
            tol,
        )
        .0
    } else {
        Vec::new()
    };
    let curved_columns = |v: f64| -> ogeom_core::FastSet<u64> {
        refine_line(
            surface,
            (low.x, high.x),
            |u| (u, v),
            &ogeom_math::Transform::IDENTITY,
            curvature,
            &curvature_met,
            tol,
        )
        .0
        .iter()
        .map(|u| u.to_bits())
        .collect()
    };
    // The columns along one row: the u resolution measured at that row.
    // Every row of an extrusion is its curve moved, so the curve's hull
    // holds each span between columns within the chord on every row:
    // the midpoint reading alone can step over a kink or a narrow lobe.
    let columns_at = |v: f64| {
        let (mut columns, samples) = refine_line(
            surface,
            (low.x, high.x),
            |u| (u, v),
            &ogeom_math::Transform::IDENTITY,
            deflection,
            &met,
            tol,
        );
        let SurfaceGeometry::Extrusion(extrusion) = surface else {
            return (columns, samples);
        };
        let before = columns.len();
        if !ogeom_geom::span_hull::hold_curve_spans(
            extrusion.curve(),
            &mut columns,
            deflection.chord,
            direction_steps(deflection),
            tol,
        ) {
            met.set(false);
        }
        if columns.len() == before {
            return (columns, samples);
        }
        let samples = columns
            .iter()
            .map(|&u| GridSample::at(surface, (u, v), tol))
            .collect();
        (columns, samples)
    };
    // A cone's circumference runs from nothing at its apex to its widest
    // at the other end, and Delaunay in a chart scaled by the mean bridges
    // the wide end's columns three at a time between rows held to six
    // cells: its rows are held to a cell and a half.
    let aspect = if matches!(surface.kind(), ogeom_geom::SurfaceKind::Cone) {
        CONE_CELL_ASPECT
    } else {
        CELL_ASPECT
    };
    // A surface straight along `v` (a drum, a cone, an extrusion) has its
    // columns held as constraints below instead: no triangle crosses one,
    // so none bridges columns, and rows are wanted only where it sags.
    let ruled = matches!(
        surface.kind(),
        ogeom_geom::SurfaceKind::Cylinder
            | ogeom_geom::SurfaceKind::Cone
            | ogeom_geom::SurfaceKind::Extrusion
    );
    // A drum's or cone's rows are its two ends where its rims allow it
    // (see `rim_holds`), its rulings drawn between them as constraints
    // below: a row inside adds a point per column and asks nothing of the
    // chord. Not where one end closes on an apex: its
    // columns all meet there, and Delaunay fans across the face from the
    // apex's few chart points.
    let apex = || {
        let um = f64::midpoint(low.x, high.x);
        let across = |v: f64| span((low.x, v), (um, v)) + span((um, v), (high.x, v));
        let (bottom, top) = (across(low.y), across(high.y));
        bottom.min(top) <= bottom.max(top) * 1e-3
    };
    let round = matches!(
        surface.kind(),
        ogeom_geom::SurfaceKind::Cylinder | ogeom_geom::SurfaceKind::Cone
    );
    // The rows refinement seeds a direction with, its middle, are rows a
    // drum or cone keeps only where length asks for them: kept, a floor
    // that drops their points would report a deflection the grid without
    // a ceiling meets. Three rows mean neither half was split, for the
    // chord, the angle or length; the middle row goes where its two ends'
    // rulings, straight on such a surface, are within the ceiling.
    let seeded_only = |rows: &[f64]| {
        rows.len() == 3
            && deflection.max_edge.is_some_and(|max| {
                row_samples[0]
                    .iter()
                    .zip(&row_samples[2])
                    .all(|(a, b)| match (a.point, b.point) {
                        (Some(a), Some(b)) => crate::discretize::within_length(a, b, max),
                        _ => false,
                    })
            })
    };
    let ends_only = |rows: &[f64]| round && rows_kept == Rows::Ends && rows.len() > 2 && !apex();
    let rows = if ends_only(&rows) && (deflection.max_edge.is_none() || seeded_only(&rows)) {
        vec![rows[0], rows[rows.len() - 1]]
    } else if ruled {
        rows
    } else {
        spread_to_aspect(
            rows,
            aspect,
            low.x,
            high.x,
            |v| columns_at(v).0.len(),
            |i| {
                row_samples[i]
                    .iter()
                    .zip(&row_samples[i + 1])
                    .map(|(a, b)| a.distance(b))
                    .fold(0.0_f64, f64::max)
            },
            |a, b, v| span((a, v), (b, v)),
        )
    };

    // The rows of the grid without a ceiling: a drum's or cone's ends
    // alone, as above.
    let curved_rows: ogeom_core::FastSet<u64> = if ends_only(&curved_row_values) {
        [
            curved_row_values[0],
            curved_row_values[curved_row_values.len() - 1],
        ]
        .iter()
        .map(|v| v.to_bits())
        .collect()
    } else {
        curved_row_values.iter().map(|v| v.to_bits()).collect()
    };
    if diag::enabled(Channel::Mesh) {
        // Read for the report alone: the middle row's verdict is not one
        // the grid is drawn with, and stays out of `met`.
        let v = f64::midpoint(low.y, high.y);
        let before = met.get();
        let (columns, _) = columns_at(v);
        met.set(before);
        ogeom_core::diag!(
            Channel::Mesh,
            "GRID u [{:.3},{:.3}] v [{:.3},{:.3}]: {} rows after aspect, {} columns at the middle row, chord {}",
            low.x,
            high.x,
            low.y,
            high.y,
            rows.len(),
            columns.len(),
            deflection.chord
        );
    }
    // Each row and each column is held to the chord along its own line,
    // and a cell's middle stands off by both sags together: on a surface
    // curved both ways, a cell whose sides each sag the chord stands off
    // twice it across its diagonal. Where any cell's diagonal sags past
    // the chord, every cell gets its centre, which halves the diagonals a
    // triangle can take, and the grid's lines between neighbouring points
    // are held as constraints, so no triangle crosses a cell's side and
    // each cell is drawn alone: four triangles round its centre. A grid
    // line inside the chart then holds the triangles as the seam does, and
    // a symmetric grid stays symmetric. A surface straight one way never
    // asks.
    let lifted = |u: f64, v: f64| {
        use ogeom_geom::Surface as _;
        surface.point_at(u, v, tol).ok()
    };
    // Without a ceiling the cells below are read off the columns between
    // rows, and a split the floor blocks there leaves the face short. With
    // one the grid places no centres, so the curvature grid's columns
    // between its rows are read for that alone.
    if length_splits && !ruled {
        for pair in curved_row_values.windows(2) {
            curved_columns(f64::midpoint(pair[0], pair[1]));
        }
    }
    let cells: Vec<(f64, f64, f64, f64)> = rows
        .windows(2)
        .filter(|_| !ruled && deflection.max_edge.is_none())
        .flat_map(|pair| {
            let (v0, v1) = (pair[0], pair[1]);
            let (columns, _) = columns_at(f64::midpoint(v0, v1));
            columns
                .windows(2)
                .map(|cell| (cell[0], cell[1], v0, v1))
                .collect::<Vec<_>>()
        })
        .collect();
    // A surface straight one way sags only across its rulings, which the
    // columns already hold.
    let sags = cells.len() >= MIN_CENTRED_CELLS
        && cells.iter().any(|&(u0, u1, v0, v1)| {
            let (um, vm) = (f64::midpoint(u0, u1), f64::midpoint(v0, v1));
            match (
                lifted(u0, v0),
                lifted(u1, v1),
                lifted(u1, v0),
                lifted(u0, v1),
                lifted(um, vm),
            ) {
                (Some(a), Some(b), Some(c), Some(d), Some(m)) => {
                    chord_sag(a, b, m, tol).max(chord_sag(c, d, m, tol)) > deflection.chord
                }
                _ => false,
            }
        });
    let round_ruled = matches!(
        surface.kind(),
        ogeom_geom::SurfaceKind::Cylinder | ogeom_geom::SurfaceKind::Cone
    );
    let mut placed: Vec<Vec<(usize, f64, FixedVertexHandle)>> = Vec::new();
    let mut row_of: Vec<usize> = Vec::new();
    for (row, &v) in rows
        .iter()
        .enumerate()
        .take(rows.len().saturating_sub(1))
        .skip(1)
    {
        let mut here: Vec<(usize, f64, FixedVertexHandle)> = Vec::new();
        // The curvature grid's columns on this row, once a point is dropped.
        let mut curved_here: Option<ogeom_core::FastSet<u64>> = None;
        // The row gap either side of this row, the finer of the two: the
        // chart scale a keep-out band is measured against along `v`.
        let dv = (v - rows[row - 1]).abs().min((rows[row + 1] - v).abs());
        // Each row gets its own u resolution, measured at that row.
        let (columns, column_samples) = columns_at(v);
        // The same the other way round: a surface straight along `u` gets
        // two columns from sag, and a row a hundred millimetres wide would
        // bridge across the rows as badly as the bore bridged its columns.
        let columns = spread_to_aspect(
            columns,
            CELL_ASPECT,
            low.y,
            high.y,
            |_| rows.len(),
            |i| column_samples[i].distance(&column_samples[i + 1]),
            |a, b, u| span((u, a), (u, b)),
        );
        for (column, &u) in columns
            .iter()
            .enumerate()
            .take(columns.len().saturating_sub(1))
            .skip(1)
        {
            if round_ruled
                && deflection.max_edge.is_none()
                && rows_kept == Rows::Sparse
                && column % 4 != 0
            {
                continue;
            }
            // Interior points only: the boundary is already constrained, and a
            // point landing just off a constraint would split it.
            if !region.holds(Point2::new(u, v))
                || !admission.holds(surface, Point2::new(u, v), tol)?
            {
                continue;
            }
            // Inside, and not *on* the boundary: a grid point can fall
            // exactly on a ring segment that runs diagonally across the
            // chart (the midpoint of two grid corners the ring happens to
            // join), and even-odd counting calls it inside. Inserted, it
            // splits that constraint on this face alone, and the face
            // across the edge is drawn to the unsplit segment.
            let point = scale.to(u, v);
            if lands_on_the_mesh(cdt, point, reach, (1.0, 1.0)) {
                continue;
            }
            // Nor *near* it, measured in cells. A grid point a sliver's
            // width from a boundary chord makes a triangle with that
            // chord's two ends that is thin in the chart and, lifted, is
            // not thin at all: the chord cuts across the curvature by its
            // sag and the point sits on the surface, so the triangle
            // stands off the surface as a fin whose normal is tangent to
            // it and whose sign is whichever way the sliver leaned. A face
            // shades with a crease along every such chord. The point is
            // left out and the boundary's own row of triangles reaches
            // to the next grid line instead.
            let du = (u - columns[column - 1])
                .abs()
                .min((columns[column + 1] - u).abs());
            if du > 0.0
                && dv > 0.0
                && lands_on_the_mesh(
                    cdt,
                    point,
                    KEEP_OUT,
                    (1.0 / (du * scale.su), 1.0 / (dv * scale.sv)),
                )
            {
                continue;
            }
            if !spacing.admit(surface, (u, v), tol)? {
                spacing.blocked |= !length_splits
                    || (curved_rows.contains(&v.to_bits())
                        && curved_here
                            .get_or_insert_with(|| curved_columns(v))
                            .contains(&u.to_bits()));
                continue;
            }
            sizing::check_capacity(cdt, deflection)?;
            let handle = cdt
                .insert(mitigate_underflow(point))
                .map_err(|e| ogeom_core::ogeom_err!(NotDone, "interior insertion failed: {e}"))?;
            if sags {
                here.push((column, u, handle));
            }
        }
        if sags {
            // Along the row, between neighbouring columns.
            for pair in here.windows(2) {
                if pair[1].0 == pair[0].0 + 1 && cdt.can_add_constraint(pair[0].2, pair[1].2) {
                    cdt.add_constraint(pair[0].2, pair[1].2);
                }
            }
            // Across to the row before, at the same column.
            if let (Some(before), Some(&last)) = (placed.last(), row_of.last())
                && last + 1 == row
            {
                for &(_, u, handle) in &here {
                    if let Some(&(_, _, above)) =
                        before.iter().find(|p| p.1.to_bits() == u.to_bits())
                        && cdt.can_add_constraint(above, handle)
                    {
                        cdt.add_constraint(above, handle);
                    }
                }
            }
            // To the boundary where the grid line meets it at a vertex: a
            // row's ends on the chart's end columns, the first and last
            // rows' points on the end rows.
            let edge = |cdt: &ConstrainedDelaunayTriangulation<SpadePoint<f64>>, u: f64, v: f64| {
                cdt.locate_vertex(mitigate_underflow(scale.to(u, v)))
                    .map(|h| h.fix())
            };
            let mut ties: Vec<(FixedVertexHandle, FixedVertexHandle)> = Vec::new();
            if let (Some(&(first, _, start)), Some(&(last, _, end))) = (here.first(), here.last()) {
                if first == 1
                    && let Some(b) = edge(cdt, columns[0], v)
                {
                    ties.push((b, start));
                }
                if last + 2 == columns.len()
                    && let Some(b) = edge(cdt, columns[columns.len() - 1], v)
                {
                    ties.push((end, b));
                }
            }
            for &(_, u, handle) in &here {
                if row == 1
                    && let Some(b) = edge(cdt, u, rows[0])
                {
                    ties.push((b, handle));
                }
                if row + 2 == rows.len()
                    && let Some(b) = edge(cdt, u, rows[rows.len() - 1])
                {
                    ties.push((handle, b));
                }
            }
            for (a, b) in ties {
                if a != b && cdt.can_add_constraint(a, b) {
                    cdt.add_constraint(a, b);
                }
            }
            placed.push(here);
            row_of.push(row);
        }
    }
    if sags {
        for (u0, u1, v0, v1) in cells {
            let (um, vm) = (f64::midpoint(u0, u1), f64::midpoint(v0, v1));
            if !region.holds(Point2::new(um, vm))
                || !admission.holds(surface, Point2::new(um, vm), tol)?
            {
                continue;
            }
            // A cell whose side collapses to a point (a pole, an apex) is a
            // fan's sliver already, and a centre there lands wherever the
            // collapse left the columns.
            let collapsed = |v: f64| match (lifted(u0, v), lifted(u1, v)) {
                (Some(a), Some(b)) => a.distance(b) <= tol.confusion(),
                _ => true,
            };
            if collapsed(v0) || collapsed(v1) {
                continue;
            }
            let point = scale.to(um, vm);
            let (du, dv) = ((u1 - u0) * 0.5, (v1 - v0) * 0.5);
            if lands_on_the_mesh(cdt, point, reach, (1.0, 1.0))
                || (du > 0.0
                    && dv > 0.0
                    && lands_on_the_mesh(
                        cdt,
                        point,
                        KEEP_OUT,
                        (1.0 / (du * scale.su), 1.0 / (dv * scale.sv)),
                    ))
            {
                continue;
            }
            if !spacing.admit(surface, (um, vm), tol)? {
                spacing.blocked = true;
                continue;
            }
            sizing::check_capacity(cdt, deflection)?;
            cdt.insert(mitigate_underflow(point))
                .map_err(|e| ogeom_core::ogeom_err!(NotDone, "interior insertion failed: {e}"))?;
        }
    }
    if ruled {
        // Each column, where it runs inside the face, a constraint from a
        // keep-out's width inside the boundary to as far inside the other
        // end: the triangles between two columns stay between them. Under
        // a ceiling a link longer than it is never locked in; the column
        // is then held nowhere along that link, and the face reports its
        // deflection unmet rather than a crossing it did not check.
        let (bottom, _) = columns_at(low.y);
        let (top, _) = columns_at(high.y);
        let columns = if bottom.len() >= top.len() {
            bottom
        } else {
            top
        };
        // The points already in, by chart position across: a column runs
        // through the grid's points on it, a rounding off each, and is
        // held through each of them rather than past it, which would leave
        // the point on the column's far side a hair from its line.
        let mut across: Vec<(f64, f64, FixedVertexHandle)> = cdt
            .vertices()
            .map(|v| (v.position().x, v.position().y, v.fix()))
            .collect();
        across.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (k, &u) in columns
            .iter()
            .enumerate()
            .take(columns.len().saturating_sub(1))
            .skip(1)
        {
            let du = (u - columns[k - 1]).abs().min((columns[k + 1] - u).abs());
            let margin = KEEP_OUT * du * scale.su / scale.sv;
            // Where the column crosses the boundary, and the boundary's
            // vertex there when the column runs through one: a column drawn
            // a rounding off a vertex still ends on it.
            let snap = du * 1e-6;
            let mut crossings: Vec<(f64, Option<Point2>)> = Vec::new();
            for ring in rings {
                for (i, &p) in ring.iter().enumerate() {
                    let q = ring[(i + 1) % ring.len()];
                    if (p.x < u) != (q.x < u) {
                        let y = p.y + (u - p.x) / (q.x - p.x) * (q.y - p.y);
                        let on = [p, q].into_iter().find(|w| (w.x - u).abs() <= snap);
                        crossings.push((on.map_or(y, |w| w.y), on));
                    }
                }
            }
            crossings.sort_by(|a, b| a.0.total_cmp(&b.0));
            for pair in crossings.windows(2) {
                let (low_end, high_end) = (pair[0], pair[1]);
                if !region.holds(Point2::new(u, f64::midpoint(low_end.0, high_end.0))) {
                    continue;
                }
                // A stretch short against the columns' spacing is one Delaunay
                // draws between neighbouring columns anyway.
                if (high_end.0 - low_end.0) * scale.sv <= CELL_ASPECT * du * scale.su {
                    continue;
                }
                let pair = [low_end.0, high_end.0];
                let mut ends = Vec::with_capacity(2);
                // From the boundary's own vertex where the column meets one,
                // else from a keep-out's width inside it.
                for ((at, on), inward) in [(low_end, margin), (high_end, -margin)] {
                    let vertex = on.unwrap_or(Point2::new(u, at));
                    if let Some(h) =
                        cdt.locate_vertex(mitigate_underflow(scale.to(vertex.x, vertex.y)))
                    {
                        ends.push(h.fix());
                        continue;
                    }
                    let v = at + inward;
                    if !admission.holds(surface, Point2::new(u, v), tol)? {
                        break;
                    }
                    if (v - f64::midpoint(pair[0], pair[1])).abs()
                        >= (pair[1] - pair[0]).abs() * 0.5
                    {
                        break;
                    }
                    // A boundary whose pcurves reach past the surface's
                    // domain leaves no point there to end on.
                    if surface.point_at(u, v, tol).is_err() {
                        break;
                    }
                    let point = mitigate_underflow(scale.to(u, v));
                    let handle = match cdt.locate_vertex(point) {
                        Some(h) => h.fix(),
                        None if !lands_on_the_mesh(cdt, point, reach, (1.0, 1.0)) => {
                            if !spacing.admit(surface, (u, v), tol)? {
                                spacing.blocked = true;
                                break;
                            }
                            sizing::check_capacity(cdt, deflection)?;
                            cdt.insert(point).map_err(|e| {
                                ogeom_core::ogeom_err!(NotDone, "column insertion failed: {e}")
                            })?
                        }
                        None => break,
                    };
                    ends.push(handle);
                }
                let [a, b] = ends[..] else {
                    continue;
                };
                if a == b {
                    continue;
                }
                let (ya, yb) = (cdt.vertex(a).position().y, cdt.vertex(b).position().y);
                let (x, near) = (u * scale.su, 1e-3 * du * scale.su);
                let first = across.partition_point(|p| p.0 < x - near);
                let mut through: Vec<(f64, FixedVertexHandle)> = across[first..]
                    .iter()
                    .take_while(|p| p.0 <= x + near)
                    .filter(|p| p.1 > ya.min(yb) && p.1 < ya.max(yb))
                    .map(|p| (p.1, p.2))
                    .collect();
                through.sort_by(|p, q| p.0.total_cmp(&q.0));
                if ya > yb {
                    through.reverse();
                }
                let chain: Vec<FixedVertexHandle> = core::iter::once(a)
                    .chain(through.into_iter().map(|p| p.1))
                    .chain(core::iter::once(b))
                    .collect();
                for link in chain.windows(2) {
                    if link[0] == link[1] || !cdt.can_add_constraint(link[0], link[1]) {
                        continue;
                    }
                    let short = deflection.max_edge.is_none_or(|max| {
                        let at = |h: FixedVertexHandle| {
                            let p = cdt.vertex(h).position();
                            lifted(p.x / scale.su, p.y / scale.sv)
                        };
                        matches!(
                            (at(link[0]), at(link[1])),
                            (Some(a), Some(b)) if crate::discretize::within_length(a, b, max)
                        )
                    });
                    if short {
                        cdt.add_constraint(link[0], link[1]);
                    } else {
                        spacing.blocked = true;
                    }
                }
            }
        }
    }
    spacing.blocked |= !met.get() || !curvature_met.get();
    Ok(())
}

/// How close to the boundary, in grid cells, an interior point may sit.
///
/// Closer than this the triangle between the point and a boundary chord
/// is a sliver in the chart and a fin in space; at this and beyond the
/// boundary's own row of triangles is at least this tall against the
/// chord, and lifts as a facet on the surface rather than off it.
const KEEP_OUT: f64 = 0.35;

/// How many column widths a grid cell may be tall before rows are added.
///
/// Delaunay in the chart connects nearest neighbours in the chart; held to
/// this aspect, a cell's nearest neighbours across a row gap are the same
/// columns, not columns several away, and the triangles between rows stay
/// as narrow as the columns are.
pub(super) const CELL_ASPECT: f64 = 6.0;

/// [`CELL_ASPECT`] for a cone's rows: see where it is used.
const CONE_CELL_ASPECT: f64 = 1.5;

/// Grid lines in one direction spread so that no cell is longer, in
/// space, than `aspect` times its width the other way: extra
/// lines added evenly between the ones sag chose.
///
/// Written for rows against columns and used both ways round. `lines`
/// are the parameters sag chose in this direction; `lo..hi` is the chart
/// range the other way; `crossings_at(t)` counts the lines the other way
/// at parameter `t` of this one; `length(i)` is the extent in space
/// between lines `i` and `i + 1` of this direction; `width(a, b, t)` is
/// the extent in space between two parameters of the other direction,
/// along this one's line `t`.
pub(super) fn spread_to_aspect(
    lines: Vec<f64>,
    aspect: f64,
    lo: f64,
    hi: f64,
    crossings_at: impl Fn(f64) -> usize,
    length: impl Fn(usize) -> f64,
    width: impl Fn(f64, f64, f64) -> f64,
) -> Vec<f64> {
    if lines.len() < 2 {
        return lines;
    }
    let mid = f64::midpoint(lines[0], lines[lines.len() - 1]);
    let crossings = crossings_at(mid);
    if crossings < 4 {
        // Flat the other way as well: a plane in all but name, and nothing
        // to hold an aspect against.
        return lines;
    }
    // One cell's width, not the whole range's: across a closed direction
    // the whole range comes back to its own start and measures nothing.
    // Read at the middle line, and never narrower than the mean of the
    // widths a quarter, half and three quarters of the way along: the
    // triangulation is Delaunay in a chart scaled by the mean tangent
    // lengths, so the mean is what it bridges against. The middle line
    // alone can be a parallel shrinking to a point, such as the inner
    // equator of a torus whose hole nearly closes, and would spread every
    // line to that parallel's width.
    #[allow(clippy::cast_precision_loss)]
    let step = (hi - lo) / (crossings - 1) as f64;
    let (first, last) = (lines[0], lines[lines.len() - 1]);
    let quarter = (last - first) * 0.25;
    let widths = [first + quarter, mid, last - quarter].map(|t| width(lo, lo + step, t));
    let cell = widths[1].max(widths.iter().sum::<f64>() / 3.0);
    if cell.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return lines;
    }
    let mut out = Vec::with_capacity(lines.len());
    for (i, pair) in lines.windows(2).enumerate() {
        let (a, b) = (pair[0], pair[1]);
        out.push(a);
        let tall = length(i);
        let pieces = (tall / (aspect * cell)).ceil();
        if pieces.is_finite() && pieces > 1.0 {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let n = (pieces as usize).min(MAX_DIRECTION_STEPS);
            #[allow(clippy::cast_precision_loss)]
            for i in 1..n {
                out.push(a + (b - a) * i as f64 / n as f64);
            }
        }
    }
    out.push(lines[lines.len() - 1]);
    out
}

/// How many places across the domain the v resolution is measured at.
const U_PROBES: usize = 8;

/// How many rounds of sag-driven refinement a region may take.
///
/// Each round halves the worst sag roughly; a surface not honest after this
/// many is degenerate, and the cap makes that a coarse mesh rather than an
/// exhausted allocator.
pub(super) const REFINEMENT_ROUNDS: usize = 12;

/// How many chords a chart edge's lift may stand off the line through its
/// ends before the repair splits the triangles along it.
pub(super) const REPAIR_SAG: f64 = 3.0;

/// The fewest grid cells a face has for its cells to be given centres.
///
/// A face of fewer (a fillet's sliver, a small corner ball) keeps its grid's
/// triangles as drawn, and its middle may stand off by up to twice the
/// chord: such a face is drawn mostly by the rims it shares, and its
/// neighbours, and a mesh read back into faces, are drawn to agree with the
/// grid's own triangles there.
const MIN_CENTRED_CELLS: usize = 128;

/// The fewest subdivisions one parameter direction may take before its cap
/// stops it: the caller's [`Deflection::max_segments`] where that is more.
///
/// A surface that has not converged by then has a singularity, not a
/// resolution problem, and the ceiling is what makes that a coarse mesh
/// rather than an exhausted allocator.
pub(super) const MAX_DIRECTION_STEPS: usize = 512;

/// How many subdivisions one parameter direction may take at `deflection`.
fn direction_steps(deflection: Deflection) -> usize {
    deflection.max_segments.max(MAX_DIRECTION_STEPS)
}

/// Subdivide `[lo, hi]` until no sub-interval errs further than `chord`,
/// or there are `cap` values.
///
/// The same adaptive bisection [`discretize`] uses on a curve, applied to a
/// line through parameter space. Each value is sampled once, by `sample`;
/// an interval is judged by `error` from its two ends' samples and what
/// `middle` gives at its midpoint, and a split keeps that middle, finished
/// by `promote`.
///
/// An interval's verdict depends on its own two ends alone, so the order
/// splits are made in changes nothing until the cap: the values come out
/// the same however the work is ordered. The splits go in rounds, every
/// interval that errs split at once, so a direction the cap stops is
/// refined evenly along its whole length; a round the cap cuts short
/// splits the intervals erring most.
pub(super) fn refine_direction<S, M>(
    (lo, hi): (f64, f64),
    chord: f64,
    cap: usize,
    sample: impl Fn(f64) -> S,
    middle: impl Fn(f64) -> M,
    error: impl Fn(&S, &S, &M) -> f64,
    promote: impl Fn(f64, M) -> S,
) -> (Vec<f64>, Vec<S>, bool) {
    let mut met = true;
    let centre = f64::midpoint(lo, hi);
    let mut values = vec![lo, centre, hi];
    let mut samples: Vec<S> = vec![sample(lo), sample(centre), sample(hi)];
    // Whether the interval starting at each value is known to be within
    // the chord: its ends never move, so it stays known.
    let mut settled = vec![false; values.len() - 1];
    loop {
        // Each interval still open, judged once: (index, error, middle).
        let mut erring: Vec<(usize, f64, f64, M)> = Vec::new();
        for i in 0..settled.len() {
            if settled[i] {
                continue;
            }
            let mid = f64::midpoint(values[i], values[i + 1]);
            let at_mid = middle(mid);
            let err = error(&samples[i], &samples[i + 1], &at_mid);
            // A split that does not divide the interval means the
            // parameters have reached the resolution of f64.
            if err <= chord || mid <= values[i] || mid >= values[i + 1] {
                met &= err <= chord;
                settled[i] = true;
                continue;
            }
            erring.push((i, err, mid, at_mid));
        }
        if erring.is_empty() {
            break;
        }
        let room = cap.saturating_sub(values.len());
        if room == 0 {
            met = false;
            break;
        }
        if erring.len() > room {
            erring.sort_by(|x, y| y.1.total_cmp(&x.1).then(x.0.cmp(&y.0)));
            erring.truncate(room);
            erring.sort_by_key(|e| e.0);
        }
        let mut grown_values = Vec::with_capacity(values.len() + erring.len());
        let mut grown_samples = Vec::with_capacity(values.len() + erring.len());
        let mut grown_settled = Vec::with_capacity(settled.len() + erring.len());
        let mut splits = erring.into_iter().peekable();
        for (i, (value, sampled)) in values.into_iter().zip(samples).enumerate() {
            grown_values.push(value);
            grown_samples.push(sampled);
            if i == settled.len() {
                continue;
            }
            match splits.next_if(|e| e.0 == i) {
                Some((_, _, mid, at_mid)) => {
                    grown_settled.extend([false, false]);
                    grown_values.push(mid);
                    grown_samples.push(promote(mid, at_mid));
                }
                None => grown_settled.push(settled[i]),
            }
        }
        values = grown_values;
        samples = grown_samples;
        settled = grown_settled;
    }
    (values, samples, met)
}

/// What a grid line knows of the surface at one of its parameters: the
/// point and the normal there, where the surface gives them.
#[derive(Clone, Copy)]
pub(super) struct GridSample {
    point: Option<Point>,
    normal: Option<Direction>,
}

impl GridSample {
    fn at(surface: &SurfaceGeometry, uv: (f64, f64), tol: Tolerances) -> Self {
        Self {
            point: Self::point_at(surface, uv, tol),
            normal: Self::normal_at(surface, uv, tol),
        }
    }

    pub(super) fn point_at(
        surface: &SurfaceGeometry,
        (u, v): (f64, f64),
        tol: Tolerances,
    ) -> Option<Point> {
        surface.point_at(u, v, tol).ok()
    }

    fn normal_at(
        surface: &SurfaceGeometry,
        (u, v): (f64, f64),
        tol: Tolerances,
    ) -> Option<Direction> {
        surface.normal_at(u, v, tol).ok()
    }

    /// How far apart two samples are in space; nothing where either has no
    /// point.
    fn distance(&self, other: &Self) -> f64 {
        match (self.point, other.point) {
            (Some(a), Some(b)) => a.distance(b),
            _ => 0.0,
        }
    }
}

/// A grid line through `range` of one chart direction, refined until no
/// cell edge along it is further from honest than the chord (see
/// [`cell_error`]), with the line's samples at every value. `at(t)` is the
/// chart point at `t` along the line.
pub(super) fn refine_line(
    surface: &SurfaceGeometry,
    range: (f64, f64),
    at: impl Fn(f64) -> (f64, f64),
    placement: &ogeom_math::Transform,
    deflection: Deflection,
    met: &std::cell::Cell<bool>,
    tol: Tolerances,
) -> (Vec<f64>, Vec<GridSample>) {
    let (values, samples, complete) = refine_direction(
        range,
        deflection.chord,
        direction_steps(deflection),
        |t| GridSample {
            point: GridSample::point_at(surface, at(t), tol).map(|p| placement.apply(p)),
            normal: GridSample::normal_at(surface, at(t), tol),
        },
        |t| GridSample::point_at(surface, at(t), tol).map(|p| placement.apply(p)),
        |a, b, m| cell_error(a, b, *m, deflection, met, tol),
        |t, point| GridSample {
            point,
            normal: GridSample::normal_at(surface, at(t), tol),
        },
    );
    met.set(met.get() && complete);
    (values, samples)
}

/// Fractions along the straight chart run from `from` to `to`, from 0 to
/// 1: eight even steps, each halved until no step along the run is
/// further from honest than the chord (see [`cell_error`]), or the run
/// holds as many steps as one grid direction may.
pub(super) fn joining_run(
    surface: &SurfaceGeometry,
    from: Point2,
    to: Point2,
    placement: &ogeom_math::Transform,
    deflection: Deflection,
    met: &std::cell::Cell<bool>,
    tol: Tolerances,
) -> Vec<f64> {
    const EVEN_STEPS: u32 = 8;
    let at = |f: f64| (from.x + (to.x - from.x) * f, from.y + (to.y - from.y) * f);
    let mut fractions: Vec<f64> = (0..=EVEN_STEPS)
        .map(|k| f64::from(k) / f64::from(EVEN_STEPS))
        .collect();
    let sample = |f| {
        let mut sample = GridSample::at(surface, at(f), tol);
        sample.point = sample.point.map(|p| placement.apply(p));
        sample
    };
    let mut samples: Vec<GridSample> = fractions.iter().copied().map(sample).collect();
    let cap = direction_steps(deflection);
    loop {
        let mut grown = Vec::with_capacity(fractions.len() * 2);
        let mut grown_samples = Vec::with_capacity(fractions.len() * 2);
        let mut split = false;
        for i in 0..fractions.len() {
            grown.push(fractions[i]);
            grown_samples.push(samples[i]);
            let Some(&next) = fractions.get(i + 1) else {
                continue;
            };
            let mid = f64::midpoint(fractions[i], next);
            if mid <= fractions[i] || mid >= next {
                continue;
            }
            let middle = sample(mid);
            if cell_error(
                &samples[i],
                &samples[i + 1],
                middle.point,
                deflection,
                met,
                tol,
            ) > deflection.chord
            {
                grown.push(mid);
                grown_samples.push(middle);
                split = true;
            }
        }
        if !split || grown.len() > cap {
            if split {
                met.set(false);
            }
            break;
        }
        fractions = grown;
        samples = grown_samples;
    }
    fractions
}

/// As [`refine_line`] over several lines at once, sharing their values:
/// `lines` are the lines by their parameter in the other direction,
/// `at(line, t)` the chart point at `t` along one of them, and an
/// interval's error the worst across them.
fn refine_lines(
    surface: &SurfaceGeometry,
    range: (f64, f64),
    lines: &[f64],
    at: impl Fn(f64, f64) -> (f64, f64),
    deflection: Deflection,
    met: &std::cell::Cell<bool>,
    tol: Tolerances,
) -> (Vec<f64>, Vec<Vec<GridSample>>) {
    let (values, samples, complete) = refine_direction(
        range,
        deflection.chord,
        direction_steps(deflection),
        |t| {
            lines
                .iter()
                .map(|&line| GridSample::at(surface, at(line, t), tol))
                .collect::<Vec<_>>()
        },
        |t| {
            lines
                .iter()
                .map(|&line| GridSample::point_at(surface, at(line, t), tol))
                .collect::<Vec<_>>()
        },
        |a, b, m| {
            a.iter()
                .zip(b)
                .zip(m)
                .map(|((a, b), m)| cell_error(a, b, *m, deflection, met, tol))
                .fold(0.0_f64, f64::max)
        },
        |t, points| {
            lines
                .iter()
                .zip(points)
                .map(|(&line, point)| GridSample {
                    point,
                    normal: GridSample::normal_at(surface, at(line, t), tol),
                })
                .collect()
        },
    );
    met.set(met.get() && complete);
    (values, samples)
}

/// How far a grid cell's edge is from honest, as a sag: the chord sag
/// itself, or the normal's turn across it scaled so that a turn of the
/// angular deflection weighs the same as a sag of the chord, whichever
/// is worse. From the edge's two ends and the surface's point at its
/// middle; the sag is nothing where any of the three is missing.
///
/// The chord alone is what the boundary's edges are *not* drawn to: a
/// curve is discretized to both deflections, so a bore's rims come out
/// round at the angular limit while columns held to the chord alone come
/// out a polygon of far fewer sides, and the bore changes shape a chord's
/// length in from each rim. The interior is held to the same two limits
/// the boundary is.
fn cell_error(
    from: &GridSample,
    to: &GridSample,
    middle: Option<Point>,
    deflection: Deflection,
    met: &std::cell::Cell<bool>,
    tol: Tolerances,
) -> f64 {
    let sag = match (from.point, to.point, middle) {
        (Some(a), Some(b), Some(m)) => chord_sag(a, b, m, tol),
        // Off the surface's domain; nothing to refine towards.
        _ => 0.0,
    };
    let turn = match (from.normal, to.normal) {
        (Some(a), Some(b)) => a.angle(b),
        // A pole or an apex has no normal to compare; the sag still governs.
        _ => 0.0,
    };
    let error = sag.max(turn / deflection.angular * deflection.chord);
    if let (Some(a), Some(b), Some(m)) = (from.point, to.point, middle) {
        let long = deflection
            .max_edge
            .is_some_and(|max| !crate::discretize::within_length(a, b, max));
        if (long || error > deflection.chord) && !deflection.permits_split(a, m, b) {
            met.set(met.get() && error <= deflection.chord);
            return 0.0;
        }
        if long {
            return f64::INFINITY;
        }
    }
    error
}

/// How far `m` stands off the chord from `a` to `b`.
///
/// Measured in space, which is the only place the number means anything: the
/// same step in `u` covers a metre at a sphere's equator and a millimetre near
/// its pole.
pub(super) fn chord_sag(a: Point, b: Point, m: Point, tol: Tolerances) -> f64 {
    ogeom_math::Axis::through(a, b, tol).map_or_else(|_| a.distance(m), |axis| axis.distance_to(m))
}
