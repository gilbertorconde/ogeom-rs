//! Triangulating a region in parameter space: the constrained triangulation and its repairs.

use super::*;

/// A triangulation still in parameter space, before it is lifted onto the
/// surface.
pub(super) struct PlanarMesh {
    /// The `(u, v)` of each vertex.
    pub(super) parameters: Vec<(f64, f64)>,
    /// Triangles as indices into `parameters`.
    pub(super) triangles: Vec<[u32; 3]>,
    /// Minimum triangle count, accounting for repeated junction vertices.
    pub(super) boundary_triangles: usize,
    /// The boundary alone did not triangulate to the count a boundary that
    /// encloses a region gives: it crosses itself somewhere.
    pub(super) crossed: bool,
    /// A grid or repair point was withheld by the requested minimum length.
    pub(super) blocked: bool,
    /// Where the chord repair would have refined next, in the chart, when
    /// it stopped at [`REFINEMENT_ROUNDS`] still refining.
    pub(super) capped: Option<(f64, f64)>,
}

/// Triangulate a region in parameter space, given its boundary rings.
///
/// The first ring is the outer boundary; the rest are holes.
#[cfg(test)]
pub(super) fn triangulate_region(
    rings: &[Vec<Point2>],
    surface: &SurfaceGeometry,
    deflection: Deflection,
    rows_kept: Rows,
    tol: Tolerances,
) -> OgeomResult<PlanarMesh> {
    region_mesh(rings, surface, deflection, rows_kept, Upto::Whole, tol)
}

/// How far [`region_mesh`] goes.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Upto {
    /// The whole mesh.
    Whole,
    /// Only as far as whether the rings crossed: where they did, the mesh
    /// comes back empty, its boundary count and verdict as they are.
    Crossing,
}

/// `triangulate_region`, stopping where `upto` says.
pub(super) fn region_mesh(
    rings: &[Vec<Point2>],
    surface: &SurfaceGeometry,
    deflection: Deflection,
    rows_kept: Rows,
    upto: Upto,
    tol: Tolerances,
) -> OgeomResult<PlanarMesh> {
    region_mesh_admitted(
        rings,
        surface,
        deflection,
        rows_kept,
        upto,
        &SphereTrim::Other,
        None,
        tol,
    )
}

#[allow(
    clippy::too_many_arguments,
    reason = "one region's chart, boundary and node admission"
)]
pub(super) fn region_mesh_admitted(
    rings: &[Vec<Point2>],
    surface: &SurfaceGeometry,
    deflection: Deflection,
    rows_kept: Rows,
    upto: Upto,
    admission: &SphereTrim,
    world: Option<sizing::World<'_>>,
    tol: Tolerances,
) -> OgeomResult<PlanarMesh> {
    // A chart mangled enough (trims fitted through millimetres of boundary
    // error) can drive the triangulation library past its own asserts, and
    // a panic in a dependency is a crash in every consumer. The rings are
    // screened for what provably breaks it, and whatever still slips
    // through is caught at this boundary and spoken as the refusal it is:
    // the kernel's contract is refusal by name, never a crash on bad input.
    for ring in rings {
        let mut extent = 0.0_f64;
        for p in ring {
            if !p.x.is_finite() || !p.y.is_finite() {
                ogeom_bail!(
                    NotDone,
                    "a boundary ring carries a non-finite chart coordinate; \
                     the face's trim does not describe a region"
                );
            }
            extent = extent.max(p.x.abs()).max(p.y.abs());
        }
        if extent > 1e12 {
            ogeom_bail!(
                NotDone,
                "a boundary ring reaches {extent:.1e} in the chart; a trim \
                 that far out describes no face"
            );
        }
    }
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        triangulate_region_inner(
            rings, surface, deflection, rows_kept, upto, admission, world, tol,
        )
    })) {
        Ok(result) => result,
        Err(_) => ogeom_bail!(
            NotDone,
            "the face's boundary broke the triangulation; the chart is too \
             degenerate to mesh"
        ),
    }
}

/// The chart stretched per axis to the surface's own metric, so that the
/// triangulation (Delaunay in the chart) sees distances as space does.
///
/// A fitted strip a fifth of a millimetre wide and a centimetre long may
/// carry `u` over a fiftieth of a unit and `v` over one: in the chart the
/// long way is the short way, sixty times over, and Delaunay, which
/// connects nearest neighbours *in the chart*, joins points along the
/// strip across several columns rather than to the row beside them. The
/// triangles it makes are slivers in space that lift folded (a flat
/// triangle spanning a bend the surface takes in between, its normal
/// pointing where none of its vertices' do), and the face shades as a
/// quilt of creases. Scaled by the mean tangent length each way, the
/// chart is the surface to first order, and Delaunay in it is Delaunay
/// on the surface.
#[derive(Debug, Clone, Copy)]
pub(super) struct ChartScale {
    pub(super) su: f64,
    pub(super) sv: f64,
}

impl ChartScale {
    /// The mean tangent length each way over the rings' extent, the longer
    /// normalized to one; `(1, 1)` where the surface will not say.
    fn of(surface: &SurfaceGeometry, rings: &[Vec<Point2>], tol: Tolerances) -> Self {
        let (lo, hi) = chart_extent(rings);
        if !(lo.x.is_finite() && hi.x.is_finite() && lo.y.is_finite() && hi.y.is_finite()) {
            return Self { su: 1.0, sv: 1.0 };
        }
        let (mut du, mut dv, mut n) = (0.0_f64, 0.0_f64, 0usize);
        for i in 0..=2 {
            for j in 0..=2 {
                let u = lo.x + (hi.x - lo.x) * (0.25 + 0.25 * f64::from(i));
                let v = lo.y + (hi.y - lo.y) * (0.25 + 0.25 * f64::from(j));
                if let Ok((a, b)) = surface.d1_at(u, v, tol) {
                    du += a.magnitude();
                    dv += b.magnitude();
                    n += 1;
                }
            }
        }
        if n == 0 || !(du > 0.0 && dv > 0.0) || !du.is_finite() || !dv.is_finite() {
            return Self { su: 1.0, sv: 1.0 };
        }
        let longer = du.max(dv);
        Self {
            su: du / longer,
            sv: dv / longer,
        }
    }

    /// A chart point into the scaled chart.
    pub(super) fn to(self, u: f64, v: f64) -> SpadePoint<f64> {
        SpadePoint::new(u * self.su, v * self.sv)
    }

    /// A scaled-chart point back into the chart.
    fn from(self, x: f64, y: f64) -> (f64, f64) {
        (x / self.su, y / self.sv)
    }
}

/// The rings' bounding box in the chart.
pub(super) fn chart_extent(rings: &[Vec<Point2>]) -> (Point2, Point2) {
    rings.iter().flatten().fold(
        (
            Point2::new(f64::INFINITY, f64::INFINITY),
            Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(lo, hi), p| {
            (
                Point2::new(lo.x.min(p.x), lo.y.min(p.y)),
                Point2::new(hi.x.max(p.x), hi.y.max(p.y)),
            )
        },
    )
}

#[allow(
    clippy::too_many_arguments,
    reason = "one region's chart, boundary and node admission"
)]
fn triangulate_region_inner(
    rings: &[Vec<Point2>],
    surface: &SurfaceGeometry,
    deflection: Deflection,
    rows_kept: Rows,
    upto: Upto,
    admission: &SphereTrim,
    world: Option<sizing::World<'_>>,
    tol: Tolerances,
) -> OgeomResult<PlanarMesh> {
    let mut cdt: ConstrainedDelaunayTriangulation<SpadePoint<f64>> =
        ConstrainedDelaunayTriangulation::new();
    let sub = Instant::now();
    let mut refused_total = 0usize;
    let mut junctions = 0usize;

    // Everything the triangulation sees is in the scaled chart; the rings'
    // own chart points are kept by their scaled bits so a boundary vertex
    // comes back with exactly the parameters its anchor was keyed by.
    let scale = ChartScale::of(surface, rings, tol);
    let scaled: Vec<Vec<Point2>> = rings
        .iter()
        .map(|ring| {
            ring.iter()
                .map(|p| {
                    let q = scale.to(p.x, p.y);
                    Point2::new(q.x, q.y)
                })
                .collect()
        })
        .collect();
    let mut exact: ogeom_core::FastMap<(u64, u64), (f64, f64)> = ogeom_core::FastMap::default();

    // The boundary edges are constraints, so the triangulation respects the
    // trimming rather than spanning across a hole.
    for (ring, chart) in scaled.iter().zip(rings) {
        let mut ring_handles = Vec::with_capacity(ring.len());
        for (p, uv) in ring.iter().zip(chart) {
            // A chart coordinate can come out subnormal-tiny (the sine of
            // a fold angle, the residue of an exact cancellation), and the
            // triangulation refuses what is, for every purpose, zero. The
            // point is known by where the triangulation holds it, so its
            // exact parameters, and the anchor they key, are found again.
            let held = mitigate_underflow(SpadePoint::new(p.x, p.y));
            exact.insert((held.x.to_bits(), held.y.to_bits()), (uv.x, uv.y));
            sizing::check_capacity(&cdt, deflection)?;
            let handle = cdt
                .insert(held)
                .map_err(|e| ogeom_core::ogeom_err!(NotDone, "boundary insertion failed: {e}"))?;
            ring_handles.push(handle);
        }
        let distinct: ogeom_core::FastSet<_> = ring_handles.iter().copied().collect();
        junctions += ring_handles.len() - distinct.len();
        let mut refused = 0usize;
        let mut same = 0usize;
        for i in 0..ring_handles.len() {
            let (a, b) = (ring_handles[i], ring_handles[(i + 1) % ring_handles.len()]);
            if a == b {
                same += 1;
            } else if cdt.can_add_constraint(a, b) {
                cdt.add_constraint(a, b);
            } else {
                refused += 1;
                if diag::enabled(Channel::Mesh) {
                    let n = ring.len();
                    let partners: Vec<usize> = (0..n)
                        .filter(|&j| j != i && j != (i + 1) % n && j != (i + n - 1) % n)
                        .filter(|&j| {
                            segments_cross(ring[i], ring[(i + 1) % n], ring[j], ring[(j + 1) % n])
                        })
                        .collect();
                    let len = ring[i].distance(ring[(i + 1) % n]);
                    ogeom_core::diag!(
                        Channel::Mesh,
                        "REFUSED segment {i} of {n} (chart length {len:.3e}) crosses {partners:?}"
                    );
                    for j in [(i + n - 1) % n, i, (i + 1) % n, (i + 2) % n, (i + 3) % n] {
                        ogeom_core::diag!(
                            Channel::Mesh,
                            "   ring[{j}] = ({:.12}, {:.12})",
                            ring[j].x,
                            ring[j].y
                        );
                    }
                }
            }
        }
        if diag::enabled(Channel::Mesh) && (refused > 0 || same > 0) {
            ogeom_core::diag!(
                Channel::Mesh,
                "CONSTRAINTS ring of {}: {refused} refused, {same} zero-length",
                ring.len()
            );
        }
        refused_total += refused;
    }

    // Before interior points go in, the boundary gives an exact triangle
    // count. A simple polygon with holes gives `b + 2w - 4`, where `b` is
    // its distinct vertices and `w` its rings. A repeated vertex within a
    // ring joins otherwise separate lobes and reduces that count by one.
    let bands = RingBands::over(&scaled);
    // A refused constraint crosses one already present, regardless of count.
    let boundary_triangles = (cdt.num_vertices() + 2 * rings.len()).saturating_sub(4 + junctions);
    let crossed = refused_total > 0
        || inside_by_parity(&cdt).is_none_or(|inside| inside != boundary_triangles);
    if diag::enabled(Channel::Mesh) && crossed {
        let points: usize = rings.iter().map(Vec::len).sum();
        ogeom_core::diag!(
            Channel::Mesh,
            "PARITY inside {:?} vertices {} points {points} rings {} inner faces {}",
            inside_by_parity(&cdt),
            cdt.num_vertices(),
            rings.len(),
            cdt.num_inner_faces()
        );
    }
    if crossed && upto == Upto::Crossing {
        return Ok(PlanarMesh {
            parameters: Vec::new(),
            triangles: Vec::new(),
            boundary_triangles,
            crossed,
            blocked: false,
            capped: None,
        });
    }

    // Interior points where the surface bends away from the flat triangle. A
    // planar face needs none, which is why this is driven by measured
    // deflection rather than by a fixed grid.
    let boundary_ms = sub.elapsed().as_secs_f64() * 1e3;
    let sub = Instant::now();
    let mut spacing = sizing::Spacing::new(deflection.min_edge, world, rings, surface, tol)?;
    add_interior_points(
        &mut cdt,
        rings,
        surface,
        deflection,
        scale,
        rows_kept,
        admission,
        &mut spacing,
        tol,
    )?;
    let interior_ms = sub.elapsed().as_secs_f64() * 1e3;
    let interior_points = cdt.num_vertices();
    let sub = Instant::now();
    let mut rounds_run = 0usize;
    let mut capped = None;

    // The scale a degenerate chart triangle is measured against: the
    // region's own span, the longer way. Its *position* is not its size:
    // a face on a cylinder whose axis point sits half a metre away has
    // `v` near −500 000 and a span of twenty, and a scale taken from where
    // the ring sits rather than how far it reaches would call every honest
    // cell a hair.
    let (lo, hi) = chart_extent(&scaled);
    let extent = (hi.x - lo.x).max(hi.y - lo.y);
    let degenerate_area = extent.max(1.0).powi(2) * 1e-12;
    // Only discard a small triangle if it is also thin relative to its own
    // longest side. Both refinement and emission must see the same region.
    let kept_area = |[a, b, c]: [(f64, f64); 3]| {
        let area = ((b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)).abs() / 2.0;
        if area < degenerate_area {
            let side = |p: (f64, f64), q: (f64, f64)| (q.0 - p.0).hypot(q.1 - p.1);
            let longest = side(a, b).max(side(b, c)).max(side(c, a));
            if area < longest * longest * 1e-10 {
                return None;
            }
        }
        Some(area)
    };

    // The grid rows guarantee the deflection along their own lines, but a
    // hole in the face punches a gap through a row, and where the surface is
    // flat in one direction (a cylinder along its axis) there may be no
    // other row for the mesher to reach. The band around the hole then fans
    // from the rim to the far side of the gap, in triangles that sag through
    // the solid by far more than the deflection while every one of their
    // vertices sits exactly on the surface: a mesh whose faces all have the
    // right area and the wrong volume.
    //
    // The repair measures the truth: any kept triangle whose midpoints sag
    // beyond the chord gets its centre inserted, and the loop runs until the
    // mesh is honest or the cap says the surface is being unreasonable.
    // The rings do not change while the mesh is refined, so the containment
    // test they answer is indexed once and reused by every round below and by
    // the output pass.
    let plane = matches!(surface.kind(), ogeom_geom::SurfaceKind::Plane);
    if !plane || deflection.max_edge.is_some() {
        // Whether a chart edge sags past the repair's threshold depends on
        // its two ends alone: measured once, however many triangles share
        // it and however many rounds it survives.
        let mut sags: ogeom_core::FastMap<([u64; 2], [u64; 2]), bool> =
            ogeom_core::FastMap::default();
        // And a vertex's point on the surface is asked once, however many
        // chart edges end at it, and so is whether the surface collapses
        // to a point there.
        let mut lifted: ogeom_core::FastMap<[u64; 2], Option<Point>> =
            ogeom_core::FastMap::default();
        let mut collapsed: ogeom_core::FastMap<[u64; 2], bool> = ogeom_core::FastMap::default();
        let mut placed = ogeom_core::FastMap::default();
        let bits = |p: (f64, f64)| [p.0.to_bits(), p.1.to_bits()];
        // The interior points taken out from beside the border, not to be
        // put back.
        let mut cleared: ogeom_core::FastSet<[u64; 2]> = ogeom_core::FastSet::default();
        // Bisection of a square alternates diagonals and sides: allow two
        // passes per halving, down to the curve subdivision ceiling.
        let rounds = if deflection.max_edge.is_some() {
            REFINEMENT_ROUNDS.max(2 * deflection.max_segments.ilog2() as usize + 2)
        } else {
            REFINEMENT_ROUNDS
        };
        for _ in 0..rounds {
            rounds_run += 1;
            let before = cdt.num_vertices();
            let mut worst: Vec<SpadePoint<f64>> = Vec::new();
            let mut lengths = Vec::new();
            let mut clear: Vec<SpadePoint<f64>> = Vec::new();
            for triangle in cdt.inner_faces() {
                let vertices = triangle.vertices();
                let centre = triangle.center();
                let at = Point2::new(centre.x, centre.y);
                if !bands.holds(at) {
                    continue;
                }
                let corners: [(f64, f64); 3] = [
                    (vertices[0].position().x, vertices[0].position().y),
                    (vertices[1].position().x, vertices[1].position().y),
                    (vertices[2].position().x, vertices[2].position().y),
                ];
                // A chart-degenerate hair is dropped from the mesh, not
                // refined: its 3D chord can sag enormously, and feeding its
                // centre back in only breeds more hairs along the same line.
                let Some(area) = kept_area(corners) else {
                    continue;
                };
                // A pole or an apex is one chart point standing for a whole
                // row, at whatever `u` its ring gave it, and a triangle
                // reaching it from columns far from that `u` is a fan
                // triangle round it in space all the same. Its sides and
                // middle are measured, and its centre placed, along the
                // column it reaches the point by: taken at the chart point
                // as it stands, a side to the pole lifts to a spiral round
                // it, and the centre lands on another meridian, where the
                // triangles Delaunay draws round it fold over in space.
                let chart = corners.map(|p| scale.from(p.0, p.1));
                let at_point = chart.map(|p| {
                    *collapsed.entry(bits(p)).or_insert_with(|| {
                        use ogeom_geom::Surface as _;
                        surface.normal_at(p.0, p.1, tol).is_err()
                    })
                });
                let reach = |i: usize, others: &[usize]| -> (f64, f64) {
                    if !at_point[i] {
                        return chart[i];
                    }
                    let others: Vec<(f64, f64)> = others
                        .iter()
                        .filter(|&&j| !at_point[j])
                        .map(|&j| chart[j])
                        .collect();
                    if others.is_empty() {
                        return chart[i];
                    }
                    toward_others(surface, chart[i], &others, tol).unwrap_or(chart[i])
                };
                let fanned = at_point.iter().any(|&d| d);
                let middle = if fanned {
                    let fan = [reach(0, &[1, 2]), reach(1, &[0, 2]), reach(2, &[0, 1])];
                    (
                        (fan[0].0 + fan[1].0 + fan[2].0) / 3.0,
                        (fan[0].1 + fan[1].1 + fan[2].1) / 3.0,
                    )
                } else {
                    scale.from(centre.x, centre.y)
                };
                let side = |i: usize, j: usize| {
                    let (a, b) = (reach(i, &[j]), reach(j, &[i]));
                    (a, b, (f64::midpoint(a.0, b.0), f64::midpoint(a.1, b.1)))
                };
                // Refine the longest offending side. Both incident triangles
                // see the same CDT insertion. Constraints stay untouched:
                // shared trims are already split on their 3D curves.
                if let Some(world) = world
                    && let Some(max) = world.requested.max_edge
                {
                    let mut points = [Point::ORIGIN; 3];
                    for i in 0..3 {
                        let key = (corners[i].0.to_bits(), corners[i].1.to_bits());
                        points[i] = match placed.get(&key) {
                            Some(&p) => p,
                            None => {
                                let uv = exact.get(&key).copied().unwrap_or(chart[i]);
                                let p = world.point(surface, uv, tol)?;
                                placed.insert(key, p);
                                p
                            }
                        };
                    }
                    let mut longest = 0.0;
                    let mut split = None;
                    for i in 0..3 {
                        let j = (i + 1) % 3;
                        let (a, b) = (points[i], points[j]);
                        let length = (a.x - b.x).hypot(a.y - b.y).hypot(a.z - b.z);
                        if length > longest && !crate::discretize::within_length(a, b, max) {
                            longest = length;
                            split = Some((i, j));
                        }
                    }
                    if let Some((i, j)) = split {
                        let mid = side(i, j).2;
                        lengths.push(scale.to(mid.0, mid.1));
                        continue;
                    }
                    if plane {
                        continue;
                    }
                }
                // The grid already bounds sag along rows and columns, and a
                // grid triangle's diagonal spanning one cell each way may
                // legitimately sag up to the sum (twice the chord). The
                // threshold sits clear above that band so the repair fires
                // only on the fan triangles it exists for, which sag through
                // a hole's gap by tens of chords, and an honest grid
                // (including a perfectly symmetric one, whose mesh must stay
                // symmetric) is left untouched.
                let sagged = (0..3).any(|i| {
                    let j = (i + 1) % 3;
                    let (a, b) = (corners[i], corners[j]);
                    let key = if bits(a) <= bits(b) {
                        (bits(a), bits(b))
                    } else {
                        (bits(b), bits(a))
                    };
                    *sags.entry(key).or_insert_with(|| {
                        let (from, to, mid) = side(i, j);
                        let mut lift = |p: (f64, f64), uv: (f64, f64)| {
                            *lifted
                                .entry(bits(p))
                                .or_insert_with(|| GridSample::point_at(surface, uv, tol))
                        };
                        let (start, end) = (lift(a, from), lift(b, to));
                        let sag = match (start, end, GridSample::point_at(surface, mid, tol)) {
                            (Some(start), Some(end), Some(middle)) => {
                                chord_sag(start, end, middle, tol)
                            }
                            // Off the surface's domain; nothing to refine towards.
                            _ => 0.0,
                        };
                        sag > deflection.chord * REPAIR_SAG
                    })
                });
                // A surface curved both ways twists between its rows and
                // columns, and a triangle whose edges each keep to the chord
                // can still stand off it in its middle. A ruled face is not
                // safe either: a triangle joining points on rulings far
                // apart (at a cone's apex, where every ruling meets) cuts
                // inside its curve. So on every curved face a triangle's
                // middle and the middles of its sides, lifted, are held to
                // the chord against its plane.
                let middle_off = || {
                    let lift = |p: (f64, f64)| GridSample::point_at(surface, p, tol);
                    let [a, b, c] = chart.map(lift);
                    let (Some(a), Some(b), Some(c)) = (a, b, c) else {
                        return false;
                    };
                    let Ok(n) = (b - a).cross(c - a).normalized(tol) else {
                        return false;
                    };
                    let half = |i: usize, j: usize| {
                        if at_point[i] || at_point[j] {
                            side(i, j).2
                        } else {
                            scale.from(
                                f64::midpoint(corners[i].0, corners[j].0),
                                f64::midpoint(corners[i].1, corners[j].1),
                            )
                        }
                    };
                    [middle, half(0, 1), half(1, 2), half(2, 0)]
                        .into_iter()
                        .filter_map(lift)
                        .any(|m| (m - a).dot(n).abs() > deflection.chord)
                };
                if sagged || middle_off() {
                    worst.push(if fanned {
                        // Round a pole a fan triangle's two sides to it run
                        // along columns, and what falls short is its far
                        // side: split there, unless the far side is the
                        // face's border. Its middle, a third of the way to
                        // the pole, lands on the row its far corners came
                        // from, beside their own points, and leaves the
                        // triangles either side as wide as before.
                        let far = (0..3)
                            .find(|&k| {
                                at_point[k] && !at_point[(k + 1) % 3] && !at_point[(k + 2) % 3]
                            })
                            .map(|k| ((k + 1) % 3, (k + 2) % 3))
                            .filter(|&(i, j)| {
                                !triangle.adjacent_edges().iter().any(|e| {
                                    let (p, q) = (e.from().position(), e.to().position());
                                    let (p, q) = ((p.x, p.y), (q.x, q.y));
                                    e.is_constraint_edge()
                                        && ((p, q) == (corners[i], corners[j])
                                            || (p, q) == (corners[j], corners[i]))
                                })
                            });
                        match far {
                            Some((i, j)) => SpadePoint::new(
                                f64::midpoint(corners[i].0, corners[j].0),
                                f64::midpoint(corners[i].1, corners[j].1),
                            ),
                            None => scale.to(middle.0, middle.1),
                        }
                    } else {
                        match sliver_split(&triangle, corners, area) {
                            Thin::No => centre,
                            Thin::Split(point) => point,
                            Thin::Clear(point) => {
                                clear.push(point);
                                continue;
                            }
                        }
                    });
                }
            }
            let Some(&first) = worst.first().or(clear.first()).or(lengths.first()) else {
                break;
            };
            let next = scale.from(first.x, first.y);
            let mut inserted = 0usize;
            for point in clear {
                use spade::PositionInTriangulation as At;
                let At::OnVertex(vertex) = cdt.locate(point) else {
                    continue;
                };
                if cdt
                    .vertex(vertex)
                    .out_edges()
                    .any(|e| e.is_constraint_edge())
                {
                    continue;
                }
                cleared.insert([point.x.to_bits(), point.y.to_bits()]);
                cdt.remove(vertex);
                inserted += 1;
            }
            for (point, sizing_only) in worst
                .into_iter()
                .map(|p| (p, false))
                .chain(lengths.into_iter().map(|p| (p, true)))
            {
                if cleared.contains(&[point.x.to_bits(), point.y.to_bits()]) {
                    continue;
                }
                let (u, v) = scale.from(point.x, point.y);
                if !admission.holds(surface, Point2::new(u, v), tol)? {
                    continue;
                }
                // A centre that lands on a vertex already there is not a new
                // point. A sliver whose apex sits on its own base (three
                // grid points on a diagonal, the middle one a rounding off
                // the line) has its centre at that apex to the last bits,
                // and inserting it breeds a hair a few ulps wide, whose
                // centre is the same point again: round after round, a
                // stack of hairs the degenerate filter then drops, and a
                // hole in the face where they were.
                // A thin face can be narrower than the whole chart's close-
                // point band. For a size split only an actual constraint or
                // an existing vertex is off limits, not its neighbourhood.
                let reach = if sizing_only { 0.0 } else { extent * 1e-9 };
                if lands_on_the_mesh(&cdt, point, reach, (1.0, 1.0)) {
                    continue;
                }
                if !spacing.admit(surface, (u, v), tol)? {
                    spacing.blocked |= !sizing_only;
                    continue;
                }
                sizing::check_capacity(&cdt, deflection)?;
                cdt.insert(mitigate_underflow(point)).map_err(|e| {
                    ogeom_core::ogeom_err!(NotDone, "refinement insertion failed: {e}")
                })?;
                inserted += 1;
            }
            if inserted == 0 {
                // Everything that sagged was a hair on a vertex; another
                // round would find the same hairs.
                break;
            }
            if rounds_run == rounds {
                capped = Some(next);
            }
            ogeom_core::diag!(
                Channel::Mesh,
                "ROUND {rounds_run}: +{} vertices",
                cdt.num_vertices() - before
            );
        }
    }

    let refine_ms = sub.elapsed().as_secs_f64() * 1e3;
    if diag::enabled(Channel::Mesh) && boundary_ms + interior_ms + refine_ms > 50.0 {
        ogeom_core::diag!(
            Channel::Mesh,
            "SUB boundary {boundary_ms:.0}ms interior {interior_ms:.0}ms ({interior_points} verts) refine {refine_ms:.0}ms ({rounds_run} rounds, {} verts)",
            cdt.num_vertices()
        );
    }
    let mut parameters = Vec::new();
    let mut index_of = ogeom_core::FastMap::default();
    for (i, vertex) in cdt.vertices().enumerate() {
        let p = vertex.position();
        index_of.insert(vertex.fix(), i);
        parameters.push(
            exact
                .get(&(p.x.to_bits(), p.y.to_bits()))
                .copied()
                .unwrap_or_else(|| scale.from(p.x, p.y)),
        );
    }

    let mut triangles = Vec::new();
    let (mut dbg_total, mut dbg_outside, mut dbg_degenerate) = (0usize, 0usize, 0usize);
    for triangle in cdt.inner_faces() {
        dbg_total += 1;
        let vertices = triangle.vertices();
        let centre = triangle.center();
        // A constrained Delaunay covers the convex hull of its input, so
        // triangles outside the trimmed region (across a concavity, or inside
        // a hole) have to be discarded. Winding tells them apart.
        if !bands.holds(Point2::new(centre.x, centre.y)) {
            dbg_outside += 1;
            continue;
        }
        // A boundary run whose points differ by last-bit noise (a chart row
        // whose corner came off a different pcurve than its interior) lets
        // the triangulation weave a hair of a triangle along it: chart area
        // measured in ulps, a centroid *on* the boundary that even-odd
        // counting places wherever rounding falls, and a lifted sliver that
        // spans the run in one spurious stroke. It bounds nothing; drop it.
        // Small is not enough: a vertex between the two steps beside it
        // along a curved outline makes a corner triangle whose area is the
        // cube of the step over the radius, far below the face's floor, and
        // whose neighbour across the edge draws it. A hair is thin for its
        // own length as well, its height a few ulps of its coordinates.
        let corners = vertices.map(|v| (v.position().x, v.position().y));
        if kept_area(corners).is_none() {
            dbg_degenerate += 1;
            continue;
        }
        #[allow(clippy::cast_possible_truncation)]
        let indices = [
            index_of[&vertices[0].fix()] as u32,
            index_of[&vertices[1].fix()] as u32,
            index_of[&vertices[2].fix()] as u32,
        ];
        triangles.push(indices);
    }

    ogeom_core::diag!(
        Channel::Mesh,
        "FILTER {dbg_total} triangles: {dbg_outside} outside, {dbg_degenerate} degenerate (area < {degenerate_area:.3e}), {} kept",
        triangles.len()
    );
    // No triangles is not refused here: a boundary drawn coarsely enough
    // to cross itself can enclose nothing at all (an annulus narrower
    // than the sag of its rims' polygons, two arcs a hair apart), and the
    // caller's answer to a crossing is to draw the edges finer and ask
    // again. Empty counts as short; only a face still empty after that is
    // refused, by [`triangulate_with`].
    Ok(PlanarMesh {
        parameters,
        triangles,
        boundary_triangles,
        crossed,
        blocked: spacing.blocked,
        capped,
    })
}

/// Whether segments `a..b` and `c..d` cross properly: at a point interior
/// to both, neither touching the other's end.
pub(crate) fn segments_cross(a: Point2, b: Point2, c: Point2, d: Point2) -> bool {
    let orient =
        |p: Point2, q: Point2, r: Point2| (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x);
    let (o1, o2) = (orient(a, b, c), orient(a, b, d));
    let (o3, o4) = (orient(c, d, a), orient(c, d, b));
    o1 != 0.0
        && o2 != 0.0
        && o3 != 0.0
        && o4 != 0.0
        && (o1 > 0.0) != (o2 > 0.0)
        && (o3 > 0.0) != (o4 > 0.0)
}

/// How many of the triangulation's faces lie inside its constraints, told
/// by parity rather than by geometry.
///
/// Walking from a face on the convex hull, which is outside, every
/// constraint edge crossed flips inside for outside. Asked of the
/// triangulation of a boundary and nothing else, this is exact where the
/// even-odd test of a triangle's centre is not: a sliver face triangulates
/// to hairs whose centres sit on the boundary to the last bit, and which
/// side rounding puts them is a coin toss. `None` when the walk reaches a
/// face both ways with different answers: the constraints do not enclose
/// consistently, which is a crossing by another name.
fn inside_by_parity(cdt: &ConstrainedDelaunayTriangulation<SpadePoint<f64>>) -> Option<usize> {
    use ogeom_core::FastMap;
    let mut parity: FastMap<spade::handles::FixedFaceHandle<spade::handles::InnerTag>, bool> =
        FastMap::with_capacity_and_hasher(cdt.num_inner_faces(), Default::default());
    let mut queue = Vec::new();
    for hull in cdt.convex_hull() {
        // The hull edge's far side is the outer face; its near side is a
        // face of the triangulation, outside unless the hull edge itself
        // is a boundary.
        let Some(face) = hull.rev().face().as_inner() else {
            continue;
        };
        let inside = hull.is_constraint_edge();
        match parity.get(&face.fix()) {
            Some(&known) if known != inside => return None,
            Some(_) => {}
            None => {
                parity.insert(face.fix(), inside);
                queue.push((face.fix(), inside));
            }
        }
    }
    while let Some((face, inside)) = queue.pop() {
        for edge in cdt.face(face).adjacent_edges() {
            let Some(next) = edge.rev().face().as_inner() else {
                continue;
            };
            let next_inside = inside != edge.is_constraint_edge();
            match parity.get(&next.fix()) {
                Some(&known) if known != next_inside => return None,
                Some(_) => {}
                None => {
                    parity.insert(next.fix(), next_inside);
                    queue.push((next.fix(), next_inside));
                }
            }
        }
    }
    Some(parity.values().filter(|&&inside| inside).count())
}

/// Whether `point` sits within `reach` of a vertex the triangulation has,
/// or of one of its constraint edges.
///
/// Asked of whatever the point lands on (a vertex, an edge's two ends, a
/// face's three corners and whichever of its sides are constraints),
/// which is where anything that close must be. A point on a vertex is not
/// a new point; a point on a constraint would split it, and a boundary
/// split on one face only is a crack against the face across it.
pub(super) fn lands_on_the_mesh(
    cdt: &ConstrainedDelaunayTriangulation<SpadePoint<f64>>,
    point: SpadePoint<f64>,
    reach: f64,
    scale: (f64, f64),
) -> bool {
    use spade::PositionInTriangulation as At;
    // Distances in a chart scaled per axis: `scale` is one over the local
    // grid step each way, so `reach` reads in cells, whatever the chart's
    // own units: one face's `u` runs over a fiftieth of its `v`.
    let scaled = |p: SpadePoint<f64>| ((p.x - point.x) * scale.0, (p.y - point.y) * scale.1);
    let near = |v: SpadePoint<f64>| {
        let (x, y) = scaled(v);
        x.hypot(y) <= reach
    };
    let along = |a: SpadePoint<f64>, b: SpadePoint<f64>| {
        // Distance to the segment `a..b`, the point at the origin.
        let (ax, ay) = scaled(a);
        let (bx, by) = scaled(b);
        let (dx, dy) = (bx - ax, by - ay);
        let len2 = dx * dx + dy * dy;
        let t = if len2 > 0.0 {
            ((-ax * dx - ay * dy) / len2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (ax + t * dx).hypot(ay + t * dy) <= reach
    };
    match cdt.locate(point) {
        At::OnVertex(_) => true,
        At::OnEdge(edge) => {
            let edge = cdt.directed_edge(edge);
            edge.is_constraint_edge() || edge.vertices().iter().any(|v| near(v.position()))
        }
        At::OnFace(face) => {
            let face = cdt.face(face);
            face.vertices().iter().any(|v| near(v.position()))
                || face.adjacent_edges().iter().any(|e| {
                    e.is_constraint_edge() && along(e.from().position(), e.to().position())
                })
        }
        At::OutsideOfConvexHull(_) | At::NoTriangulation => false,
    }
}

/// How thin a triangle may be, its height over its longest side, for the
/// repair to refine it at its centre.
///
/// A thinner one fails its chord along its longest side, where its plane,
/// spanned by that side and a height of nothing, is any plane through the
/// side. Its centre stands a third of its height off that side, and the
/// triangle it leaves there is as long and a third as tall: round after
/// round the repair would stack slivers on the same side and never split
/// it. The side is split instead, at its middle.
const THIN: f64 = 1e-3;

/// How the repair refines a triangle, by how thin it is ([`THIN`]).
enum Thin {
    /// Thick enough: at its centre.
    No,
    /// At the middle of its longest side.
    Split(SpadePoint<f64>),
    /// Its longest side is the face's border, which is not split, and the
    /// corner across from it, an interior point all but on the border's
    /// chord, is taken out: no point added beside that corner turns the
    /// triangle on the chord into one that keeps to the face.
    Clear(SpadePoint<f64>),
}

/// How the repair refines `triangle`, its scaled chart `corners` and
/// `area`, by how thin it is.
fn sliver_split(
    triangle: &spade::handles::FaceHandle<
        '_,
        spade::handles::InnerTag,
        SpadePoint<f64>,
        (),
        spade::CdtEdge<()>,
        (),
    >,
    corners: [(f64, f64); 3],
    area: f64,
) -> Thin {
    let length = |i: usize| {
        let (a, b) = (corners[i], corners[(i + 1) % 3]);
        (b.0 - a.0).hypot(b.1 - a.1)
    };
    let longest = (0..3)
        .max_by(|&i, &j| length(i).total_cmp(&length(j)))
        .unwrap_or(0);
    if 2.0 * area >= THIN * length(longest) * length(longest) {
        return Thin::No;
    }
    let (a, b) = (corners[longest], corners[(longest + 1) % 3]);
    let border = triangle.adjacent_edges().iter().any(|e| {
        let (p, q) = (e.from().position(), e.to().position());
        let (p, q) = ((p.x, p.y), (q.x, q.y));
        e.is_constraint_edge() && ((p, q) == (a, b) || (p, q) == (b, a))
    });
    if border {
        let c = corners[(longest + 2) % 3];
        Thin::Clear(SpadePoint::new(c.0, c.1))
    } else {
        Thin::Split(SpadePoint::new(
            f64::midpoint(a.0, b.0),
            f64::midpoint(a.1, b.1),
        ))
    }
}
