//! Edge sizing in space, not in the surface chart.

use super::*;

/// The same placement and shared trim positions used when lifting the CDT.
#[derive(Clone, Copy)]
pub(super) struct World<'a> {
    pub(super) requested: Deflection,
    pub(super) placement: &'a ogeom_math::Transform,
    pub(super) anchors: &'a ogeom_core::FastMap<(u64, u64), Point>,
}

impl World<'_> {
    pub(super) fn point(
        &self,
        surface: &SurfaceGeometry,
        (u, v): (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<Point> {
        if let Some(&p) = self.anchors.get(&(u.to_bits(), v.to_bits())) {
            return Ok(p);
        }
        Ok(self.placement.apply(surface.point_at(u, v, tol)?))
    }
}

/// Repairs, welding and border stitching can change both ends and
/// connectivity. The certificate is the final list of edges, not the grid.
pub(super) fn check_mesh(mesh: &Triangulation, deflection: Deflection) -> OgeomResult<()> {
    if let Some(max) = deflection.max_edge {
        for triangle in &mesh.triangles {
            let [a, b, c] = triangle.map(|i| mesh.positions[i as usize]);
            for (p, q) in [(a, b), (b, c), (c, a)] {
                crate::discretize::check_length(p, q, max)?;
            }
        }
    }
    Ok(())
}

/// A length request can grow quadratically even on a flat face. Bound
/// the CDT and its repair maps to a million vertices per sized face,
/// rather than continuing past hundreds of megabytes of working storage.
pub(super) fn check_capacity(
    cdt: &ConstrainedDelaunayTriangulation<SpadePoint<f64>>,
    deflection: Deflection,
) -> OgeomResult<()> {
    if deflection.sized() && cdt.num_vertices() >= 1_000_000 {
        ogeom_bail!(
            NotDone,
            "edge sizing exceeds the 1,000,000 vertex face refinement budget"
        );
    }
    Ok(())
}

/// A Delaunay insertion can connect to more than just the triangle it
/// lands in. Keep new points clear of *all* earlier ones, including the
/// boundary. Keeping a removed repair point here is conservative.
#[derive(Default)]
pub(super) struct Spacing<'a> {
    world: Option<World<'a>>,
    min: Option<f64>,
    cells: ogeom_core::FastMap<[i64; 3], Vec<Point>>,
    pub(super) blocked: bool,
}

impl<'a> Spacing<'a> {
    pub(super) fn new(
        min: Option<f64>,
        world: Option<World<'a>>,
        rings: &[Vec<Point2>],
        surface: &SurfaceGeometry,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let min = world.map_or(min, |w| w.requested.min_edge);
        let mut spacing = Self {
            min,
            world,
            ..Self::default()
        };
        if let Some(width) = min {
            for uv in rings.iter().flatten() {
                let p = spacing.point(surface, (uv.x, uv.y), tol)?;
                spacing.cells.entry(cell(p, width)).or_default().push(p);
            }
        }
        Ok(spacing)
    }

    fn point(
        &self,
        surface: &SurfaceGeometry,
        uv: (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<Point> {
        match self.world {
            Some(world) => world.point(surface, uv, tol),
            None => surface.point_at(uv.0, uv.1, tol),
        }
    }

    pub(super) fn admit(
        &mut self,
        surface: &SurfaceGeometry,
        uv: (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<bool> {
        let Some(min) = self.min else { return Ok(true) };
        let p = self.point(surface, uv, tol)?;
        let key @ [x, y, z] = cell(p, min);
        for i in x.saturating_sub(1)..=x.saturating_add(1) {
            for j in y.saturating_sub(1)..=y.saturating_add(1) {
                for k in z.saturating_sub(1)..=z.saturating_add(1) {
                    if self.cells.get(&[i, j, k]).is_some_and(|ps| {
                        ps.iter()
                            .any(|&q| !crate::discretize::at_least_length(q, p, min))
                    }) {
                        return Ok(false);
                    }
                }
            }
        }
        self.cells.entry(key).or_default().push(p);
        Ok(true)
    }
}

// Round up to a power of two so cell boundaries are binary and dividing
// cannot round two neighbours apart. A saturated index only adds candidates.
#[allow(clippy::cast_possible_truncation, reason = "saturating cell index")]
fn cell(p: Point, min: f64) -> [i64; 3] {
    let fraction = (1_u64 << 52) - 1;
    let width = f64::from_bits((min.to_bits() + fraction) & !fraction);
    [p.x, p.y, p.z].map(|c| (c / width).floor() as i64)
}

#[cfg(test)]
#[test]
#[allow(clippy::unwrap_used, reason = "test fixture")]
fn spacing_compares_without_squaring_out_of_range() {
    use ogeom_math::{Frame, Plane};
    let tol = Tolerances::millimetres();
    let plane: SurfaceGeometry = ogeom_geom::PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    for unit in [2.0_f64.powi(-700), 2.0_f64.powi(700)] {
        let mut spacing = Spacing::new(Some(unit), None, &[], &plane, tol).unwrap();
        assert!(spacing.admit(&plane, (0.0, 0.0), tol).unwrap());
        // Twice the floor away is kept, half of it is not.
        assert!(spacing.admit(&plane, (2.0 * unit, 0.0), tol).unwrap());
        assert!(!spacing.admit(&plane, (0.0, 0.5 * unit), tol).unwrap());
        assert!(
            !spacing
                .admit(&plane, (0.5 * unit, 0.5 * unit), tol)
                .unwrap()
        );
    }
}
