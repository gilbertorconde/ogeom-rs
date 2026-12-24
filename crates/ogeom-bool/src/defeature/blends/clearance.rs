//! A conservative certificate for the rebuilt shell. A plane's signed
//! distance has its extrema on the boundary of another plane patch and
//! on the boundary of a cylindrical patch (affine along each generator).
//! Require a supporting plane and account for every contact by incidence.
//! For wall against wall require separation of the entire cylinders.

use super::{edge_ends, geometry, placed_surface, point};
use core::f64::consts::TAU;
use ogeom_core::{FastMap, FastSet, OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Curve, SurfaceGeometry};
use ogeom_math::{Circle, Cylinder, Plane, Point, Vector};
use ogeom_topo::{Filter, Model, Orientation, Shape, ShapeType, TShapeId, explore};

struct Boundary {
    ends: [(TShapeId, Point); 2],
    arc: Option<(Circle, f64, f64)>,
    senses: [usize; 2],
}

pub(super) fn certify(model: &Model, shell: &Shape, tol: Tolerances) -> OgeomResult<()> {
    let mut planes = Vec::new();
    let mut walls = Vec::new();
    let mut boundary: FastMap<TShapeId, Boundary> = FastMap::default();
    for face in explore(model, shell, Filter::OfType(ShapeType::Face))? {
        let mut vertices = FastSet::default();
        let mut edges = FastSet::default();
        let mut surface = placed_surface(model, &face, tol)?;
        while let SurfaceGeometry::Trimmed(t) = surface {
            surface = t.basis().clone();
        }
        let mut generators = 0;
        for edge in explore(model, &face, Filter::OfType(ShapeType::Edge))? {
            let (a, b) = edge_ends(model, &edge)?;
            vertices.extend([a.node(), b.node()]);
            edges.insert(edge.node());
            let (curve, (lo, hi)) = geometry(model, &edge, tol)?;
            let arc = match curve {
                Curve::Line(l) => {
                    if let SurfaceGeometry::Cylinder(c) = &surface {
                        if !l
                            .axis()
                            .direction
                            .is_parallel(c.cylinder().axis().direction, tol)
                        {
                            ogeom_bail!(Construction, "a wall edge is not a generator");
                        }
                        generators += 1;
                    }
                    None
                }
                Curve::Circle(c) if hi - lo <= TAU + tol.parametric() => {
                    Some((c.forward(tol)?.circle(), lo, hi))
                }
                _ => ogeom_bail!(
                    Construction,
                    "cannot certify clearance of a non-linear, non-circular boundary"
                ),
            };
            let entry = boundary.entry(edge.node()).or_insert(Boundary {
                ends: [(a.node(), point(model, &a)?), (b.node(), point(model, &b)?)],
                arc,
                senses: [0; 2],
            });
            entry.senses[usize::from(edge.orientation() == Orientation::Reversed)] += 1;
        }
        match surface {
            SurfaceGeometry::Plane(p) => {
                let plane = p.plane();
                let mut n = plane.normal().vector() * plane.frame().handedness().sign();
                if face.orientation() == Orientation::Reversed {
                    n = -n;
                }
                planes.push((plane, n, vertices, edges));
            }
            SurfaceGeometry::Cylinder(c) if generators == 2 => {
                let wall = c.cylinder();
                if walls.iter().any(|&other| !apart(wall, other, tol)) {
                    ogeom_bail!(
                        Construction,
                        "cannot exclude contact with another cylindrical face"
                    );
                }
                walls.push(wall);
            }
            _ => ogeom_bail!(
                Construction,
                "cannot certify clearance from another face on this surface"
            ),
        }
    }
    if boundary.is_empty() || boundary.values().any(|e| e.senses != [1, 1]) {
        ogeom_bail!(Construction, "the recovered shell is open or non-manifold");
    }
    for (i, (plane, normal, vertices, edges)) in planes.iter().enumerate() {
        if planes[..i].iter().any(|(other, ..)| {
            plane.normal().is_parallel(other.normal(), tol) && plane.contains(other.origin(), tol)
        }) {
            ogeom_bail!(
                Construction,
                "cannot exclude coincident faces on the same plane"
            );
        }
        for (id, edge) in &boundary {
            if !edges.contains(id) && !edge.clear(*plane, *normal, vertices, tol) {
                ogeom_bail!(
                    Construction,
                    "the extension could cross or cover another face"
                );
            }
        }
    }
    Ok(())
}

fn apart(a: Cylinder, b: Cylinder, tol: Tolerances) -> bool {
    let distance = a.axis().distance_to(b.axis().location);
    a.axis().direction.is_parallel(b.axis().direction, tol)
        && (distance > a.radius() + b.radius() + tol.confusion()
            || distance + tol.confusion() < (a.radius() - b.radius()).abs())
}

impl Boundary {
    fn clear(
        &self,
        plane: Plane,
        n: Vector,
        vertices: &FastSet<TShapeId>,
        tol: Tolerances,
    ) -> bool {
        let height = |p: Point| (p - plane.origin()).dot(n);
        let mut contacts = 0;
        for (id, p) in self.ends {
            let h = height(p);
            if h > tol.confusion() || (h >= -tol.confusion() && !vertices.contains(&id)) {
                return false;
            }
            contacts += usize::from(vertices.contains(&id));
        }
        let Some((circle, lo, hi)) = self.arc else {
            // A whole line segment in the plane must be a shared edge.
            return contacts < 2;
        };
        // On the arc h = h0 + r (x cos t + y sin t). The endpoints
        // above and this one stationary maximum exhaust its upper bound.
        let x = circle.frame().x().vector().dot(n);
        let y = circle.frame().y().vector().dot(n);
        let amplitude = circle.radius() * x.hypot(y);
        if amplitude <= tol.confusion() {
            return height(circle.centre()) + amplitude < -tol.confusion();
        }
        let phase = (y.atan2(x) - lo).rem_euclid(TAU);
        if phase > hi - lo {
            return true;
        }
        let maximum = height(circle.centre()) + amplitude;
        if maximum < -tol.confusion() {
            return true;
        }
        // A tangent join may attain the bound at a shared endpoint.
        // Arc length bounds the positional error of that identification.
        maximum <= tol.confusion()
            && (phase.min(hi - lo - phase) * circle.radius() <= tol.confusion())
            && contacts > 0
    }
}
