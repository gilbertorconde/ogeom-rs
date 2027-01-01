//! The trims a solid's faces state on their surfaces, taken off for a blend.
//!
//! A face can stand on a trimmed surface: a cylinder restricted to the
//! window the face takes up, as many files state every wall they hold. The
//! trim says nothing the face's own wires do not, but a seat is read by the
//! kind of its surface, and a trimmed cylinder is no cylinder there; nor
//! can a face the blend extends run on past the window.

use ogeom_core::{FastSet, OgeomResult};
use ogeom_geom::SurfaceGeometry;
use ogeom_topo::{Model, NodeData, Shape, ShapeType};

/// A copy of `model` in which each face of `solid` standing on a trimmed
/// surface stands on the surface the trim restricts; `None` where no face
/// stands on one.
///
/// The surface is widened in place, under the same parameters, so every
/// shape, every pcurve and every surface id reads in the copy as it does in
/// `model`. A trim that some face with no wires stands on is kept: that
/// face's boundary is the window.
///
/// # Errors
///
/// As exploring the solid.
pub(crate) fn taken_off(model: &Model, solid: &Shape) -> OgeomResult<Option<Model>> {
    let mut trimmed = Vec::new();
    for face in ogeom_topo::explore_unique(model, solid, ShapeType::Face)? {
        let Some(data) = model.node(&face).and_then(|n| n.data().as_face()) else {
            continue;
        };
        if let Some(SurfaceGeometry::Trimmed(trim)) = model.geometry().surface(data.surface) {
            let mut whole = trim.basis();
            while let SurfaceGeometry::Trimmed(inner) = whole {
                whole = inner.basis();
            }
            trimmed.push((data.surface, whole.clone()));
        }
    }
    if trimmed.is_empty() {
        return Ok(None);
    }
    let bounded_by_window: FastSet<_> = model
        .nodes()
        .filter(|(_, node)| node.children().is_empty())
        .filter_map(|(_, node)| match node.data() {
            NodeData::Face(data) => Some(data.surface),
            _ => None,
        })
        .collect();
    trimmed.retain(|(id, _)| !bounded_by_window.contains(id));
    if trimmed.is_empty() {
        return Ok(None);
    }
    let mut copy = model.clone();
    for (id, whole) in trimmed {
        if let Some(held) = copy.geometry_mut().surface_mut(id) {
            *held = whole;
        }
    }
    Ok(Some(copy))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "test code")]
mod tests {
    use super::*;
    use ogeom_core::Tolerances;
    use ogeom_geom::TrimmedSurface;
    use ogeom_math::Frame;
    use ogeom_topo::{FaceData, SurfaceId};

    const T: Tolerances = Tolerances::millimetres();

    /// A box with one face's plane trimmed twice over, and that surface.
    fn trimmed_box() -> (Model, Shape, SurfaceId, SurfaceGeometry) {
        let mut model = Model::new();
        let solid = ogeom_algo::make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T)
            .unwrap()
            .shape;
        let face = ogeom_topo::explore_unique(&model, &solid, ShapeType::Face).unwrap()[0].clone();
        let id = model.node(&face).unwrap().data().as_face().unwrap().surface;
        let plane = model.geometry().surface(id).unwrap().clone();
        let mut trim = plane.clone();
        for reach in [20.0, 10.0] {
            let window = (-reach, reach);
            trim = TrimmedSurface::new(trim, window, window, T).unwrap().into();
        }
        *model.geometry_mut().surface_mut(id).unwrap() = trim;
        (model, solid, id, plane)
    }

    #[test]
    fn trims_come_off_down_to_the_surface_once() {
        let (model, solid, id, plane) = trimmed_box();
        let copy = taken_off(&model, &solid).unwrap().unwrap();
        assert_eq!(copy.geometry().surface(id), Some(&plane));
        assert!(taken_off(&copy, &solid).unwrap().is_none());
    }

    #[test]
    fn a_trim_that_bounds_a_face_with_no_wires_is_kept() {
        let (mut model, solid, id, _) = trimmed_box();
        model
            .add_face(FaceData::new(id, ogeom_topo::Location::identity()), &[])
            .unwrap();
        assert!(taken_off(&model, &solid).unwrap().is_none());
    }
}
