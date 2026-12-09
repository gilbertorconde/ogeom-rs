//! Text as planar faces: the built-in font's strokes drawn with a pen of a
//! given width.

use ogeom_algo::{Built, History, make_compound, make_face, make_prism, make_wire};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{PlaneSurface, SurfaceGeometry};
use ogeom_math::{Frame, Plane};
use ogeom_topo::{Model, NodeData, Shape, ShapeType, explore_unique};

use crate::{Cap, Join, thicken_open_wire};

/// `text` as [`make_text`](ogeom_algo::make_text) draws it in the `xy`
/// plane of `frame`, `height` tall at the capitals, each stroke drawn with
/// a round pen `width` across: the faces of the strokes' bands unioned,
/// facing along the frame's `z`.
///
/// Each straight piece of a stroke is a band with round ends, and the
/// union of a stroke's pieces is its band with every corner rounded, so a
/// stroke touching itself (a P's bowl meeting its stem, a loop closing) is
/// drawn as the pen draws it, and strokes crossing each other merge. A
/// closed loop keeps its hole where the hole is wider than the pen. The
/// result is a compound of faces, one per connected piece of ink, with
/// history generating each from nothing.
///
/// Embossing or engraving is a prism of these faces and a boolean.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `width` is not finite and positive, and as [`make_text`](ogeom_algo::make_text)
/// for the height and the characters.
pub fn make_text_faces(
    model: &mut Model,
    text: &str,
    frame: &Frame,
    height: f64,
    width: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !width.is_finite() || width <= tol.confusion() {
        ogeom_bail!(Construction, "a pen {width} wide draws nothing");
    }
    let strokes = ogeom_algo::make_text(model, text, frame, height, tol)?.shape;
    let plane = Plane::new(*frame);
    let up = frame.z().vector();
    // Each piece's band stood below the text plane, so that the union's
    // faces in the plane face along `z`.
    let depth = width.max(height);
    let mut solids = Vec::new();
    for edge in explore_unique(model, &strokes, ShapeType::Edge)? {
        let piece = make_wire(model, &[edge], tol)?.shape;
        let outline = thicken_open_wire(
            model,
            &piece,
            plane,
            0.5 * width,
            -0.5 * width,
            Cap::Round,
            Join::Arc,
            tol,
        )?
        .shape;
        let face = make_face(
            model,
            SurfaceGeometry::Plane(PlaneSurface::new(plane)),
            &[outline],
            tol,
        )?
        .shape;
        solids.push(make_prism(model, &face, up * -depth, tol)?.shape);
    }
    if solids.is_empty() {
        ogeom_bail!(Construction, "text {text:?} has no strokes to draw");
    }
    let ink = if solids.len() == 1 {
        solids.remove(0)
    } else {
        ogeom_bool::fuse_all(model, &solids, tol)?.shape
    };
    let mut faces = Vec::new();
    for face in explore_unique(model, &ink, ShapeType::Face)? {
        if in_plane(model, &face, frame, tol)? {
            faces.push(face);
        }
    }
    let compound = make_compound(model, &faces)?.shape;
    let mut history = History::new();
    history.generate(&strokes, compound.clone());
    Ok(Built::new(compound, history))
}

/// Whether `face` lies in the `xy` plane of `frame`, facing along its `z`:
/// a face of the ink's top.
fn in_plane(model: &Model, face: &Shape, frame: &Frame, tol: Tolerances) -> OgeomResult<bool> {
    let Some(NodeData::Face(data)) = model.node(face).map(ogeom_topo::TShape::data) else {
        return Ok(false);
    };
    if !matches!(
        model.geometry().surface(data.surface),
        Some(SurfaceGeometry::Plane(_))
    ) {
        return Ok(false);
    }
    let (at, normal) = ogeom_algo::face_normal(model, face, tol)?;
    let up = frame.z().vector();
    Ok((at - frame.origin()).dot(up).abs() <= tol.confusion()
        && normal.dot(up) > 1.0 - tol.angular())
}
