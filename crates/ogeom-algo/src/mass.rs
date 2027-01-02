//! Mass properties: how much there is, where its centre is, and how it resists
//! being spun.
//!
//! Three measures, one for each dimension a shape can have (the length of its
//! edges, the area of its faces, the volume it encloses), each with the centre
//! of that measure and the inertia tensor about that centre.
//!
//! # Integrated on the surfaces where possible, meshed where not
//!
//! Area and volume are integrated on the exact surfaces first. A face on a
//! plane, cylinder, cone, sphere or torus bounded by a chart rectangle or a
//! full circle has a closed form, and so does one on a trim of such a
//! surface, or on an offset that is one at every parameter of the face; any
//! other face with pcurves is integrated round its chart boundary by
//! Green's theorem. Either way the result
//! reports a deflection of zero: exact to rounding where the pcurves are
//! the edges' own curves on the surface, and within what the edges'
//! stated tolerances allow where a pcurve was fitted to its edge. How far
//! each pcurve stands off its edge's curve is bounded over its whole
//! length, not read at a few points of it, and a face whose pcurve may
//! stand off further than that allows, widest and on average, is measured
//! on its mesh, unless the curve has a closed form to close the strip
//! between them against.
//!
//! A face's placement may scale: it is integrated on its surface placed
//! rigidly, and each sample is carried out by the scale.
//!
//! A shape with a face neither can take (no pcurves, a boundary that does
//! not close in the chart) is measured on its tessellation instead, and
//! the result carries the deflection it was computed at. Halving the
//! deflection and seeing the answer move tells a caller how much to trust
//! it; [`MassProperties::deflection`] is what makes that check possible.
//! Lengths are always measured on a discretization.
//!
//! # The one formula
//!
//! Length, area and volume all reduce to summing over simplices (segments,
//! triangles, tetrahedra), and the second moment of a simplex has the same
//! shape in every dimension:
//!
//! ```text
//! ∫ x_i x_j  =  m / (n(n+1)) · [ Σ_k p_k p_kᵀ + (Σ_k p_k)(Σ_k p_k)ᵀ ]
//! ```
//!
//! for `n` vertices and measure `m`. Barycentric integration gives it: the
//! integral of `λ_a λ_b` over a simplex is `m·d!·(1+δ_ab)/(d+2)!`, and
//! `n(n+1)` is what that collapses to. One function serves all three, which is
//! also why the three agree with each other rather than drifting apart.

use ogeom_core::diag::Channel;
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Transformable as _;
use ogeom_math::{Direction, Matrix3, Point, Vector};
use ogeom_mesh::{Deflection, discretize};
use ogeom_topo::{EdgeRepr, Filter, Model, NodeData, Shape, ShapeType, explore, explore_unique};

/// How much of something there is, and how it is distributed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MassProperties {
    /// The measure: length, area or volume, depending on what was asked for.
    ///
    /// Never negative. A volume computed from an inward-wound shell would come
    /// out negative, which says the shell is inside out rather than that the
    /// solid has negative volume, so that case is an error instead.
    pub mass: f64,
    /// The centre of the measure: the centroid, or centre of mass at uniform
    /// density.
    pub centre: Point,
    /// The inertia tensor about [`MassProperties::centre`], at unit density.
    ///
    /// About the centre, not the origin: an inertia about the origin says as
    /// much about where the part happens to sit as about the part.
    /// [`MassProperties::inertia_about`] moves it elsewhere.
    pub inertia: Matrix3,
    /// The chord deflection the tessellation was built to.
    ///
    /// The honest statement of accuracy. For a shape with only planar faces
    /// and straight edges the result is exact whatever this says, because the
    /// tessellation is exact.
    ///
    /// Zero where every face was integrated on its own surface, bounded by
    /// its pcurves: to rounding where the pcurves are the edges' own
    /// curves on the surface. A pcurve fitted to its edge stands off it by
    /// up to the edge's stated tolerance, and the region it bounds by as
    /// much, so the result then holds to what the edges' tolerances allow:
    /// the boundary's length times the tolerance, for an area, or times a
    /// hundred confusion distances where an edge states less. A pcurve
    /// standing further off over a short stretch moves the region by no
    /// more than the strip between it and the curve, and is taken as it
    /// stands where that strip averages within the same width over their
    /// lengths. A face whose pcurve may stand off its edge's curve further
    /// than that, widest and on average, is measured on its mesh, and the
    /// result carries the chord, unless the curve has a closed form (a
    /// line, a conic), the pcurve stands within ten thousand confusion
    /// distances of it, and the strip between the two is integrated with
    /// the face. How far a pcurve stands off is bounded over its whole
    /// length, not read at a few points of it; the curve is read only
    /// beside the pcurve, since the two may each end anywhere within their
    /// vertex's tolerance.
    ///
    /// To rounding means to 1e-12 of each face's own measure, or to the
    /// rounding of its samples where that is larger. A sample is a point
    /// of the surface, rounded by about `eps` times the surface's size
    /// plus each parameter's magnitude times the surface's rate along it,
    /// and the integral holds to that rounding over the face's span. A
    /// face 1e-4 across on a ball of radius 1e3, at parameters near π,
    /// holds to about 1e-8 of its measure. A face far out in its surface's
    /// chart rounds so too: on a plane framed at the origin, by `eps` times
    /// the face's distance from the frame's origin. A face whose samples'
    /// rounding keeps its integral from settling is left to the mesh. The
    /// ends each integral across the chart runs between round as well, by
    /// `eps` times their size.
    ///
    /// The placement of the shape asked about does not enter: a shape
    /// moved, turned or mirrored by its own placement is measured where it
    /// is drawn, and the result carried through the placement. For a
    /// volume, so is each solid of a compound of several. Any other
    /// placement, one within the shape or one that scales, places the
    /// surfaces before they are sampled, and adds about `eps` times the
    /// distance it moves them to their samples' rounding.
    pub deflection: f64,
}

impl MassProperties {
    /// Nothing: no mass, at the origin, resisting nothing.
    #[must_use]
    pub const fn none(deflection: f64) -> Self {
        Self {
            mass: 0.0,
            centre: Point::ORIGIN,
            inertia: Matrix3::ZERO,
            deflection,
        }
    }

    /// The inertia tensor about some other point, by the parallel axis theorem.
    #[must_use]
    pub fn inertia_about(&self, point: Point) -> Matrix3 {
        let d = self.centre - point;
        // Moving *away* from the centre can only increase inertia, which is the
        // sign convention here: the centre is the minimum.
        add(self.inertia, displacement_term(self.mass, d))
    }

    /// The radius of gyration about an axis through the centre.
    ///
    /// The distance at which a point of the same mass would have the same
    /// inertia. Zero mass has no such distance, so this returns `None` rather
    /// than dividing by it.
    #[must_use]
    pub fn radius_of_gyration(&self, axis: Direction) -> Option<f64> {
        if self.mass <= 0.0 {
            return None;
        }
        let v = axis.vector();
        let i = quadratic_form(self.inertia, v);
        Some((i / self.mass).max(0.0).sqrt())
    }

    /// The principal moments, smallest first, with the axes they act about.
    ///
    /// The eigenvectors of a symmetric tensor, so the axes are orthogonal. A
    /// shape with rotational symmetry has repeated moments and the axes in that
    /// plane are arbitrary but still orthogonal, which is correct, not a
    /// failure: any pair of perpendicular axes in that plane is principal.
    ///
    /// # Errors
    ///
    /// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if the eigen-solver does
    /// not converge, which for a symmetric 3×3 means the tensor was not finite.
    pub fn principal_axes(&self, tol: Tolerances) -> OgeomResult<[(f64, Direction); 3]> {
        let m = nalgebra::Matrix3::from_row_slice(&[
            self.inertia.rows[0][0],
            self.inertia.rows[0][1],
            self.inertia.rows[0][2],
            self.inertia.rows[1][0],
            self.inertia.rows[1][1],
            self.inertia.rows[1][2],
            self.inertia.rows[2][0],
            self.inertia.rows[2][1],
            self.inertia.rows[2][2],
        ]);
        if !m.iter().all(|x| x.is_finite()) {
            ogeom_bail!(NotDone, "the inertia tensor is not finite");
        }
        // Symmetric by construction, so the eigenvalues are real and this
        // always converges; the general solver would return complex pairs.
        let eigen = nalgebra::SymmetricEigen::new(m);

        let mut out: Vec<(f64, Direction)> = Vec::with_capacity(3);
        for i in 0..3 {
            let column = eigen.eigenvectors.column(i);
            let axis = Direction::new(Vector::new(column[0], column[1], column[2]), tol)?;
            out.push((eigen.eigenvalues[i], axis));
        }
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
        Ok([out[0], out[1], out[2]])
    }
}

/// The length of a shape's edges, and how it is distributed.
///
/// Every distinct edge counts once, however many faces it bounds: the wire
/// frame of the shape, not a tally weighted by use.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the deflection
/// settings are unusable, or a curve is missing from the model.
pub fn linear_properties(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<MassProperties> {
    deflection.validate()?;
    let mut acc = Accumulator::new();

    for edge in explore_unique(model, shape, ShapeType::Edge)? {
        let Some(node) = model.node(&edge) else {
            ogeom_bail!(Dangling, "edge is not in this model");
        };
        let NodeData::Edge(data) = node.data() else {
            ogeom_bail!(Construction, "edge node holds no edge data");
        };
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            continue;
        };
        let Some(geometry) = model.geometry().curve(*curve) else {
            ogeom_bail!(Dangling, "curve is not in this model");
        };
        let placement = edge.transform(model.datums())?;
        let line = discretize(geometry, *range, deflection, tol)?;
        for w in line.points.windows(2) {
            let (a, b) = (placement.apply(w[0]), placement.apply(w[1]));
            acc.add(&[a, b], a.distance(b));
        }
    }
    Ok(acc.finish(deflection.chord))
}

/// The area of a shape's faces, and how it is distributed.
///
/// # Errors
///
/// As [`ogeom_mesh::triangulate_face`].
pub fn surface_properties(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<MassProperties> {
    deflection.validate()?;
    if let Some(carried) = carried_home(model, shape, |home| {
        surface_properties(model, home, deflection, tol)
    })? {
        return Ok(carried);
    }
    if let Some(exact) = exact_surface_properties(model, shape, tol)? {
        return Ok(exact);
    }
    let mut acc = Accumulator::new();

    for face in explore(model, shape, Filter::OfType(ShapeType::Face))? {
        let mesh = ogeom_mesh::triangulate_face(model, &face, deflection, tol)?;
        for triangle in &mesh.triangles {
            let [a, b, c] = triangle.map(|i| mesh.positions[i as usize]);
            // Unsigned: a reversed face still has the same area, and summing
            // signed areas would cancel a solid's own surface to nothing.
            let area = (b - a).cross(c - a).magnitude() * 0.5;
            acc.add(&[a, b, c], area);
        }
    }
    Ok(acc.finish(deflection.chord))
}

/// The volume a shape encloses, and how it is distributed.
///
/// Each shell of a solid with several is weighed facing out of the solid's
/// material, as a probe off its faces finds: a void whose faces all point
/// into the material (turned inside out as a whole, which no edge between
/// its faces shows) is still taken away, not added. A face whose flag
/// points into the material, against the neighbours it shares edges
/// with, is counted turned back the same way.
///
/// # Errors
///
/// As [`surface_properties`], plus
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the boundary is
/// not closed, or is wound inward so that the volume comes out negative. Both
/// mean the answer would be meaningless rather than merely inaccurate: the
/// divergence theorem needs a closed, outward-oriented boundary, and without
/// one the sum is a number with no interpretation.
pub fn volume_properties(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<MassProperties> {
    volume_with(model, shape, deflection, Turning::Probed, None, tol)
}

/// The volume a shape encloses with no face turned against its neighbours
/// turned back: such a face leaves the closed form to the mesh, which
/// counts it as the mesh's own repair does. For a builder asking whether
/// its faces face the way it meant, where a probe that turns them back
/// would hide the fault the volume is asked to show.
///
/// # Errors
///
/// As [`volume_properties`].
#[doc(hidden)]
pub fn volume_as_flagged(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    kept: Option<&VolumeKept>,
    tol: Tolerances,
) -> OgeomResult<MassProperties> {
    volume_with(model, shape, deflection, Turning::WholeShells, kept, tol)
}

/// What measuring volumes keeps for the next shape asked about, for a
/// caller measuring a run of shapes in which most faces recur unchanged:
/// each face's mesh, each face's regions as the closed forms take them, and
/// each region's closed-form integrals about a reference point. A face is
/// known by its content (see [`ogeom_topo::face_content`]), which is
/// everything any of these reads.
#[doc(hidden)]
#[derive(Default)]
pub struct VolumeKept {
    meshes: ogeom_mesh::FaceMeshCache,
    /// By the face's content and the tolerances: its regions, or `None`
    /// where the closed forms cannot take it.
    regions: std::sync::Mutex<ogeom_core::FastMap<Vec<u8>, Option<Vec<ExactFace>>>>,
    /// By the face's content, the region's place among the face's regions
    /// and the reference's bits: the region's moments, or `None` where its
    /// integral did not settle.
    integrals: std::sync::Mutex<ogeom_core::FastMap<Vec<u8>, Option<Moments>>>,
}

impl std::fmt::Debug for VolumeKept {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("VolumeKept").finish_non_exhaustive()
    }
}

impl VolumeKept {
    /// The face meshes kept, for a caller meshing the same faces.
    pub const fn meshes(&self) -> &ogeom_mesh::FaceMeshCache {
        &self.meshes
    }

    fn regions(&self, key: &[u8]) -> Option<Option<Vec<ExactFace>>> {
        self.regions
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .get(key)
            .cloned()
    }

    fn keep_regions(&self, key: Vec<u8>, found: Option<Vec<ExactFace>>) {
        self.regions
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .insert(key, found);
    }

    fn integral(&self, key: &[u8]) -> Option<Option<Moments>> {
        self.integrals
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .get(key)
            .cloned()
    }

    fn keep_integral(&self, key: Vec<u8>, found: Option<Moments>) {
        self.integrals
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .insert(key, found);
    }
}

/// Which faces the closed form turns over where the probe finds them
/// facing into the material.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Turning {
    /// Any face the probe settles.
    Probed,
    /// Only a whole shell of a solid with several, turned inside out; a
    /// face turned against its neighbours, or any other set facing in,
    /// leaves the closed form to the mesh.
    WholeShells,
}

fn volume_with(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    turning: Turning,
    kept: Option<&VolumeKept>,
    tol: Tolerances,
) -> OgeomResult<MassProperties> {
    deflection.validate()?;
    if let Some(carried) = carried_home(model, shape, |home| {
        volume_with(model, home, deflection, turning, kept, tol)
    })? {
        return Ok(carried);
    }
    if let Some(summed) = solid_by_solid(model, shape, deflection, turning, kept, tol)? {
        return Ok(summed);
    }
    if let Some(exact) = exact_volume_properties(model, shape, turning, kept, deflection, tol)? {
        return Ok(exact);
    }
    if let Some(probed) = probed_mesh_volume(model, shape, deflection, tol)? {
        return Ok(probed);
    }
    let (mut mesh, _, faces) = ogeom_mesh::triangulate_with_face_meshes(
        model,
        shape,
        deflection,
        kept.map(VolumeKept::meshes),
        tol,
    )?;
    if mesh.is_empty() {
        return Ok(MassProperties::none(deflection.chord));
    }
    if !mesh.is_closed() {
        // The flux through a boundary is the sum of the flux through each
        // face, and a face's share needs only that face's own mesh. The
        // welded mesh can stay open where faces meet on edges looser than
        // the weld dares reach, a mesh converted back holding threaded
        // curves a few hundredths off; closure is then asked of the
        // topology, which is what the divergence theorem is about.
        let shells = explore_unique(model, shape, ShapeType::Shell)?;
        let mut closed = !shells.is_empty();
        for shell in &shells {
            closed &= crate::build::is_shell_closed(model, shell)?;
        }
        if !closed {
            ogeom_bail!(
                Construction,
                "the boundary is not closed, so it encloses no volume to measure"
            );
        }
        mesh = ogeom_topo::Triangulation::new();
        for (_, face_mesh) in faces {
            mesh.append(&face_mesh?);
        }
    }

    // The apex every tetrahedron is built on. Any point serves (the signs
    // cancel outside the enclosed region wherever it sits), so it is a point on
    // the mesh, which keeps the tetrahedra the size of the shape instead of the
    // size of its distance from the world origin.
    let apex = mesh.positions[0];
    let mut acc = Accumulator::new();
    for triangle in &mesh.triangles {
        let [a, b, c] = triangle.map(|i| mesh.positions[i as usize]);
        // The signed volume of the tetrahedron on the apex. The cancellation is
        // the divergence theorem doing the work, and why the winding has to be
        // outward.
        let volume = (a - apex).dot((b - apex).cross(c - apex)) / 6.0;
        acc.add(&[apex, a, b, c], volume);
    }

    if acc.mass < 0.0 {
        ogeom_bail!(
            Construction,
            "the boundary is wound inward, so the volume came out negative"
        );
    }
    Ok(acc.finish(deflection.chord))
}

/// The volume of a shape holding several solids, each measured on its own
/// and summed; `None` where it holds fewer than two, or a face under no
/// solid.
///
/// Each solid's boundary closes on its own, and is measured whole about a
/// point of its own. Taken together, one face of one solid the closed forms
/// could not take would send every solid to the mesh, and a face's mesh may
/// stand off its surface by as much as a loose vertex on its outline does:
/// a plane's mesh drawn through a vertex standing off it tilts every
/// triangle reaching that corner. And a solid whose faces meet only within
/// a loose vertex closes only to within it, so its sum moves with the
/// point it is taken about, which for the whole shape may lie on another
/// solid.
fn solid_by_solid(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    turning: Turning,
    kept: Option<&VolumeKept>,
    tol: Tolerances,
) -> OgeomResult<Option<MassProperties>> {
    let solids = explore(model, shape, Filter::OfType(ShapeType::Solid))?;
    if solids.len() < 2 {
        return Ok(None);
    }
    let mut under: ogeom_core::FastSet<Occurrence> = ogeom_core::FastSet::default();
    for solid in &solids {
        for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
            under.insert((face.node(), face.location().clone()));
        }
    }
    for face in explore(model, shape, Filter::OfType(ShapeType::Face))? {
        if !under.contains(&(face.node(), face.location().clone())) {
            return Ok(None);
        }
    }
    let mut each = Vec::with_capacity(solids.len());
    for solid in &solids {
        each.push(volume_with(model, solid, deflection, turning, kept, tol)?);
    }
    Ok(Some(summed(&each, deflection.chord)))
}

/// The mass properties of several disjoint pieces taken together: their
/// masses summed, about their joint centre.
fn summed(each: &[MassProperties], chord: f64) -> MassProperties {
    let mass: f64 = each.iter().map(|p| p.mass).sum();
    if mass <= 0.0 {
        return MassProperties::none(chord);
    }
    let mut moment = Vector::ZERO;
    for p in each {
        moment += (p.centre - Point::ORIGIN) * p.mass;
    }
    let centre = Point::ORIGIN + moment * (1.0 / mass);
    let mut inertia = Matrix3::ZERO;
    for p in each {
        inertia = add(inertia, p.inertia_about(centre));
    }
    MassProperties {
        mass,
        centre,
        inertia,
        deflection: each.iter().map(|p| p.deflection).fold(0.0, f64::max),
    }
}

/// The meshed volume of a shape holding a solid with more than one shell,
/// each face turned out by probing it against its own solid; `None` where
/// no solid of `shape` has more than one shell.
///
/// The whole-shape mesh mends a minority of turned faces within each
/// connected piece, and a void is a piece of its own: turned inside out as
/// a whole it agrees with itself and is weighed as material. So every face
/// under a solid is asked which way it faces, as `check` asks, and one
/// facing in is counted turned over. A face the probe cannot settle is
/// counted as its flag says.
fn probed_mesh_volume(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Option<MassProperties>> {
    let solids = explore(model, shape, Filter::OfType(ShapeType::Solid))?;
    let mut several = false;
    for solid in &solids {
        several |= explore(model, solid, Filter::OfType(ShapeType::Shell))?.len() > 1;
    }
    if !several {
        return Ok(None);
    }
    for shell in explore_unique(model, shape, ShapeType::Shell)? {
        if !crate::build::is_shell_closed(model, &shell)? {
            ogeom_bail!(
                Construction,
                "the boundary is not closed, so it encloses no volume to measure"
            );
        }
    }
    // Every face with the solid it bounds, then any face under none.
    let mut faces: Vec<(Shape, Option<usize>)> = Vec::new();
    let mut seen: ogeom_core::FastSet<Occurrence> = ogeom_core::FastSet::default();
    for (at, solid) in solids.iter().enumerate() {
        for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
            seen.insert((face.node(), face.location().clone()));
            faces.push((face, Some(at)));
        }
    }
    for face in explore(model, shape, Filter::OfType(ShapeType::Face))? {
        if !seen.contains(&(face.node(), face.location().clone())) {
            faces.push((face, None));
        }
    }
    let mut boundaries: Vec<Option<crate::SolidBoundary>> = Vec::with_capacity(solids.len());
    for solid in &solids {
        boundaries.push(or_mesh(
            crate::check::probe_boundary(model, solid, tol).map(Some),
            None,
        )?);
    }
    let agreement = ogeom_mesh::edge_agreement_for(model, shape, deflection, tol)?;
    let meshes = ogeom_core::parallel::map_ordered(&faces, |_, (face, at)| {
        let mesh = ogeom_mesh::triangulate_face_agreed(model, face, deflection, &agreement, tol)?;
        let boundary = at.and_then(|at| boundaries[at].as_ref());
        let inward = match boundary {
            Some(boundary) => {
                or_mesh(crate::check::faces_inward(model, face, boundary, tol), None)?
            }
            None => None,
        };
        Ok((mesh, inward == Some(true)))
    });
    let mut acc = Accumulator::new();
    let mut apex: Option<Point> = None;
    for one in meshes {
        let (mesh, turned) = one?;
        let Some(&first) = mesh.positions.first() else {
            continue;
        };
        // Any apex serves, as for the whole-shape mesh.
        let apex = *apex.get_or_insert(first);
        let sign = if turned { -1.0 } else { 1.0 };
        for triangle in &mesh.triangles {
            let [a, b, c] = triangle.map(|i| mesh.positions[i as usize]);
            let volume = (a - apex).dot((b - apex).cross(c - apex)) / 6.0;
            acc.add(&[apex, a, b, c], volume * sign);
        }
    }
    if apex.is_none() {
        return Ok(Some(MassProperties::none(deflection.chord)));
    }
    if acc.mass < 0.0 {
        ogeom_bail!(
            Construction,
            "the boundary is wound inward, so the volume came out negative"
        );
    }
    Ok(Some(acc.finish(deflection.chord)))
}

// --- exact properties on the exact surfaces ----------------------------------

/// A face whose trim the exact integrator can walk: an analytic surface
/// trimmed to a chart rectangle, or a plane trimmed to a full disc.
///
/// A rectangle or a disc stands on its surface placed as the face is less
/// the placement's scale, which `split` applies to every sample.
#[derive(Clone)]
enum ExactFace {
    /// `[u0, u1] x [v0, v1]` on the (placed) surface.
    ChartRectangle {
        surface: ogeom_geom::SurfaceGeometry,
        rect: (f64, f64, f64, f64),
        sign: f64,
        share: f64,
        split: crate::mass_chart::Split,
    },
    /// A full circular disc on a plane.
    Disc {
        centre: Point,
        e1: Vector,
        e2: Vector,
        normal: Vector,
        radius: f64,
        sign: f64,
        share: f64,
        split: crate::mass_chart::Split,
    },
    /// Any other face, integrated round its chart loops.
    Chart(Box<crate::mass_chart::ChartFace>),
}

impl ExactFace {
    /// Whether this region is part of its face or taken out of it: `1` for
    /// the outer boundary, `-1` for a hole. The volume integral could carry
    /// it in the normal's sign, but the area integral takes a magnitude and
    /// would hand a hole's area back as more face.
    const fn share(&self) -> f64 {
        match self {
            Self::ChartRectangle { share, .. } | Self::Disc { share, .. } => *share,
            Self::Chart(_) => 1.0,
        }
    }

    /// How much of its chart the region covers, for telling a face's outer
    /// boundary from its holes. A wire's place in the face's list does not
    /// say which it is (a ring's annulus arrives inner ring first), and a
    /// hole is inside the boundary it is a hole in, so it covers less.
    fn chart_area(&self) -> f64 {
        match self {
            Self::Disc { radius, .. } => core::f64::consts::PI * radius * radius,
            Self::ChartRectangle { rect, .. } => (rect.1 - rect.0) * (rect.3 - rect.2),
            Self::Chart(_) => 0.0,
        }
    }

    fn take_away(&mut self) {
        match self {
            Self::ChartRectangle { share, .. } | Self::Disc { share, .. } => *share = -1.0,
            Self::Chart(_) => {}
        }
    }
}

/// Mass properties integrated on the exact surfaces, when every face allows.
///
/// The integrands over an analytic surface's chart are trigonometric
/// polynomials, and panels no wider than a quarter turn under the ten-point
/// Gauss rule integrate them to rounding, exact in every sense that
/// matters, with `deflection` reported as zero. The first face that resists
/// (a non-analytic surface, a trim that is not a chart rectangle or a disc)
/// returns `None`, and the caller falls back to the tessellation with its
/// stated chord.
fn exact_volume_properties(
    model: &Model,
    shape: &Shape,
    turning: Turning,
    kept: Option<&VolumeKept>,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Option<MassProperties>> {
    let faces = explore(model, shape, Filter::OfType(ShapeType::Face))?;
    if faces.is_empty() {
        return Ok(None);
    }
    let mut exact = Vec::with_capacity(faces.len());
    // The face each region of `exact` belongs to.
    let mut region_of: Vec<usize> = Vec::with_capacity(faces.len());
    // The faces no closed form speaks for, measured on their own meshes.
    let mut unspoken: Vec<usize> = Vec::new();
    // Where anything is kept, each face is known by its content.
    let contents: Vec<Option<Vec<u8>>> = match kept {
        Some(_) => faces
            .iter()
            .map(|face| ogeom_topo::face_content(model, face))
            .collect(),
        None => vec![None; faces.len()],
    };
    // Each face prepared on its own, and taken in the faces' order. A face
    // with no wires has no edge for the shell's closure to be read off, so
    // the divergence theorem is not told its boundary closes: its mesh is.
    let prepared = ogeom_core::parallel::map_ordered(&faces, |at, face| {
        if model.children_of(face)?.is_empty() {
            return Ok(None);
        }
        let key = contents[at].as_ref().map(|content| {
            let mut key = content.clone();
            key.extend_from_slice(format!("{tol:?}").as_bytes());
            key
        });
        if let (Some(kept), Some(key)) = (kept, &key)
            && let Some(found) = kept.regions(key)
        {
            return Ok(found);
        }
        let found = integrable_face(model, face, tol);
        if let (Some(kept), Some(key), Ok(found)) = (kept, key, &found) {
            kept.keep_regions(key, found.clone());
        }
        found
    });
    for (at, (face, found)) in faces.iter().zip(prepared).enumerate() {
        // A face the closed forms cannot evaluate (a chart point a hair off
        // its surface's domain) is left to its mesh, like one they do not
        // speak at all; the rest keep their closed forms.
        match or_mesh(found, None)? {
            Some(found) => {
                region_of.extend(std::iter::repeat_n(at, found.len()));
                exact.extend(found);
            }
            None => {
                ogeom_core::diag!(
                    Channel::Mass,
                    "MASS face {} is not exactly integrable",
                    face.node().index()
                );
                unspoken.push(at);
            }
        }
    }
    // With no closed form anywhere there is nothing to keep: the mesh
    // measures the whole.
    if exact.is_empty() {
        return Ok(None);
    }
    // And the faces must agree with each other about which way is out. A
    // boundary that cannot be walked to ask (a pcurve whose domain falls
    // short of its edge's range) is left to the mesh.
    let Some(flags) = or_mesh(flags_agree(model, shape, tol).map(Some), None)? else {
        return Ok(None);
    };
    if !flags.agree {
        return Ok(None);
    }
    // The divergence theorem needs a closed boundary; topology says whether
    // it has one. A shape with no shell at all (a bare face) has nothing
    // to close, and falls back to the mesh path, which refuses it properly.
    let shells = explore_unique(model, shape, ShapeType::Shell)?;
    if shells.is_empty() {
        return Ok(None);
    }
    for shell in shells {
        if !crate::build::is_shell_closed(model, &shell)? {
            ogeom_bail!(
                Construction,
                "the boundary is not closed, so it encloses no volume to measure"
            );
        }
    }
    // Each set of faces the walks tied together is asked of the solid
    // itself, a face of it probed off both its sides, and every face the
    // answer finds facing in is turned over: a face turned against its
    // neighbours, or a whole shell turned inside out. A set no face of
    // which the probe can settle is left to the mesh, and so is any face
    // facing in that `turning` does not turn.
    let mut turned: ogeom_core::FastSet<Occurrence> = ogeom_core::FastSet::default();
    let mut by_volumes: Option<Vec<SolidShells>> = None;
    if !flags.sets.is_empty() {
        // A band whose region its edges' senses chose between the two its
        // rims bound (a torus's, see `mass_chart`) stands in the walks as
        // that region; the probe reads the solid as point classification
        // does, which need not pair the rims the same way. Turning such a
        // solid's faces on the probe's word could turn the band's set, or
        // its neighbours', against what the band's region needs, and is
        // left to the mesh.
        if exact
            .iter()
            .any(|face| matches!(face, ExactFace::Chart(chart) if chart.sensed()))
        {
            return Ok(None);
        }
        if turning == Turning::WholeShells
            && flags.sets.iter().flatten().any(|(_, against)| *against)
        {
            return Ok(None);
        }
        let inward = match sets_facing_in(model, shape, &flags.sets, tol)? {
            Some(inward) => inward,
            None => {
                // No face of some set settles it: the sets are turned by
                // their closed-form volumes below, where each is a whole
                // shell of a solid, or else left to the mesh.
                let Some(shells) = shells_as_sets(model, shape, &flags.sets)? else {
                    return Ok(None);
                };
                by_volumes = Some(shells);
                Vec::new()
            }
        };
        let shells = match turning {
            Turning::Probed => Vec::new(),
            Turning::WholeShells => shells_of_several(model, shape)?,
        };
        for (set, inward) in flags.sets.iter().zip(inward) {
            let facing_in: ogeom_core::FastSet<Occurrence> = set
                .iter()
                .filter(|(_, against)| *against != inward)
                .map(|(f, _)| (f.node(), f.location().clone()))
                .collect();
            if turning == Turning::WholeShells
                && !facing_in.is_empty()
                && !shells.contains(&facing_in)
            {
                return Ok(None);
            }
            turned.extend(facing_in);
        }
    }
    // A face no closed form speaks for is drawn as its flag says, and one
    // the probe finds facing in has no walk of its own to say how its
    // drawing stands against its neighbours': the whole-shape mesh, which
    // mends the turns within each piece, measures it instead.
    if unspoken
        .iter()
        .any(|&at| turned.contains(&(faces[at].node(), faces[at].location().clone())))
    {
        return Ok(None);
    }
    let reference = reference_point(&exact, tol)?;
    // Where integrals are kept, each region is known by its face's content,
    // its place among the face's regions, and the reference.
    let keys: Vec<Option<Vec<u8>>> = match kept {
        Some(_) => {
            let mut place = 0_u64;
            region_of
                .iter()
                .enumerate()
                .map(|(i, &at)| {
                    place = if i > 0 && region_of[i - 1] == at {
                        place + 1
                    } else {
                        0
                    };
                    contents[at].as_ref().map(|content| {
                        let mut key = content.clone();
                        key.extend_from_slice(&place.to_le_bytes());
                        for x in [reference.x, reference.y, reference.z] {
                            key.extend_from_slice(&x.to_bits().to_le_bytes());
                        }
                        key
                    })
                })
                .collect()
        }
        None => vec![None; exact.len()],
    };
    let held = |i: usize| {
        let key = keys[i].as_ref()?;
        kept?.integral(key)
    };
    // Each face's moments are summed on their own, and added in the faces'
    // order.
    let summed = ogeom_core::parallel::map_ordered(&exact, |i, face| {
        if let Some(found) = held(i) {
            return Ok(found);
        }
        let found = integrate_face(
            face,
            crate::mass_chart::Measure::Volume,
            reference,
            tol,
            Moments::zero,
            |sums, arm, n_da, share| sums.add_flux(arm, n_da * share),
            Moments::add,
        );
        if let (Ok(found), Some(kept), Some(key)) = (&found, kept, &keys[i]) {
            kept.keep_integral(key.clone(), found.clone());
        }
        found
    });
    // A region whose integral does not settle (a sliver its rim meets
    // tangentially, whose panels never agree) leaves its face to the face's
    // own mesh: the flux through a closed boundary is the sum of each
    // face's, whatever measures it. Every other face keeps its closed form.
    let mut settled: Vec<Option<Moments>> = Vec::with_capacity(exact.len());
    for found in summed {
        settled.push(or_mesh(found, None)?);
    }
    let mut meshed: Vec<usize> = (0..exact.len())
        .filter(|&i| settled[i].is_none())
        .map(|i| region_of[i])
        .chain(unspoken)
        .collect();
    meshed.sort_unstable();
    meshed.dedup();
    if let Some(solids) = by_volumes {
        // Every face of the sets in closed form, or the volumes that turn
        // them are not known.
        if !meshed.is_empty() {
            return Ok(None);
        }
        let Some(facing_in) = shells_turned_by_volume(
            model,
            &faces,
            &region_of,
            &settled,
            &flags.sets,
            &solids,
            tol,
        )?
        else {
            return Ok(None);
        };
        turned.extend(facing_in);
    }
    let sign: Vec<f64> = region_of
        .iter()
        .map(|&at| {
            let face = &faces[at];
            if turned.contains(&(face.node(), face.location().clone())) {
                -1.0
            } else {
                1.0
            }
        })
        .collect();
    let mut total = Moments::zero();
    for (i, found) in settled.iter().enumerate() {
        if let Some(sums) = found
            && !meshed.contains(&region_of[i])
        {
            total.add_signed(sums, sign[i]);
        }
    }
    for &at in &meshed {
        // A face's mesh stands off its surface by up to the chord all over,
        // and the flux through it off by the chord over its area; the faces
        // round it are exact, so it alone is drawn a tenth as coarse.
        let finer = Deflection {
            chord: deflection.chord * MESHED_FACE_CHORD,
            ..deflection
        };
        // The face's own mesh, ending on its own edges' chords. The
        // whole-shape mesh welds and seals across openings narrower than
        // its chord, and asked of one face it closes a sliver thinner than
        // that across its rims. A face that draws nothing alone leaves the
        // whole shape to the mesh. A kept mesh answers as a fresh one.
        let drawn = match kept {
            Some(kept) => {
                ogeom_mesh::triangulate_face_kept(model, &faces[at], finer, kept.meshes(), tol)
            }
            None => ogeom_mesh::triangulate_face(model, &faces[at], finer, tol),
        };
        let Some(mesh) = or_mesh(drawn.map(Some), None)? else {
            return Ok(None);
        };
        // The same fluxes the closed forms sum, over the face's triangles.
        // A cone from the reference to each triangle would give the same
        // volume but not the same moments: a face's share of the first and
        // second moments depends on which fields are integrated, and only
        // the whole closed boundary's sum does not.
        let mut sums = Moments::zero();
        for triangle in &mesh.triangles {
            let [a, b, c] = triangle.map(|i| mesh.positions[i as usize]);
            sums.add_triangle_flux(a, b, c, reference);
        }
        rim_slivers(model, &faces[at], &mesh, tol, &mut |a, b, c| {
            sums.add_triangle_flux(a, b, c, reference);
        })?;
        let face = &faces[at];
        let face_sign = if turned.contains(&(face.node(), face.location().clone())) {
            -1.0
        } else {
            1.0
        };
        total.add_signed(&sums, face_sign);
    }
    let Moments {
        mass,
        first,
        second,
    } = total;
    if mass < 0.0 {
        ogeom_bail!(
            Construction,
            "the boundary is wound inward, so the volume came out negative"
        );
    }
    let acc = Accumulator {
        reference: Some(reference),
        mass,
        first,
        second,
    };
    Ok(Some(acc.finish(if meshed.is_empty() {
        0.0
    } else {
        deflection.chord
    })))
}

/// Surface area and its distribution, on the exact surfaces.
fn exact_surface_properties(
    model: &Model,
    shape: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<MassProperties>> {
    let faces = explore(model, shape, Filter::OfType(ShapeType::Face))?;
    if faces.is_empty() {
        return Ok(None);
    }
    let mut exact = Vec::with_capacity(faces.len());
    let prepared =
        ogeom_core::parallel::map_ordered(&faces, |_, face| integrable_face(model, face, tol));
    for found in prepared {
        match or_mesh(found, None)? {
            Some(found) => exact.extend(found),
            None => return Ok(None),
        }
    }
    let reference = reference_point(&exact, tol)?;
    let mut total = Moments::zero();
    for face in &exact {
        let found = integrate_face(
            face,
            crate::mass_chart::Measure::Area,
            reference,
            tol,
            Moments::zero,
            |sums, q, n_da, share| {
                let da = n_da.magnitude() * share;
                sums.mass += da;
                sums.first += q * da;
                for (i, qi) in [q.x, q.y, q.z].iter().enumerate() {
                    for (j, qj) in [q.x, q.y, q.z].iter().enumerate() {
                        sums.second.rows[i][j] += qi * qj * da;
                    }
                }
            },
            Moments::add,
        );
        match or_mesh(found, None)? {
            Some(sums) => total.add(&sums),
            None => return Ok(None),
        }
    }
    let Moments {
        mass,
        first,
        second,
    } = total;
    let acc = Accumulator {
        reference: Some(reference),
        mass,
        first,
        second,
    };
    Ok(Some(acc.finish(0.0)))
}

/// A measure and its first and second moments about the reference, summed
/// over one face's samples or over the faces.
#[derive(Clone)]
struct Moments {
    mass: f64,
    first: Vector,
    second: Matrix3,
}

impl Moments {
    const fn zero() -> Self {
        Self {
            mass: 0.0,
            first: Vector::ZERO,
            second: Matrix3::ZERO,
        }
    }

    fn add(&mut self, other: &Self) {
        self.add_signed(other, 1.0);
    }

    /// Add one sample of the volume's boundary integral: the point `q`
    /// about the reference and the outward `n dA` there. The divergence
    /// theorem turns each volume integral into the flux of a field whose
    /// divergence is its integrand: `q / 3` for the volume, `q_i q / 4`
    /// for the first moment and `q_i q_j q / 5` for the second, the
    /// divergence of `q` being three.
    ///
    /// Each field is the point's moment times `q . n`, so a face's share is
    /// that of the cone from the reference to it, and no larger: a face
    /// standing edge on to the reference adds nothing however far off it
    /// lies. The faces' shares of a long thin solid then stay the size of
    /// the solid's own moments, where fields along the axes, `q_i^2 / 2`
    /// along `i`, load each end face of a solid `L` long with `L^3` that
    /// cancels between its ends, and their rounding with it.
    fn add_flux(&mut self, q: Vector, n_da: Vector) {
        let flux = q.dot(n_da);
        self.mass += flux / 3.0;
        self.first += q * (flux / 4.0);
        let d = [q.x, q.y, q.z];
        let fifth = flux / 5.0;
        for i in 0..3 {
            for j in i..3 {
                let term = d[i] * d[j] * fifth;
                self.second.rows[i][j] += term;
                if i != j {
                    self.second.rows[j][i] += term;
                }
            }
        }
    }

    /// The fluxes of [`Moments::add_flux`] through the flat triangle `abc`,
    /// wound outward. The fields are cubic in the point, and the rule
    /// (corners, side midpoints and centroid, weighted 3, 8 and 27 over
    /// 60) is exact for cubics on a triangle.
    fn add_triangle_flux(&mut self, a: Point, b: Point, c: Point, reference: Point) {
        let n_da = (b - a).cross(c - a) / 2.0;
        let (a, b, c) = (a - reference, b - reference, c - reference);
        let centroid = (a + b + c) / 3.0;
        for (q, weight) in [
            (a, 3.0),
            (b, 3.0),
            (c, 3.0),
            ((a + b) / 2.0, 8.0),
            ((b + c) / 2.0, 8.0),
            ((c + a) / 2.0, 8.0),
            (centroid, 27.0),
        ] {
            self.add_flux(q, n_da * (weight / 60.0));
        }
    }

    /// Add `other` times `sign`: `-1` for a face turned over.
    fn add_signed(&mut self, other: &Self, sign: f64) {
        self.mass += other.mass * sign;
        self.first += other.first * sign;
        self.second = add(self.second, scale_matrix(other.second, sign));
    }
}

/// An exact path's answer, or `fallback` where the closed forms could not
/// evaluate (a chart point a hair off its surface's domain): the mesh then
/// answers, for volumes and areas alike. A cancelled watch and a broken
/// model are errors whichever path meets them.
fn or_mesh<T>(result: OgeomResult<T>, fallback: T) -> OgeomResult<T> {
    match result {
        Ok(value) => Ok(value),
        Err(e @ (ogeom_core::OgeomError::Cancelled | ogeom_core::OgeomError::Dangling(_))) => {
            Err(e)
        }
        Err(_) => Ok(fallback),
    }
}

/// The slivers between a face's mesh and its edges, each triangle handed
/// to `sliver` wound as the face's own triangles are.
///
/// A face measured on its own mesh ends on its boundary's chords, and its
/// neighbours, measured in closed form, end on the edges themselves: the
/// flux through the strip between each chord and its arc belongs to the
/// face and is not in its triangles. Each chord along an edge is closed
/// against its arc by a fan from its start, the arc drawn fine enough
/// that what is left between them is below the confusion distance.
fn rim_slivers(
    model: &Model,
    face: &Shape,
    mesh: &ogeom_topo::Triangulation,
    tol: Tolerances,
    sliver: &mut dyn FnMut(Point, Point, Point),
) -> OgeomResult<()> {
    let bits = |p: Point| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
    let mut sides: ogeom_core::FastSet<([u64; 3], [u64; 3])> = ogeom_core::FastSet::default();
    for t in &mesh.triangles {
        for k in 0..3 {
            let (a, b) = (
                mesh.positions[t[k] as usize],
                mesh.positions[t[(k + 1) % 3] as usize],
            );
            sides.insert((bits(a), bits(b)));
        }
    }
    let mut curves = Vec::new();
    for edge in explore_unique(model, face, ShapeType::Edge)? {
        let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            continue;
        };
        if data.degenerate {
            continue;
        }
        let Some(EdgeRepr::Curve3d { curve, .. }) = data.curve3d() else {
            continue;
        };
        let Some(geometry) = model.geometry().curve(*curve) else {
            continue;
        };
        let placement = edge.transform(model.datums())?;
        // A chord ends on its edge's vertices, which may stand off the
        // curve by as much as the edge's tolerance says.
        let near = (data.tolerance.get() * 2.0).max(tol.confusion() * 10.0);
        curves.push((geometry.clone().transformed(&placement, tol)?, near));
    }
    let mut corners = Vec::new();
    for vertex in explore_unique(model, face, ShapeType::Vertex)? {
        if let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex()) {
            corners.push(vertex.transform(model.datums())?.apply(data.point));
        }
    }
    for t in &mesh.triangles {
        for k in 0..3 {
            let (a, b) = (
                mesh.positions[t[k] as usize],
                mesh.positions[t[(k + 1) % 3] as usize],
            );
            // A side whose twin runs the other way is inside the face, or on
            // a seam it meets itself across.
            if a.distance(b) <= tol.confusion() || sides.contains(&(bits(b), bits(a))) {
                continue;
            }
            // Where a rim meets another tangentially, both ends can lie on
            // two curves: the arc is the one hugging the chord.
            let Some(arc) = curves
                .iter()
                .filter_map(|(curve, near)| arc_of(curve, a, b, *near, tol))
                .min_by(|x, y| x.0.total_cmp(&y.0))
                .map(|(_, arc)| arc)
                .or_else(|| round_a_corner(&curves, &corners, a, b, tol))
            else {
                continue;
            };
            for pair in arc.windows(2) {
                sliver(a, pair[0], pair[1]);
            }
        }
    }
    Ok(())
}

/// The points of `curve` from `a` to `b`, both of which lie on it, drawn
/// so finely that no stretch between them stands off its chord by more
/// than the confusion distance, with how far the arc's middle stands off
/// the chord's; `None` where `a` or `b` is off it, or the arc between
/// them strays further from the chord than the chord is long.
fn arc_of(
    curve: &ogeom_geom::Curve,
    a: Point,
    b: Point,
    near: f64,
    tol: Tolerances,
) -> Option<(f64, Vec<Point>)> {
    use ogeom_geom::Curve3d as _;
    let at = |p: Point| {
        crate::project_on_curve(curve, p, 64, tol)
            .ok()
            .filter(|found| found.distance <= near)
            .map(|found| found.parameter)
    };
    let (ta, tb) = (at(a)?, at(b)?);
    // Of the two ways round a closed curve, the one whose middle is
    // nearer the chord's. The way past either end of a closed curve runs
    // on from the other, which a curve that does not repeat is read at.
    let mut tb = tb;
    let closed = curve.is_closed(tol);
    let (lo, hi) = curve.domain();
    let period = hi - lo;
    let point_at = |t: f64| {
        let t = if closed && period > 0.0 && !curve.is_periodic() {
            lo + (t - lo).rem_euclid(period)
        } else {
            t
        };
        curve.point_at(t, tol)
    };
    if closed {
        let middle = a.midpoint(b);
        let other = if tb > ta { tb - period } else { tb + period };
        let off =
            |t: f64| point_at(f64::midpoint(ta, t)).map_or(f64::INFINITY, |p| p.distance(middle));
        if off(other) < off(tb) {
            tb = other;
        }
    }
    let sag = point_at(f64::midpoint(ta, tb))
        .ok()?
        .distance(a.midpoint(b));
    if sag > a.distance(b) {
        return None;
    }
    // A chord's sag falls as the square of its share of the arc.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let pieces = ((sag / tol.confusion()).sqrt().ceil() as usize).clamp(1, MAX_RIM_PIECES);
    let mut points = Vec::with_capacity(pieces + 1);
    points.push(a);
    for k in 1..pieces {
        #[allow(clippy::cast_precision_loss)]
        let f = k as f64 / pieces as f64;
        points.push(point_at(ta + (tb - ta) * f).ok()?);
    }
    points.push(b);
    Some((sag, points))
}

/// The face's boundary from `a` on one curve round a corner to `b` on
/// another: a chord the mesh drew across the corner where the two meet,
/// as it may at the tip of a sliver whose sides meet tangentially.
fn round_a_corner(
    curves: &[(ogeom_geom::Curve, f64)],
    corners: &[Point],
    a: Point,
    b: Point,
    tol: Tolerances,
) -> Option<Vec<Point>> {
    for (first, near_first) in curves {
        for (second, near_second) in curves {
            for &corner in corners {
                let Some((_, to)) = arc_of(first, a, corner, *near_first, tol) else {
                    continue;
                };
                let Some((_, on)) = arc_of(second, corner, b, *near_second, tol) else {
                    continue;
                };
                return Some(to.into_iter().chain(on.into_iter().skip(1)).collect());
            }
        }
    }
    None
}

/// The share of the caller's chord a face measured on its own mesh, among
/// faces measured exactly, is drawn to.
const MESHED_FACE_CHORD: f64 = 0.1;

/// How many pieces [`arc_of`] draws one chord's arc in at most.
const MAX_RIM_PIECES: usize = 4096;

/// Somewhere on the shape to measure moments from.
fn reference_point(faces: &[ExactFace], tol: Tolerances) -> OgeomResult<Point> {
    use ogeom_geom::Surface as _;
    match &faces[0] {
        ExactFace::ChartRectangle {
            surface,
            rect,
            split,
            ..
        } => Ok(split.point(surface.point_at(rect.0, rect.2, tol)?)),
        ExactFace::Disc { centre, split, .. } => Ok(split.point(*centre)),
        ExactFace::Chart(chart) => chart.anchor(tol),
    }
}

/// Sum every quadrature sample of a face into an accumulator from `fresh`;
/// `None` where the face's rule did not settle on what `measure` sums.
///
/// `contribute` receives the world point less `reference`, the
/// outward-signed `n dA` already weighted, and the region's share; summing
/// those contributions *is* the integral.
fn integrate_face<A: Clone>(
    face: &ExactFace,
    measure: crate::mass_chart::Measure,
    reference: Point,
    tol: Tolerances,
    fresh: impl Fn() -> A,
    contribute: impl Fn(&mut A, Vector, Vector, f64),
    merge: impl Fn(&mut A, &A),
) -> OgeomResult<Option<A>> {
    let share = face.share();
    use ogeom_geom::Surface as _;
    const QUARTER: f64 = core::f64::consts::FRAC_PI_2;
    let mut sums = fresh();
    match face {
        ExactFace::Chart(chart) => {
            Ok(chart.integrate(measure, reference, tol, fresh, contribute, merge))
        }
        ExactFace::ChartRectangle {
            surface,
            rect,
            sign,
            split,
            ..
        } => {
            let (u0, u1, v0, v1) = *rect;
            // Panels no wider than a quarter turn along a parameter that may
            // be an angle, and a spline's also cut at its knots. A length
            // parameter (a plane's, a drum's, cone's or extrusion's height)
            // carries a polynomial integrand the rule takes in one panel
            // however long it runs.
            let (angular_u, angular_v) = match surface {
                ogeom_geom::SurfaceGeometry::Plane(_) => (false, false),
                ogeom_geom::SurfaceGeometry::Cylinder(_)
                | ogeom_geom::SurfaceGeometry::Cone(_)
                | ogeom_geom::SurfaceGeometry::Extrusion(_) => (true, false),
                _ => (true, true),
            };
            // A chart that closes repeats its knot lines every period, and a
            // rectangle across the join meets the copies.
            let (u_period, v_period) = ogeom_mesh::chart_periods(surface, tol);
            let breaks = |lo: f64,
                          hi: f64,
                          angular: bool,
                          knots: Option<&ogeom_math::KnotVector>,
                          period: Option<f64>|
             -> OgeomResult<Vec<f64>> {
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let panels = if angular {
                    ((hi - lo) / QUARTER).ceil().clamp(1.0, 64.0) as usize
                } else {
                    1
                };
                #[allow(clippy::cast_precision_loss)]
                let mut out: Vec<f64> = (0..=panels)
                    .map(|i| lo + (hi - lo) * i as f64 / panels as f64)
                    .collect();
                if let Some(knots) = knots {
                    let lines: Vec<f64> = knots.distinct().into_iter().map(|(k, _)| k).collect();
                    out.extend(crate::mass_chart::lines_between(
                        &lines,
                        period.unwrap_or(0.0),
                        lo,
                        hi,
                    )?);
                    out.sort_by(f64::total_cmp);
                    out.dedup_by(|a, b| (*a - *b).abs() <= 1e-14);
                }
                Ok(out)
            };
            // A swept curve's knots stand across its sweep: in `u` for an
            // extrusion, in `v` for a revolution.
            fn curve_knots(curve: &ogeom_geom::Curve) -> Option<&ogeom_math::KnotVector> {
                match curve {
                    ogeom_geom::Curve::BSpline(b) => Some(b.knots()),
                    ogeom_geom::Curve::Trimmed(t) => curve_knots(t.basis()),
                    _ => None,
                }
            }
            let (u_knots, v_knots) = match surface {
                ogeom_geom::SurfaceGeometry::BSpline(b) => (Some(b.u_knots()), Some(b.v_knots())),
                ogeom_geom::SurfaceGeometry::Extrusion(e) => (curve_knots(e.curve()), None),
                ogeom_geom::SurfaceGeometry::Revolution(r) => (None, curve_knots(r.curve())),
                _ => (None, None),
            };
            let (u_breaks, v_breaks) = (
                breaks(u0, u1, angular_u, u_knots, u_period)?,
                breaks(v0, v1, angular_v, v_knots, v_period)?,
            );
            // Sampled with the surface moved to its point at the
            // rectangle's corner, or a swept curve to its own point there,
            // as a chart face is (see `mass_chart::about_point`): far from
            // the origin the points and the derivatives keep the face's
            // own precision.
            let corner = surface.point_at(u0, v0, tol)?;
            let origin = crate::mass_chart::about_point(
                surface,
                corner,
                ogeom_math::Point2::new(u0, v0),
                tol,
            )
            .to_vector();
            let moved = surface
                .clone()
                .transformed(&ogeom_math::Transform::translation(-origin), tol)?;
            let local = split.unpoint(reference) - origin;
            // A plane is sampled at offsets from the corner: a parameter
            // far out in its chart would round each sample by `eps` times
            // its size, which the second moments across the face read.
            let flat = if matches!(moved, ogeom_geom::SurfaceGeometry::Plane(_)) {
                Some(moved.point_d1_at(u0, v0, tol)?)
            } else {
                None
            };
            let (from_u, from_v) = if flat.is_some() { (u0, v0) } else { (0.0, 0.0) };
            let mut failure = None;
            for uw in u_breaks.windows(2) {
                let (ua, ub) = (uw[0] - from_u, uw[1] - from_u);
                for vw in v_breaks.windows(2) {
                    let (va, vb) = (vw[0] - from_v, vw[1] - from_v);
                    // Nested Gauss with the callback fed directly: the outer
                    // integrand returns 0 and the samples carry the payload,
                    // with the weights recovered from unit integrands.
                    gauss2(ua, ub, va, vb, &mut |u, v, weight| {
                        if failure.is_some() {
                            return;
                        }
                        let sample = (|| -> OgeomResult<()> {
                            let (p, du, dv) = match flat {
                                Some((p, du, dv)) => (p + du * u + dv * v, du, dv),
                                None => moved.point_d1_at(u, v, tol)?,
                            };
                            let n_da = du.cross(dv) * (sign * weight);
                            contribute(&mut sums, split.arm(p, local), split.area(n_da), share);
                            Ok(())
                        })();
                        if let Err(e) = sample {
                            failure = Some(e);
                        }
                    });
                }
            }
            match failure {
                Some(e) => Err(e),
                None => Ok(Some(sums)),
            }
        }
        ExactFace::Disc {
            centre,
            e1,
            e2,
            normal,
            radius,
            sign,
            split,
            ..
        } => {
            let failure: Option<ogeom_core::OgeomError> = None;
            let turns = 4;
            // About the centre, as a rectangle is about its corner.
            let local = split.unpoint(reference) - centre.to_vector();
            for k in 0..turns {
                #[allow(clippy::cast_precision_loss)]
                let (ta, tb) = (
                    core::f64::consts::TAU * k as f64 / turns as f64,
                    core::f64::consts::TAU * (k + 1) as f64 / turns as f64,
                );
                gauss2(0.0, *radius, ta, tb, &mut |rho, theta, weight| {
                    if failure.is_some() {
                        return;
                    }
                    let p = Point::ORIGIN + (*e1 * theta.cos() + *e2 * theta.sin()) * rho;
                    let n_da = *normal * (sign * rho * weight);
                    contribute(&mut sums, split.arm(p, local), split.area(n_da), share);
                });
            }
            match failure {
                Some(e) => Err(e),
                None => Ok(Some(sums)),
            }
        }
    }
}

/// A tensor-product ten-by-ten Gauss rule over `[a,b] x [c,d]`, feeding each
/// sample and its weight to the callback.
fn gauss2(a: f64, b: f64, c: f64, d: f64, f: &mut dyn FnMut(f64, f64, f64)) {
    let us = ogeom_math::gauss_legendre_rule(a, b);
    let vs = ogeom_math::gauss_legendre_rule(c, d);
    for &(u, wu) in &us {
        for &(v, wv) in &vs {
            f(u, v, wu * wv);
        }
    }
}

/// A face's regions in closed form where its surface and trim allow, and
/// otherwise its chart loops for integrating round; `None` where neither
/// can be had.
fn integrable_face(
    model: &Model,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<ExactFace>>> {
    crate::mass_chart::remembering_fits(|| {
        // A chart rectangle or disc takes its region from the pcurves
        // alone, so a face with a pcurve that may stand off its edge's
        // curve goes round its chart loops, which close the strip between
        // them or leave the face to the mesh.
        if !crate::mass_chart::runs_wide_of_an_edge(model, face, tol)?
            && let Some(found) = exact_face(model, face, tol)?
        {
            return Ok(Some(found));
        }
        Ok(crate::mass_chart::chart_face(model, face, tol)
            .map(|chart| vec![ExactFace::Chart(Box::new(chart))]))
    })
}

/// The exact-integrable regions of one face, or `None` where there are
/// none.
///
/// One region per wire, and the integral is their sum: a face's outer
/// boundary carries its own sign and every inner one the opposite, which
/// is what a hole *is* under the divergence theorem. So a plate with a
/// bore in it is a rectangle less a disc, and a tube's end face a disc
/// less a disc, neither of which needs meshing.
fn exact_face(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Option<Vec<ExactFace>>> {
    let Some(node) = model.node(face) else {
        return Ok(None);
    };
    let NodeData::Face(data) = node.data() else {
        return Ok(None);
    };
    let Some(stored) = model.geometry().surface(data.surface) else {
        return Ok(None);
    };
    let Some(surface) = integrated_as(model, face, stored, tol)? else {
        return Ok(None);
    };
    let surface = surface.as_ref();
    let analytic = matches!(
        surface,
        ogeom_geom::SurfaceGeometry::Plane(_)
            | ogeom_geom::SurfaceGeometry::Cylinder(_)
            | ogeom_geom::SurfaceGeometry::Cone(_)
            | ogeom_geom::SurfaceGeometry::Sphere(_)
            | ogeom_geom::SurfaceGeometry::Torus(_)
            // A spline trimmed by its chart's own borders: a rectangle,
            // integrated knot span by knot span, where each span is one
            // polynomial piece the Gauss rule takes exactly.
            | ogeom_geom::SurfaceGeometry::BSpline(_)
            | ogeom_geom::SurfaceGeometry::Extrusion(_)
            | ogeom_geom::SurfaceGeometry::Revolution(_)
    );
    if !analytic {
        return Ok(None);
    }
    // The chart rectangle comes from the pcurves, whose windows are the
    // unplaced surface's: a rigid placement keeps them, and the scale is
    // applied to the samples. A reflecting placement turns the placed
    // chart's normal against the face's.
    let Some(split) = crate::mass_chart::Split::of(&face.transform(model.datums())?) else {
        return Ok(None);
    };
    let placed = surface.clone().transformed(split.rigid(), tol)?;
    let sign = split.handedness()
        * if face.orientation() == ogeom_topo::Orientation::Reversed {
            -1.0
        } else {
            1.0
        };

    let wires = model.ordered_children_of(face)?;
    // A face with no wires covers its surface's whole domain, as the mesh
    // draws it: the domain rectangle where the domain is bounded, and
    // nothing to integrate where it is not.
    if wires.is_empty() {
        use ogeom_geom::Surface as _;
        let ((u0, u1), (v0, v1)) = stored.domain();
        if ![u0, u1, v0, v1].iter().all(|x| x.is_finite()) {
            return Ok(None);
        }
        return Ok(Some(vec![ExactFace::ChartRectangle {
            surface: placed,
            rect: (u0, u1, v0, v1),
            sign,
            share: 1.0,
            split,
        }]));
    }
    // One region per wire, and the integral is their sum: a face's outer
    // boundary carries its own sign and every inner one the opposite, which
    // is what a hole *is* under the divergence theorem. So a plate with a
    // bore is a rectangle less a disc, and a tube's end face a disc less a
    // disc. Which wire is the boundary and which the holes is settled by
    // the chart each covers: a hole is inside the boundary it is a hole in,
    // so it covers less.
    let mut regions = Vec::with_capacity(wires.len());
    for wire in &wires {
        let Some(region) = exact_wire(model, data, &placed, split, wire, sign, 1.0, tol)? else {
            return Ok(None);
        };
        regions.push(region);
    }
    let Some(outer) = (0..regions.len()).max_by(|a, b| {
        regions[*a]
            .chart_area()
            .total_cmp(&regions[*b].chart_area())
    }) else {
        return Ok(None);
    };
    for (index, region) in regions.iter_mut().enumerate() {
        if index != outer {
            region.take_away();
        }
    }
    Ok(Some(regions))
}

/// The surface a face's region is integrated on: its own, or, where that is
/// a trim, the surface trimmed, the same at every parameter of the window;
/// and where it is an offset, the analytic surface the offset is at every
/// parameter of the face ([`crate::offset_spelling_on_face`]), or `None`
/// where there is none.
fn integrated_as<'a>(
    model: &Model,
    face: &Shape,
    surface: &'a ogeom_geom::SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Option<std::borrow::Cow<'a, ogeom_geom::SurfaceGeometry>>> {
    use std::borrow::Cow;
    Ok(match surface {
        ogeom_geom::SurfaceGeometry::Trimmed(t) => integrated_as(model, face, t.basis(), tol)?,
        // Spelled over its window, or, on a cone whose window spans its
        // apex, over the face's charts on the surface as stored.
        ogeom_geom::SurfaceGeometry::Offset(o) => {
            let spelled = match o.analytic(tol)? {
                Some(spelled) => Some(spelled),
                None if on_a_cone(o.basis()) => {
                    let unplaced = face.located(ogeom_topo::Location::identity());
                    crate::offset_spelling_on_face(model, &unplaced, o, tol)?
                }
                None => None,
            };
            match spelled {
                Some(spelled) => integrated_as(model, face, &spelled, tol)?
                    .map(|found| Cow::Owned(found.into_owned())),
                None => None,
            }
        }
        other => Some(Cow::Borrowed(other)),
    })
}

/// Whether a surface is a cone under trims and offsets.
fn on_a_cone(surface: &ogeom_geom::SurfaceGeometry) -> bool {
    match surface {
        ogeom_geom::SurfaceGeometry::Cone(_) => true,
        ogeom_geom::SurfaceGeometry::Trimmed(t) => on_a_cone(t.basis()),
        ogeom_geom::SurfaceGeometry::Offset(o) => on_a_cone(o.basis()),
        _ => false,
    }
}

/// An edge or face occurrence: its node at its placement.
type Occurrence = (ogeom_topo::TShapeId, ogeom_topo::Location);

/// Edge curves placed once for [`flags_agree`], with their ranges, by edge
/// occurrence: each is read at several stations of each face it bounds.
type PlacedCurves = ogeom_core::FastMap<Occurrence, (ogeom_geom::Curve, (f64, f64))>;

/// Whether the faces agree with each other about which way is out.
///
/// The flag on a face is the only thing that says which side of its surface
/// the material is on; no winding in this kernel says it, and the wires
/// are wound however their builder wound them. But the flags can be asked
/// *about each other*: an edge between two faces is walked by one of them
/// with the material on its left and by the other with the material on its
/// left too, so the two walks run opposite ways along it. Each face's walk
/// is its outward normal crossed into the direction the material lies from
/// the edge, and both of those are had for the asking: the normal from the
/// flag, the material's direction from the chart, since a face's region
/// lies around the middle of the boundary that encloses it.
///
/// A face whose flag points into the solid (a bore wall turned over, a
/// lid sewn to walls it was not built with) walks its edges the same way
/// as its neighbours. Taken at its word, the closed-form integral would
/// count its share of the volume backwards. So two faces that walk an edge
/// the same way are tied as turned against each other, and the set they
/// fall into is listed for the caller to ask which way each face of it
/// faces. A loop of ties whose turns do not cancel cannot be one boundary
/// however its faces are turned, and is reported as disagreeing.
///
/// The comparison ties faces into sets, and says nothing about one set
/// against another: a face the walks cannot be read on (a trim that is no
/// closed loop, a station whose material lies along its edge) is a set of
/// its own, and so is each closed shell. A station where the surface has
/// no normal (a ball's pole, a cone's apex) says nothing either way, and
/// the face is read at its other stations. A face with a
/// wire winding its chart that its loops cannot read (see
/// [`FaceWalk::Wound`]) is reported as disagreeing. Turning a whole
/// set over turns its share of the volume over without any edge noticing,
/// so where there is more than one set, or a set holds faces turned
/// against each other, [`Flags::sets`] lists the faces of each, for the
/// caller to ask which way the set faces. A single set agreeing throughout
/// and turned over as a whole is the whole boundary wound inward, and the
/// volume's sign says so.
///
/// An edge occurrence is its node at its placement: the top and bottom of
/// a prism are one edge moved, and each is compared only with the faces
/// that meet it where it stands.
pub(crate) fn flags_agree(model: &Model, shape: &Shape, tol: Tolerances) -> OgeomResult<Flags> {
    // Moving the whole shape moves every face with it and changes nothing
    // about whether they agree.
    let unplaced = shape.located(ogeom_topo::Location::default());
    let faces = explore(model, &unplaced, Filter::OfType(ShapeType::Face))?;
    let mut walks: ogeom_core::FastMap<Occurrence, Vec<(bool, usize, bool)>> =
        ogeom_core::FastMap::default();
    // Each face walked on its own, with the edge curves it places, and
    // taken in the faces' order.
    let walked = ogeom_core::parallel::map_ordered(&faces, |_, face| {
        let mut curves: PlacedCurves = ogeom_core::FastMap::default();
        face_walks(model, face, &mut curves, tol)
    });
    for (index, (face, found)) in faces.iter().zip(walked).enumerate() {
        match found? {
            FaceWalk::Read(found) => {
                for (edge, ahead, outer) in found {
                    walks.entry(edge).or_default().push((ahead, index, outer));
                }
            }
            FaceWalk::Unread => {
                ogeom_core::diag!(
                    Channel::Mass,
                    "MASS face {:?} cannot be walked",
                    face.node()
                );
            }
            FaceWalk::Wound => {
                ogeom_core::diag!(
                    Channel::Mass,
                    "MASS face {:?} has a wire winding its chart",
                    face.node()
                );
                return Ok(Flags {
                    agree: false,
                    sets: Vec::new(),
                });
            }
        }
    }
    ogeom_core::diag!(
        Channel::Mass,
        "MASS flags_agree walked {} edges",
        walks.len()
    );
    // Which set each face is in, as a forest of parents, and whether each
    // face is turned against its parent.
    let mut parent: Vec<(usize, bool)> = (0..faces.len()).map(|at| (at, false)).collect();
    for ((edge, _), uses) in &walks {
        // An edge one face walks twice is that face's own seam, however it
        // is written down (a canonicalised drum keeps its as an ordinary
        // pcurve used twice), and one face's seam says nothing about
        // whether two faces agree.
        if uses.iter().all(|(_, owner, _)| *owner == uses[0].1) {
            continue;
        }
        // A face walking the edge each way equally often walks it out and
        // back: a slit the booleans leave in it. Its walks tie it to the
        // faces beside it, and are kept where the uses balance. Where they
        // do not, another face holding the edge is unread (a sphere holding
        // its pole) or turned against its neighbour, or its own walks are
        // misread, and the slit's walks are set aside: walking the edge both
        // ways, they say nothing about which way that face or its
        // neighbours face.
        let ahead = uses.iter().filter(|(ahead, ..)| *ahead).count();
        let kept: Vec<(bool, usize, bool)>;
        let uses = if ahead * 2 == uses.len() {
            uses
        } else {
            let balanced = |owner: usize| {
                let mine = uses.iter().filter(|(_, at, _)| *at == owner);
                let ahead = mine.clone().filter(|(ahead, ..)| *ahead).count();
                ahead * 2 == mine.count()
            };
            kept = uses
                .iter()
                .copied()
                .filter(|(_, owner, _)| !balanced(*owner))
                .collect();
            if kept.iter().all(|(_, owner, _)| *owner == kept[0].1) {
                continue;
            }
            &kept
        };
        // An edge between two faces that each walk it one way only ties
        // them: as they stand where they walk it opposite ways, one turned
        // against the other where they walk it the same way.
        let mut owners: Vec<(usize, bool)> = Vec::with_capacity(2);
        let mut uniform = true;
        for &(ahead, owner, _) in uses {
            match owners.iter().find(|(held, _)| *held == owner) {
                Some(&(_, way)) => uniform &= way == ahead,
                None => owners.push((owner, ahead)),
            }
        }
        let tie: Vec<(usize, bool)> = if uniform && owners.len() == 2 {
            vec![owners[0], (owners[1].0, owners[0].1 == owners[1].1)]
        } else {
            // Anything else (a face walking it both ways, three faces or
            // more round it) must walk it each way equally often.
            let ahead = uses.iter().filter(|(ahead, ..)| *ahead).count();
            if ahead * 2 != uses.len() {
                ogeom_core::diag!(
                    Channel::Mass,
                    "MASS edge {} is walked {uses:?}",
                    edge.index()
                );
                return Ok(Flags {
                    agree: false,
                    sets: Vec::new(),
                });
            }
            uses.iter().map(|&(_, owner, _)| (owner, false)).collect()
        };
        let (first, first_turned) = set_of(&mut parent, tie[0].0);
        for &(owner, against) in &tie[1..] {
            let (other, other_turned) = set_of(&mut parent, owner);
            // `owner` must stand turned against the first face by `against`.
            let turned = first_turned ^ other_turned ^ against;
            if other == first {
                if turned {
                    ogeom_core::diag!(
                        Channel::Mass,
                        "MASS edge {} closes a loop of faces turned oddly",
                        edge.index()
                    );
                    return Ok(Flags {
                        agree: false,
                        sets: Vec::new(),
                    });
                }
                continue;
            }
            parent[other] = (first, turned);
        }
    }
    // Each set's faces in the order they were explored, named as the
    // caller's shape holds them, placement and all, each with whether it
    // is turned against the set's first face.
    let mut sets: Vec<Vec<(Shape, bool)>> = Vec::new();
    let mut set_at: ogeom_core::FastMap<usize, (usize, bool)> = ogeom_core::FastMap::default();
    let mut mixed = false;
    for (index, face) in faces.iter().enumerate() {
        let (root, turned) = set_of(&mut parent, index);
        let (at, first_turned) = *set_at.entry(root).or_insert_with(|| {
            sets.push(Vec::new());
            (sets.len() - 1, turned)
        });
        let against = turned != first_turned;
        mixed |= against;
        sets[at].push((face.moved(shape.location()), against));
    }
    if sets.len() < 2 && !mixed {
        sets.clear();
    }
    Ok(Flags { agree: true, sets })
}

/// The face standing for the set `at` is in, and whether `at` is turned
/// against it, shortening the way there.
fn set_of(parent: &mut [(usize, bool)], at: usize) -> (usize, bool) {
    let mut path = Vec::new();
    let mut here = at;
    while parent[here].0 != here {
        path.push(here);
        here = parent[here].0;
    }
    let root = here;
    // From the root down, each face's turn against the root.
    for &face in path.iter().rev() {
        let (up, turned) = parent[face];
        let up_turned = if up == root { false } else { parent[up].1 };
        parent[face] = (root, turned ^ up_turned);
    }
    (root, if at == root { false } else { parent[at].1 })
}

/// What [`flags_agree`] found.
pub(crate) struct Flags {
    /// Whether the walks tie every face consistently: no loop of faces
    /// round which the turns between neighbours fail to cancel, no edge
    /// walked unevenly by three faces or more, and no face wound as
    /// [`FaceWalk::Wound`] says.
    pub agree: bool,
    /// Where the faces fall into more than one set, or a set holds faces
    /// turned against each other, the faces of each set, each with whether
    /// it is turned against the set's first face; empty where they are one
    /// set agreeing throughout.
    pub sets: Vec<Vec<(Shape, bool)>>,
}

/// One station of a face's walk round its boundary: the edge occurrence,
/// whether the walk runs with the edge's own direction there, and whether
/// the station is on the face's outer boundary.
type EdgeWalk = (Occurrence, bool, bool);

/// What [`face_walks`] reads off a face.
enum FaceWalk {
    /// Each station of the walk.
    Read(Vec<EdgeWalk>),
    /// Nothing: the face stands in a set of its own, for the probe.
    Unread,
    /// Nothing, and the shell's walks are not to be trusted either: a
    /// wire of the face winds a chart that closes, and the closed forms
    /// take none of the face's loops (they wind both ways round, their
    /// senses name no region, a pcurve runs the far way round its
    /// surface's closure), so neither the loops nor the wire's middle say
    /// which side the face is on.
    Wound,
}

/// Each station of `face`'s walk along its edges, or why there is none.
fn face_walks(
    model: &Model,
    face: &Shape,
    curves: &mut PlacedCurves,
    tol: Tolerances,
) -> OgeomResult<FaceWalk> {
    use ogeom_geom::Curve2d as _;
    use ogeom_geom::Surface as _;
    let placed_at = ogeom_topo::Location::default();
    let mut walks = Vec::new();
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()).cloned() else {
        return Ok(FaceWalk::Unread);
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        return Ok(FaceWalk::Unread);
    };
    let placement = face.transform(model.datums())?;
    // The stations are in the unplaced surface's chart, which a rigid
    // placement keeps and a scale stretches under them: they are read on
    // the surface placed rigidly and carried out by the scale, which turns
    // no direction.
    let Some(split) = crate::mass_chart::Split::of(&placement) else {
        return Ok(FaceWalk::Unread);
    };
    let placed = surface.clone().transformed(split.rigid(), tol)?;
    // A reflecting placement turns the placed chart's own normal against
    // the image of the face's, so the flag is read through it.
    let flag = if face.orientation() == ogeom_topo::Orientation::Reversed {
        -1.0
    } else {
        1.0
    } * if placement.preserves_handedness() {
        1.0
    } else {
        -1.0
    };
    // Where the boundary walks into closed chart loops, their windings
    // say which side the face lies on at every point, concave or not.
    if let Some(stations) = crate::mass_chart::material_sides(model, face, tol) {
        for (edge, at, toward) in stations {
            let at = crate::mass_chart::into_domain(&placed, at);
            let (du, dv) = placed.d1_at(at.x, at.y, tol)?;
            let raw = du.cross(dv);
            // A station where the surface has no normal (a ball's pole, a
            // cone's apex) says nothing either way, and is passed over:
            // the face's other stations still read, each on its own.
            if raw.magnitude() <= tol.angular() {
                continue;
            }
            let inward = du * toward.x + dv * toward.y;
            if inward.magnitude() <= tol.angular() {
                return Ok(FaceWalk::Unread);
            }
            let out = raw / raw.magnitude() * flag;
            let walk = out.cross(inward / inward.magnitude());
            let station = split.point(placed.point_at(at.x, at.y, tol)?);
            let Some(along) = edge_heading(model, &edge, station, curves, tol)? else {
                return Ok(FaceWalk::Unread);
            };
            walks.push((
                (edge.node(), edge.location().clone()),
                walk.dot(along) > 0.0,
                true,
            ));
        }
        return Ok(FaceWalk::Read(walks));
    }
    // The pcurves read below are the unplaced face's.
    if face.location() != &placed_at {
        return Ok(FaceWalk::Unread);
    }
    // Otherwise each wire's middle in the chart stands in for the side
    // the face lies on, and which wire is the boundary:
    // the one covering the most of it, since a hole is inside what it
    // is a hole in. The middle lies inside its wire's region only where
    // that region is convex. It is here: the closed form integrates any
    // other face round chart loops that close, which the windings above
    // read, so a face reaching this point is one it takes as a chart
    // rectangle or a disc, less rectangles and discs inside.
    let wires = model.ordered_children_of(face)?;
    let mut middles: Vec<(ogeom_math::Point2, f64)> = Vec::with_capacity(wires.len());
    let mut stations: Vec<Vec<(Shape, ogeom_math::Point2)>> = Vec::with_capacity(wires.len());
    // How often each edge bounds this face: a seam the face uses once
    // (a half band, cut along its seam) bounds it down one column only.
    let mut uses: ogeom_core::FastMap<ogeom_topo::TShapeId, usize> = ogeom_core::FastMap::default();
    for wire in &wires {
        for edge in model.ordered_children_of(wire)? {
            *uses.entry(edge.node()).or_default() += 1;
        }
    }
    // A wire wrapping a chart that closes (a rim running a whole turn round
    // a band, its ends a period apart) has no middle inside what it
    // bounds: its middle lies on it, and reads the material along the rim
    // instead of across it. Whether one does is read off its junctions as
    // the chart integration reads them, not off where its ends stand. Such
    // a face leaves the whole shape to the mesh rather than stand in a set
    // of its own: what its loops do not say, its own mesh, drawn off the
    // same pcurves, need not say rightly either.
    let wraps = crate::mass_chart::wire_wraps(model, face, tol)?;
    for (index, wire) in wires.iter().enumerate() {
        if wraps.get(index) == Some(&Some(true)) {
            return Ok(FaceWalk::Wound);
        }
        let mut here = Vec::new();
        let mut sum = ogeom_math::Vector2::new(0.0, 0.0);
        let (mut lo, mut hi) = (
            ogeom_math::Point2::new(f64::INFINITY, f64::INFINITY),
            ogeom_math::Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        );
        // Seams used once, their column chosen once the rest of the
        // wire says where the face lies: by the ends of the other
        // pieces, which meet the used column and not the other.
        let mut once: Vec<(Shape, [ogeom_topo::PCurveId; 2], (f64, f64))> = Vec::new();
        let mut ends: Vec<ogeom_math::Point2> = Vec::new();
        for edge in model.ordered_children_of(wire)? {
            if edge.location() != &placed_at {
                return Ok(FaceWalk::Unread);
            }
            let Some(repr) = model
                .node(&edge)
                .and_then(|n| n.data().as_edge())
                .and_then(|d| d.pcurve_for(data.surface, edge.location()))
            else {
                return Ok(FaceWalk::Unread);
            };
            // A seam bounds its face twice, once down each column.
            let sides: Vec<(ogeom_topo::PCurveId, (f64, f64))> = match repr {
                EdgeRepr::PCurve { curve, range, .. } => vec![(*curve, *range)],
                EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    ..
                } if uses.get(&edge.node()) == Some(&1) => {
                    once.push((edge.clone(), [*forward, *reversed], *range));
                    continue;
                }
                EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    ..
                } => vec![(*forward, *range), (*reversed, *range)],
                _ => return Ok(FaceWalk::Unread),
            };
            for (id, range) in sides {
                let Some(pcurve) = model.geometry().pcurve(id) else {
                    return Ok(FaceWalk::Unread);
                };
                ends.push(pcurve.point_at(range.0, tol)?);
                ends.push(pcurve.point_at(range.1, tol)?);
                // Several stations along each edge, not one: a wire of
                // a single closed edge has its own midpoint for a
                // middle, and nothing lies from a point toward itself.
                const STATIONS: usize = 4;
                for step in 1..=STATIONS {
                    #[allow(clippy::cast_precision_loss)]
                    let t = range.0 + (range.1 - range.0) * (step as f64 / (STATIONS + 1) as f64);
                    let at = pcurve.point_at(t, tol)?;
                    sum += at.to_vector();
                    lo = ogeom_math::Point2::new(lo.x.min(at.x), lo.y.min(at.y));
                    hi = ogeom_math::Point2::new(hi.x.max(at.x), hi.y.max(at.y));
                    here.push((edge.clone(), at));
                }
            }
        }
        if here.is_empty() && once.is_empty() {
            return Ok(FaceWalk::Unread);
        }
        // A seam used once runs down the column its neighbours meet.
        for (edge, sides, range) in once {
            let mut best: Option<(f64, ogeom_topo::PCurveId)> = None;
            for id in sides {
                let Some(pcurve) = model.geometry().pcurve(id) else {
                    return Ok(FaceWalk::Unread);
                };
                let mut d = f64::INFINITY;
                for t in [range.0, range.1] {
                    let at = pcurve.point_at(t, tol)?;
                    for end in &ends {
                        d = d.min(at.distance(*end));
                    }
                }
                if best.is_none_or(|(held, _)| d < held) {
                    best = Some((d, id));
                }
            }
            let Some((_, id)) = best else {
                return Ok(FaceWalk::Unread);
            };
            let Some(pcurve) = model.geometry().pcurve(id) else {
                return Ok(FaceWalk::Unread);
            };
            const STATIONS: usize = 4;
            for step in 1..=STATIONS {
                #[allow(clippy::cast_precision_loss)]
                let t = range.0 + (range.1 - range.0) * (step as f64 / (STATIONS + 1) as f64);
                let at = pcurve.point_at(t, tol)?;
                sum += at.to_vector();
                lo = ogeom_math::Point2::new(lo.x.min(at.x), lo.y.min(at.y));
                hi = ogeom_math::Point2::new(hi.x.max(at.x), hi.y.max(at.y));
                here.push((edge.clone(), at));
            }
        }
        #[allow(clippy::cast_precision_loss)]
        let middle = ogeom_math::Point2::ORIGIN + sum / here.len() as f64;
        middles.push((middle, (hi.x - lo.x) * (hi.y - lo.y)));
        stations.push(here);
    }
    let Some(outer) = (0..middles.len()).max_by(|a, b| middles[*a].1.total_cmp(&middles[*b].1))
    else {
        return Ok(FaceWalk::Unread);
    };
    for (index, here) in stations.into_iter().enumerate() {
        let (middle, _) = middles[index];
        for (edge, at) in here {
            let at = crate::mass_chart::into_domain(&placed, at);
            let (du, dv) = placed.d1_at(at.x, at.y, tol)?;
            let raw = du.cross(dv);
            if raw.magnitude() <= tol.angular() {
                continue;
            }
            let out = raw / raw.magnitude() * flag;
            // Which way the material lies from this point of the
            // boundary: toward the wire's middle for the face's outer
            // wire, away from it for a hole.
            let toward = middle - at;
            let toward = if index == outer { toward } else { -toward };
            let inward = du * toward.x + dv * toward.y;
            if inward.magnitude() <= tol.angular() {
                return Ok(FaceWalk::Unread);
            }
            let walk = out.cross(inward / inward.magnitude());
            // Against the edge's own direction, so the two faces'
            // answers can be compared without comparing vectors. The
            // direction is read where the edge's curve passes the
            // station, since neither a pcurve's parameter nor its sense
            // need be its curve's.
            let station = split.point(placed.point_at(at.x, at.y, tol)?);
            let Some(along) = edge_heading(model, &edge, station, curves, tol)? else {
                return Ok(FaceWalk::Unread);
            };
            walks.push((
                (edge.node(), edge.location().clone()),
                walk.dot(along) > 0.0,
                index == outer,
            ));
        }
    }
    Ok(FaceWalk::Read(walks))
}

/// Whether the first face of each of `sets` faces into the solid it
/// bounds; `None` where no face of some set settles it.
///
/// A set agrees within itself, so any one of its faces answers for all of
/// them, and a face the probe cannot settle hands the question to the
/// next: the top of a sheet thinner than the probe's shortest step has
/// nothing but outside either side of it, while the sheet's rim answers.
/// One face of each set is asked first and more of each still unsettled
/// at every round after, in parallel. Each face is probed against its own
/// solid, not the whole shape: a compound's lumps may overlap, and a face
/// of one inside another has material on both its sides.
fn sets_facing_in(
    model: &Model,
    shape: &Shape,
    sets: &[Vec<(Shape, bool)>],
    tol: Tolerances,
) -> OgeomResult<Option<Vec<bool>>> {
    let solids = explore(model, shape, Filter::OfType(ShapeType::Solid))?;
    // Which solid each face bounds, by occurrence.
    let mut owner: ogeom_core::FastMap<Occurrence, usize> = ogeom_core::FastMap::default();
    let solids = if solids.is_empty() {
        vec![shape.clone()]
    } else {
        solids
    };
    for (at, solid) in solids.iter().enumerate() {
        for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
            owner
                .entry((face.node(), face.location().clone()))
                .or_insert(at);
        }
    }
    let mut boundaries: Vec<Option<crate::SolidBoundary>> = solids.iter().map(|_| None).collect();
    // Each unsettled set with its faces still to be asked: each face's
    // solid, the face, and whether it is turned against the set's first.
    type Asking<'a> = std::collections::VecDeque<(usize, &'a Shape, bool)>;
    let mut pending: Vec<(usize, Asking)> = Vec::with_capacity(sets.len());
    for (set, faces_of) in sets.iter().enumerate() {
        let mut faces = std::collections::VecDeque::with_capacity(faces_of.len());
        for (face, against) in faces_of {
            let Some(&at) = owner.get(&(face.node(), face.location().clone())) else {
                return Ok(None);
            };
            faces.push_back((at, face, *against));
        }
        pending.push((set, faces));
    }
    let mut inward = vec![false; sets.len()];
    let mut take = 1;
    loop {
        let mut asked: Vec<(usize, usize, &Shape, bool)> = Vec::new();
        for (set, faces) in &mut pending {
            for _ in 0..take {
                let Some((at, face, against)) = faces.pop_front() else {
                    break;
                };
                asked.push((*set, at, face, against));
            }
        }
        for &(_, at, ..) in &asked {
            if boundaries[at].is_none() {
                let Some(boundary) = or_mesh(
                    crate::check::probe_boundary(model, &solids[at], tol).map(Some),
                    None,
                )?
                else {
                    return Ok(None);
                };
                boundaries[at] = Some(boundary);
            }
        }
        let facing = ogeom_core::parallel::map_ordered(&asked, |_, &(_, at, face, _)| {
            let Some(boundary) = boundaries[at].as_ref() else {
                return Ok(None);
            };
            crate::check::faces_inward(model, face, boundary, tol)
        });
        let mut settled = vec![false; sets.len()];
        for (&(set, _, _, against), facing) in asked.iter().zip(facing) {
            let facing = or_mesh(facing, None)?;
            ogeom_core::diag!(Channel::Mass, "MASS set {set} probed {facing:?}");
            if let Some(facing) = facing {
                // A face turned against the set's first answers for it
                // turned back.
                inward[set] = facing != against;
                settled[set] = true;
            }
        }
        // A set out of faces with none settled is left to the mesh.
        for (set, faces) in &pending {
            if !settled[*set] && faces.is_empty() {
                ogeom_core::diag!(Channel::Mass, "MASS set {set}: no face settles it");
                return Ok(None);
            }
        }
        pending.retain(|(set, _)| !settled[*set]);
        if pending.is_empty() {
            return Ok(Some(inward));
        }
        take *= 2;
    }
}

/// A solid with several shells, each as the set of [`Flags::sets`] that
/// is its faces, and the shell.
struct SolidShells(Vec<(usize, Shape)>);

/// The solids of `shape`, each with its shells, where every set of `sets`
/// is the faces of one whole closed shell of a solid with several shells
/// and every shell of those is a set; `None` otherwise.
///
/// A set that is only part of a shell, such as a face the walks set aside
/// or never read, which stands in a set of its own, is not turned by its
/// shell's volume: a face turned against its shell there would follow the
/// shell rather than be found by the probe.
fn shells_as_sets(
    model: &Model,
    shape: &Shape,
    sets: &[Vec<(Shape, bool)>],
) -> OgeomResult<Option<Vec<SolidShells>>> {
    let key = |f: &Shape| (f.node(), f.location().clone());
    let mut set_of: ogeom_core::FastMap<Occurrence, usize> = ogeom_core::FastMap::default();
    for (at, set) in sets.iter().enumerate() {
        for (face, _) in set {
            set_of.insert(key(face), at);
        }
    }
    let mut taken = vec![false; sets.len()];
    let mut out = Vec::new();
    for solid in explore(model, shape, Filter::OfType(ShapeType::Solid))? {
        let mut shells = Vec::new();
        for shell in explore(model, &solid, Filter::OfType(ShapeType::Shell))? {
            let faces = explore(model, &shell, Filter::OfType(ShapeType::Face))?;
            let Some(&at) = faces.first().and_then(|f| set_of.get(&key(f))) else {
                return Ok(None);
            };
            let distinct: ogeom_core::FastSet<Occurrence> = faces.iter().map(key).collect();
            if taken[at]
                || sets[at].len() != distinct.len()
                || faces.iter().any(|f| set_of.get(&key(f)) != Some(&at))
                || !crate::is_shell_closed(model, &shell)?
            {
                return Ok(None);
            }
            taken[at] = true;
            shells.push((at, shell));
        }
        if shells.len() == 1 {
            return Ok(None);
        }
        if !shells.is_empty() {
            out.push(SolidShells(shells));
        }
    }
    Ok(taken.iter().all(|&t| t).then_some(out))
}

/// The faces to turn over so that each solid of `solids` bounds the
/// region inside its outer shell less its voids, read from the volumes
/// the closed forms give each shell; `None` where that is not shown.
///
/// Each set's flux, its faces turned as its first, is plus or minus the
/// volume its shell encloses. A solid's shells meet nowhere, and its
/// material lies on one side of each, so of its shells one, the outer,
/// holds the others and none of those holds another: a shell inside a
/// void would bound material inside it, a separate solid, and one inside
/// the material outside every void would have material on both sides.
/// The solid's volume is then the outer's less the voids', and positive,
/// so the outer's is the greatest, greater than the voids' together.
///
/// That is asked, not assumed. The shell of the greatest volume must
/// exceed the rest together by a billionth of their sum, far past the
/// closed forms' rounding, so that volumes within that of a tie are not
/// read. Every other shell must hold a point inside the outer and outside
/// each of the others, as exact classification against that one shell
/// reads it, the band of On widened to what the point's vertex states:
/// the shells meet nowhere, so one point of a shell answers for all of
/// it. A shell inside a void, or outside the outer, answers otherwise.
fn shells_turned_by_volume(
    model: &Model,
    faces: &[Shape],
    region_of: &[usize],
    settled: &[Option<Moments>],
    sets: &[Vec<(Shape, bool)>],
    solids: &[SolidShells],
    tol: Tolerances,
) -> OgeomResult<Option<ogeom_core::FastSet<Occurrence>>> {
    let key = |f: &Shape| (f.node(), f.location().clone());
    let mut place: ogeom_core::FastMap<Occurrence, (usize, bool)> = ogeom_core::FastMap::default();
    for (at, set) in sets.iter().enumerate() {
        for (face, against) in set {
            place.insert(key(face), (at, *against));
        }
    }
    let mut volume = vec![0.0; sets.len()];
    for (found, &at) in settled.iter().zip(region_of) {
        let Some(found) = found else {
            return Ok(None);
        };
        let Some(&(set, against)) = place.get(&key(&faces[at])) else {
            return Ok(None);
        };
        volume[set] += if against { -found.mass } else { found.mass };
    }
    let mut turned = ogeom_core::FastSet::default();
    for SolidShells(shells) in solids {
        let size = |k: usize| volume[shells[k].0].abs();
        let Some(outer) = (0..shells.len()).max_by(|&a, &b| size(a).total_cmp(&size(b))) else {
            return Ok(None);
        };
        let all: f64 = (0..shells.len()).map(size).sum();
        let rest = all - size(outer);
        if size(outer) - rest <= all * 1e-9 {
            return Ok(None);
        }
        for k in (0..shells.len()).filter(|&k| k != outer) {
            let Some((point, band)) = point_of(model, &shells[k].1)? else {
                return Ok(None);
            };
            let Ok(read) = tol.read_at(tol.scale() * tol.confusion() / band.max(tol.confusion()))
            else {
                return Ok(None);
            };
            for (j, (_, shell)) in shells.iter().enumerate() {
                if j == k {
                    continue;
                }
                let want = if j == outer {
                    crate::Containment::In
                } else {
                    crate::Containment::Out
                };
                match crate::classify_in_solid_exact(model, shell, point, read) {
                    Ok(found) if found == want => {}
                    Err(ogeom_core::OgeomError::Cancelled) => {
                        return Err(ogeom_core::OgeomError::Cancelled);
                    }
                    _ => return Ok(None),
                }
            }
        }
        for (k, (set, _)) in shells.iter().enumerate() {
            let inward = (volume[*set] > 0.0) != (k == outer);
            turned.extend(
                sets[*set]
                    .iter()
                    .filter(|(_, against)| *against != inward)
                    .map(|(f, _)| key(f)),
            );
        }
    }
    Ok(Some(turned))
}

/// A point of `shell`: its vertex stating the least, placed, with what
/// that vertex states.
fn point_of(model: &Model, shell: &Shape) -> OgeomResult<Option<(Point, f64)>> {
    let mut best: Option<(Point, f64)> = None;
    for vertex in explore(model, shell, Filter::OfType(ShapeType::Vertex))? {
        if let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex())
            && best.is_none_or(|(_, t)| data.tolerance.get() < t)
        {
            best = Some((
                vertex.transform(model.datums())?.apply(data.point),
                data.tolerance.get(),
            ));
        }
    }
    Ok(best)
}

/// The faces of every shell of a solid with more than one shell, each
/// shell's faces by occurrence.
fn shells_of_several(
    model: &Model,
    shape: &Shape,
) -> OgeomResult<Vec<ogeom_core::FastSet<Occurrence>>> {
    let mut out = Vec::new();
    for solid in explore(model, shape, Filter::OfType(ShapeType::Solid))? {
        let shells = explore(model, &solid, Filter::OfType(ShapeType::Shell))?;
        if shells.len() < 2 {
            continue;
        }
        for shell in shells {
            out.push(
                explore(model, &shell, Filter::OfType(ShapeType::Face))?
                    .iter()
                    .map(|f| (f.node(), f.location().clone()))
                    .collect(),
            );
        }
    }
    Ok(out)
}

/// An edge's own direction in space where its curve passes nearest `at`:
/// the best of a sampling over the edge's range, narrowed by golden
/// sections, and the curve's tangent there.
fn edge_heading(
    model: &Model,
    edge: &Shape,
    at: Point,
    curves: &mut PlacedCurves,
    tol: Tolerances,
) -> OgeomResult<Option<Vector>> {
    use ogeom_geom::Curve3d as _;
    let key = (edge.node(), edge.location().clone());
    if !curves.contains_key(&key) {
        let Some(placed) = crate::placed_edge_curve(model, edge, tol)? else {
            return Ok(None);
        };
        curves.insert(key.clone(), placed);
    }
    let Some((curve, range)) = curves.get(&key) else {
        return Ok(None);
    };
    let range = *range;
    let gap = |t: f64| -> OgeomResult<f64> { Ok(curve.point_at(t, tol)?.distance(at)) };
    const SAMPLES: u32 = 32;
    let step = (range.1 - range.0) / f64::from(SAMPLES);
    let mut best = (range.0, gap(range.0)?);
    for k in 1..=SAMPLES {
        let t = range.0 + step * f64::from(k);
        let d = gap(t)?;
        if d < best.1 {
            best = (t, d);
        }
    }
    let (mut a, mut b) = (
        (best.0 - step.abs()).max(range.0.min(range.1)),
        (best.0 + step.abs()).min(range.0.max(range.1)),
    );
    // Golden section, each round keeping one of its two interior points.
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    let (mut c, mut d) = (b - (b - a) * ratio, a + (b - a) * ratio);
    let (mut fc, mut fd) = (gap(c)?, gap(d)?);
    for _ in 0..60 {
        if fc < fd {
            b = d;
            (d, fd) = (c, fc);
            c = b - (b - a) * ratio;
            fc = gap(c)?;
        } else {
            a = c;
            (c, fc) = (d, fd);
            d = a + (b - a) * ratio;
            fd = gap(d)?;
        }
    }
    let along = curve.d1_at(f64::midpoint(a, b), tol)?;
    Ok((along.magnitude() > tol.angular()).then(|| along / along.magnitude()))
}

/// The region one of a face's wires bounds, read off its pcurves.
#[allow(clippy::too_many_arguments)]
fn exact_wire(
    model: &Model,
    data: &ogeom_topo::FaceData,
    placed: &ogeom_geom::SurfaceGeometry,
    split: crate::mass_chart::Split,
    wire: &Shape,
    sign: f64,
    share: f64,
    tol: Tolerances,
) -> OgeomResult<Option<ExactFace>> {
    use ogeom_geom::Surface as _;
    // Gather each boundary edge's chart segments on this face.
    let mut segments: Vec<(ogeom_math::Point2, ogeom_math::Point2)> = Vec::new();
    // Where a seam bounds the chart: a column at that `u`, a row at that `v`.
    let mut columns: Vec<f64> = Vec::new();
    let mut rows: Vec<f64> = Vec::new();
    let mut circle: Option<(ogeom_geom::Circle2d, f64)> = None;
    // Where the circle's arcs start and stop, for asking whether they tile
    // its turn or merely add up to one.
    let mut arc_ends: Vec<ogeom_math::Point2> = Vec::new();
    let mut pieces = 0_usize;
    // A seam bounds the face twice; its two chart sides are gathered once.
    let mut seams_seen: Vec<ogeom_topo::TShapeId> = Vec::new();
    for edge in model.ordered_children_of(wire)? {
        let Some(edge_data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            return Ok(None);
        };
        let Some(repr) = edge_data.pcurve_for(data.surface, edge.location()) else {
            return Ok(None);
        };
        pieces += 1;
        match repr {
            EdgeRepr::PCurve { curve, range, .. } => {
                let Some(pcurve) = model.geometry().pcurve(*curve) else {
                    return Ok(None);
                };
                match pcurve {
                    ogeom_geom::PlanarCurve::Line(_) => {
                        use ogeom_geom::Curve2d as _;
                        let a = pcurve.point_at(range.0, tol)?;
                        let b = pcurve.point_at(range.1, tol)?;
                        segments.push((a, b));
                    }
                    // A trim fitted along a chart column or row (a rail a
                    // strip adopted from its neighbour): every control
                    // point on the one line makes it that segment.
                    ogeom_geom::PlanarCurve::BSpline(spline)
                        if along_one_chart_line(spline.control_points()) =>
                    {
                        use ogeom_geom::Curve2d as _;
                        let a = pcurve.point_at(range.0, tol)?;
                        let b = pcurve.point_at(range.1, tol)?;
                        segments.push((a, b));
                    }
                    ogeom_geom::PlanarCurve::Circle(arc) => {
                        use ogeom_geom::Curve2d as _;
                        // One circle's arcs, however many pieces the
                        // boundary arrives in. A boolean splits a closed rim
                        // to give the arrangement's walker somewhere to
                        // start, even a rim it never touched, and the disc
                        // those arcs bound is the same disc the whole turn
                        // bounded. The spans are summed and the total asked
                        // for a turn, so a fan of arcs that does not close
                        // is still no disc.
                        let span = (range.1 - range.0).abs();
                        arc_ends.push(pcurve.point_at(range.0, tol)?);
                        arc_ends.push(pcurve.point_at(range.1, tol)?);
                        match &mut circle {
                            None => circle = Some((*arc, span)),
                            Some((held, total)) => {
                                let (a, b) = (held.circle(), arc.circle());
                                if a.centre().distance(b.centre()) > tol.confusion()
                                    || (a.radius() - b.radius()).abs() > tol.confusion()
                                {
                                    return Ok(None);
                                }
                                *total += span;
                            }
                        }
                    }
                    _ => return Ok(None),
                }
            }
            EdgeRepr::Seam {
                forward,
                reversed,
                range,
                ..
            } => {
                use ogeom_geom::Curve2d as _;
                if seams_seen.contains(&edge.node()) {
                    pieces -= 1;
                    continue;
                }
                seams_seen.push(edge.node());
                // A seam says where the chart's edge stands, not how far
                // along it the face reaches. A reader pads its pcurve's
                // domain and a boolean shortens the face without shortening
                // the seam, so its own extent is worth nothing; the rims
                // are what say how tall the chart is, and they are ordinary
                // edges with ordinary ranges.
                for id in [forward, reversed] {
                    let Some(pcurve) = model.geometry().pcurve(*id) else {
                        return Ok(None);
                    };
                    // A chart column or row, stated as a line or as a
                    // spline whose control points all stand on one (a
                    // converted face's seams).
                    let straight = match pcurve {
                        ogeom_geom::PlanarCurve::Line(_) => true,
                        ogeom_geom::PlanarCurve::BSpline(spline) => {
                            along_one_chart_line(spline.control_points())
                        }
                        _ => false,
                    };
                    if !straight {
                        return Ok(None);
                    }
                    let (lo, hi) = pcurve.domain();
                    let at = pcurve.point_at(range.0.clamp(lo, hi), tol)?;
                    let far = pcurve.point_at(range.1.clamp(lo, hi), tol)?;
                    if (at.x - far.x).abs() <= (at.y - far.y).abs() {
                        columns.push(at.x);
                    } else {
                        rows.push(at.y);
                    }
                }
            }
            _ => return Ok(None),
        }
    }

    if let Some((arc, span)) = circle {
        // The disc: one circle's arcs and nothing else, closing a turn, on
        // a plane.
        let _ = pieces;
        if !segments.is_empty()
            || !columns.is_empty()
            || !rows.is_empty()
            || (span - core::f64::consts::TAU).abs() > tol.parametric().max(1e-9)
        {
            return Ok(None);
        }
        // And the arcs must *tile* the turn rather than add up to one. A
        // reader that re-bases each edge's range onto its own curve can
        // leave two arcs both starting at the circle's zero, one a quarter
        // of it and one three quarters, which sums to a turn while
        // covering a quarter of the circle twice and half of it never. Each
        // arc end meets exactly one other where they genuinely chain.
        let reach = tol.confusion() * 10.0;
        for (index, at) in arc_ends.iter().enumerate() {
            let met = arc_ends
                .iter()
                .enumerate()
                .filter(|(other, q)| *other != index && q.distance(*at) <= reach)
                .count();
            if met != 1 {
                return Ok(None);
            }
        }
        let ogeom_geom::SurfaceGeometry::Plane(plane) = placed else {
            return Ok(None);
        };
        let frame = plane.plane().frame();
        let centre2 = arc.circle().centre();
        let centre = placed.point_at(centre2.x, centre2.y, tol)?;
        let radius = arc.circle().radius();
        // The chart's own normal, as every other region takes it: under a
        // reflection the frame's `z` is the image of the unplaced normal,
        // and the sign already carries the turn.
        let normal = frame.x().vector().cross(frame.y().vector());
        return Ok(Some(ExactFace::Disc {
            centre,
            e1: frame.x().vector(),
            e2: frame.y().vector(),
            normal,
            radius,
            sign,
            share,
            split,
        }));
    }

    // A chart rectangle: every segment axis-aligned and on the hull's edge.
    // A torus's face is all seam and has no segments at all: two columns
    // and two rows, which are the rectangle.
    if segments.is_empty() && columns.is_empty() && rows.is_empty() {
        return Ok(None);
    }
    let (mut u0, mut u1) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut v0, mut v1) = (f64::INFINITY, f64::NEG_INFINITY);
    for (a, b) in &segments {
        for p in [a, b] {
            u0 = u0.min(p.x);
            u1 = u1.max(p.x);
            v0 = v0.min(p.y);
            v1 = v1.max(p.y);
        }
    }
    for u in &columns {
        u0 = u0.min(*u);
        u1 = u1.max(*u);
    }
    for v in &rows {
        v0 = v0.min(*v);
        v1 = v1.max(*v);
    }
    if !(u0.is_finite() && u1.is_finite() && v0.is_finite() && v1.is_finite()) {
        return Ok(None);
    }
    if u1 - u0 <= tol.confusion() || v1 - v0 <= tol.confusion() {
        return Ok(None);
    }
    let eps = tol.confusion().max(1e-9 * (u1 - u0).max(v1 - v0));
    let on_side =
        |value: f64, lo: f64, hi: f64| (value - lo).abs() <= eps || (value - hi).abs() <= eps;
    let mut perimeter = 0.0;
    for (a, b) in &segments {
        let horizontal = (a.y - b.y).abs() <= eps;
        let vertical = (a.x - b.x).abs() <= eps;
        if !(horizontal ^ vertical) {
            return Ok(None);
        }
        if horizontal && !on_side(a.y, v0, v1) {
            return Ok(None);
        }
        if vertical && !on_side(a.x, u0, u1) {
            return Ok(None);
        }
        perimeter += a.distance(*b);
    }
    // A seam cut into pieces stands each piece on the same chart side; the
    // side is one side of the rectangle however many pieces it took.
    for values in [&mut columns, &mut rows] {
        values.sort_by(f64::total_cmp);
        values.dedup_by(|a, b| (*a - *b).abs() <= eps);
    }
    #[allow(clippy::cast_precision_loss)]
    for (values, lo, hi, span) in [(&columns, u0, u1, v1 - v0), (&rows, v0, v1, u1 - u0)] {
        for value in values {
            if !on_side(*value, lo, hi) {
                return Ok(None);
            }
            perimeter += span;
        }
    }
    let expected = 2.0 * ((u1 - u0) + (v1 - v0));
    if (perimeter - expected).abs() > 1e-6 * expected {
        return Ok(None);
    }
    Ok(Some(ExactFace::ChartRectangle {
        surface: placed.clone(),
        rect: (u0, u1, v0, v1),
        sign,
        share,
        split,
    }))
}

/// Running totals over simplices, measured from a fixed reference point.
///
/// The moments are accumulated about a *reference near the shape*, not about
/// the world origin, and that is a numerical decision rather than a stylistic
/// one. The inertia about the centre is a difference of two second moments, so
/// for a part sitting a million units from the origin the two terms agree to
/// twelve digits and their difference keeps four. Referencing the shape's own
/// bounding box keeps every intermediate the size of the shape.
///
/// The moments are about a fixed point rather than a running centre because the
/// centre is not known until the last simplex is in, and a moment about a
/// moving point is not a sum of anything.
struct Accumulator {
    /// Where the moments are measured from: the first point seen, so it is
    /// always somewhere on the shape.
    reference: Option<Point>,
    mass: f64,
    /// The first moment `∫ (x − r)`, which divided by the mass gives the centre
    /// relative to the reference.
    first: Vector,
    /// The second moment `∫ (x − r)(x − r)ᵀ`.
    second: Matrix3,
}

impl Accumulator {
    const fn new() -> Self {
        Self {
            reference: None,
            mass: 0.0,
            first: Vector::ZERO,
            second: Matrix3::ZERO,
        }
    }

    /// Add one simplex: 2 points for a segment, 3 for a triangle, 4 for a
    /// tetrahedron, with its signed or unsigned measure.
    fn add(&mut self, points: &[Point], measure: f64) {
        if points.is_empty() || measure == 0.0 || !measure.is_finite() {
            return;
        }
        let n = points.len();
        #[allow(clippy::cast_precision_loss)]
        let count = n as f64;
        let reference = *self.reference.get_or_insert(points[0]);
        // A simplex has at most four corners: no heap for them, once per
        // simplex of a whole mesh.
        let local: smallvec::SmallVec<[Vector; 4]> =
            points.iter().map(|p| *p - reference).collect();
        let sum: Vector = local.iter().fold(Vector::ZERO, |a, v| a + *v);

        self.mass += measure;
        self.first += sum * (measure / count);

        // ∫ x_i x_j = m/(n(n+1)) · [ Σ p p_ᵀ + (Σ p)(Σ p)ᵀ ]; see the module
        // docs. The n(n+1) is the barycentric integral collapsing.
        let scale = measure / (count * (count + 1.0));
        let mut term = outer(sum, sum);
        for v in &local {
            term = add(term, outer(*v, *v));
        }
        self.second = add(self.second, scale_matrix(term, scale));
    }

    /// Turn the running totals into the answer.
    fn finish(self, deflection: f64) -> MassProperties {
        if self.mass.abs() <= f64::MIN_POSITIVE {
            return MassProperties::none(deflection);
        }
        let offset = self.first / self.mass;
        let centre = self.reference.unwrap_or(Point::ORIGIN) + offset;

        // Inertia about the reference from the second moment: I = tr(S)·1 − S.
        let trace = self.second.rows[0][0] + self.second.rows[1][1] + self.second.rows[2][2];
        let about_reference = add(
            scale_matrix(Matrix3::IDENTITY, trace),
            scale_matrix(self.second, -1.0),
        );
        // Then shift to the centre, the reverse of `inertia_about`.
        let inertia = add(
            about_reference,
            scale_matrix(displacement_term(self.mass, offset), -1.0),
        );

        MassProperties {
            mass: self.mass.abs(),
            centre,
            inertia,
            deflection,
        }
    }
}

/// `shape`'s measure taken by `measure` on the shape at home, without its
/// own placement, and carried through the placement;
/// `None` where the shape stands at home already, or its placement scales.
/// A rigid placement moves, turns or mirrors the measure as it does the
/// shape, so the measure is the same wherever the shape is placed, and is
/// taken where the shape is drawn: its samples are rounded against the
/// shape's own size and not against how far the placement moves it.
fn carried_home(
    model: &Model,
    shape: &Shape,
    measure: impl FnOnce(&Shape) -> OgeomResult<MassProperties>,
) -> OgeomResult<Option<MassProperties>> {
    if shape.location().is_identity() {
        return Ok(None);
    }
    let placement = shape.transform(model.datums())?;
    if placement.scale_factor().abs() != 1.0 {
        return Ok(None);
    }
    let home = measure(&shape.located(ogeom_topo::Location::identity()))?;
    // Nothing stands at the origin wherever it is placed.
    if home.mass == 0.0 {
        return Ok(Some(home));
    }
    Ok(Some(carried(&home, &placement)))
}

/// `found` carried through `placement`, a rigid motion or mirror: the
/// centre placed and the inertia about it turned, `M I M^T` for the
/// placement's linear part `M`, since `I = sum m (|r|^2 E - r r^T)` and
/// `M` keeps lengths.
fn carried(found: &MassProperties, placement: &ogeom_math::Transform) -> MassProperties {
    let linear = Matrix3::from_columns(
        placement.apply_vector(Vector::new(1.0, 0.0, 0.0)),
        placement.apply_vector(Vector::new(0.0, 1.0, 0.0)),
        placement.apply_vector(Vector::new(0.0, 0.0, 1.0)),
    );
    MassProperties {
        centre: placement.apply(found.centre),
        inertia: linear * found.inertia * linear.transposed(),
        ..*found
    }
}

/// The parallel-axis contribution of a mass displaced by `d`.
fn displacement_term(mass: f64, d: Vector) -> Matrix3 {
    let squared = d.dot(d);
    add(
        scale_matrix(Matrix3::IDENTITY, mass * squared),
        scale_matrix(outer(d, d), -mass),
    )
}

/// The outer product `a bᵀ`.
fn outer(a: Vector, b: Vector) -> Matrix3 {
    Matrix3::new([
        [a.x * b.x, a.x * b.y, a.x * b.z],
        [a.y * b.x, a.y * b.y, a.y * b.z],
        [a.z * b.x, a.z * b.y, a.z * b.z],
    ])
}

/// Element-wise sum.
fn add(a: Matrix3, b: Matrix3) -> Matrix3 {
    let mut rows = a.rows;
    for (row, other) in rows.iter_mut().zip(b.rows) {
        for (value, addend) in row.iter_mut().zip(other) {
            *value += addend;
        }
    }
    Matrix3::new(rows)
}

/// Element-wise scaling.
fn scale_matrix(m: Matrix3, s: f64) -> Matrix3 {
    let mut rows = m.rows;
    for row in &mut rows {
        for value in row {
            *value *= s;
        }
    }
    Matrix3::new(rows)
}

/// `vᵀ M v`.
fn quadratic_form(m: Matrix3, v: Vector) -> f64 {
    let c = [v.x, v.y, v.z];
    let mut sum = 0.0;
    for (i, ci) in c.iter().enumerate() {
        for (j, cj) in c.iter().enumerate() {
            sum += ci * m.rows[i][j] * cj;
        }
    }
    sum
}

/// Whether a chart curve's control points all stand on one column or one
/// row of the chart, to rounding against its extent.
fn along_one_chart_line(control: &[ogeom_math::Weighted<ogeom_math::Point2>]) -> bool {
    let points: Vec<ogeom_math::Point2> = control.iter().map(|w| w.point()).collect();
    let Some(first) = points.first() else {
        return false;
    };
    let extent = points
        .iter()
        .map(|p| p.distance(*first))
        .fold(0.0_f64, f64::max);
    let eps = 1e-9 * extent.max(1.0);
    points.iter().all(|p| (p.x - first.x).abs() <= eps)
        || points.iter().all(|p| (p.y - first.y).abs() <= eps)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::make_box;
    use approx::assert_relative_eq;
    use ogeom_math::{Frame, Transform};

    const T: Tolerances = Tolerances::millimetres();

    fn fine() -> Deflection {
        Deflection {
            chord: 1e-3,
            angular: 0.05,
            ..Deflection::default()
        }
    }

    /// A face measured on its mesh is summed with faces measured in closed
    /// form, so each face's moments must be the same fluxes whichever way
    /// it is measured. A slanted flat quad, integrated by the Gauss rule
    /// on its chart and as two triangles, must agree on every moment.
    #[test]
    fn a_meshed_face_carries_the_same_moments_as_its_closed_form() {
        let reference = Point::new(-0.7, 0.4, 1.9);
        let origin = Point::new(1.0, 2.0, 3.0);
        let (du, dv) = (Vector::new(2.0, 0.5, -1.0), Vector::new(-0.5, 3.0, 0.8));
        let mut closed = Moments::zero();
        let n = du.cross(dv);
        gauss2(0.0, 1.0, 0.0, 1.0, &mut |u, v, weight| {
            closed.add_flux(origin + du * u + dv * v - reference, n * weight);
        });
        let [a, b, c, d] = [origin, origin + du, origin + du + dv, origin + dv];
        let mut meshed = Moments::zero();
        meshed.add_triangle_flux(a, b, c, reference);
        meshed.add_triangle_flux(a, c, d, reference);

        assert_relative_eq!(meshed.mass, closed.mass, epsilon = 1e-12);
        for (x, y) in [
            (meshed.first.x, closed.first.x),
            (meshed.first.y, closed.first.y),
            (meshed.first.z, closed.first.z),
        ] {
            assert_relative_eq!(x, y, epsilon = 1e-11);
        }
        for i in 0..3 {
            for j in 0..3 {
                assert_relative_eq!(
                    meshed.second.rows[i][j],
                    closed.second.rows[i][j],
                    epsilon = 1e-10
                );
            }
        }
    }

    /// A block 4 on a side holding a cube void 1 on a side, built from the
    /// two boxes' shells, and the faces of each shell.
    fn block_with_a_void(model: &mut Model) -> (Shape, Vec<Shape>, Vec<Shape>) {
        let outer = make_box(model, Frame::WORLD, (4.0, 4.0, 4.0), T).unwrap();
        let at = Frame::new(Point::new(1.5, 1.5, 1.5), Direction::Z, Direction::X, T).unwrap();
        let inner = make_box(model, at, (1.0, 1.0, 1.0), T).unwrap();
        let shell = |model: &Model, solid: &Shape| {
            explore(model, solid, Filter::OfType(ShapeType::Shell)).unwrap()[0].clone()
        };
        let (outer, inner) = (
            shell(model, &outer.shape),
            shell(model, &inner.shape).reversed(),
        );
        let solid = model.add_solid(&[outer.clone(), inner.clone()]).unwrap();
        let faces = |model: &Model, shell: &Shape| {
            explore(model, shell, Filter::OfType(ShapeType::Face)).unwrap()
        };
        let (outer, inner) = (faces(model, &outer), faces(model, &inner));
        (solid, outer, inner)
    }

    /// The faces of `solid`, as it holds them, gathered in `sets` by
    /// `set_of` each face's place among them.
    fn sets_by(
        model: &Model,
        solid: &Shape,
        set_of: impl Fn(&Shape) -> usize,
    ) -> Vec<Vec<(Shape, bool)>> {
        let mut sets: Vec<Vec<(Shape, bool)>> = Vec::new();
        for face in explore(model, solid, Filter::OfType(ShapeType::Face)).unwrap() {
            let at = set_of(&face);
            if sets.len() <= at {
                sets.resize(at + 1, Vec::new());
            }
            sets[at].push((face, false));
        }
        sets
    }

    /// Shells are turned by their volumes only where every set is one
    /// whole closed shell: a face standing in a set of its own, as a face
    /// the walks set aside or never read does, turned against its shell or
    /// not, leaves the solid to the probe and the mesh.
    #[test]
    fn shells_are_turned_by_volume_only_where_each_set_is_a_whole_shell() {
        let mut model = Model::new();
        let (solid, _, inner) = block_with_a_void(&mut model);
        let of = |faces: &[Shape], f: &Shape| faces.iter().any(|g| g.node() == f.node());
        let whole = sets_by(&model, &solid, |f| usize::from(of(&inner, f)));
        let found = shells_as_sets(&model, &solid, &whole).unwrap();
        assert!(
            found.is_some_and(|s| s.len() == 1 && s[0].0.len() == 2),
            "two whole shells"
        );

        let aside = inner[2].node();
        let split = sets_by(&model, &solid, |f| {
            if f.node() == aside {
                2
            } else {
                usize::from(of(&inner, f))
            }
        });
        assert!(shells_as_sets(&model, &solid, &split).unwrap().is_none());

        let mut flipped = split.clone();
        flipped[2][0].0 = flipped[2][0].0.reversed();
        flipped[2][0].1 = true;
        assert!(shells_as_sets(&model, &solid, &flipped).unwrap().is_none());

        let mut one = whole.clone();
        let moved: Vec<_> = one.remove(1);
        one[0].extend(moved);
        assert!(shells_as_sets(&model, &solid, &one).unwrap().is_none());
    }

    /// A shell open where a face is missing encloses no volume of its own,
    /// so its faces' flux turns nothing, even where they are a whole set.
    #[test]
    fn an_open_shell_is_not_turned_by_volume() {
        let mut model = Model::new();
        let (_, outer, inner) = block_with_a_void(&mut model);
        let outer = model.add_shell(&outer).unwrap();
        let open = model.add_shell(&inner[1..]).unwrap();
        let solid = model.add_solid(&[outer, open]).unwrap();
        let first: Vec<_> = inner[1..].iter().map(Shape::node).collect();
        let sets = sets_by(&model, &solid, |f| usize::from(first.contains(&f.node())));
        assert!(shells_as_sets(&model, &solid, &sets).unwrap().is_none());
    }

    #[test]
    fn analytic_primitives_measure_exactly_on_their_own_surfaces() {
        // The exact path reports zero deflection and machine-precision
        // numbers: no chord band, no inscribed deficit.
        let mut model = Model::new();
        let pi = core::f64::consts::PI;

        let cylinder = crate::make_cylinder(&mut model, Frame::WORLD, 2.0, 5.0, T).unwrap();
        let props = volume_properties(&model, &cylinder.shape, fine(), T).unwrap();
        assert_eq!(props.deflection, 0.0, "the exact path was taken");
        assert_relative_eq!(props.mass, pi * 4.0 * 5.0, epsilon = 1e-10);
        assert!(props.centre.is_equal(Point::new(0.0, 0.0, 2.5), T));
        // I_zz of a solid cylinder: m r^2 / 2.
        let m = pi * 4.0 * 5.0;
        assert_relative_eq!(props.inertia.rows[2][2], m * 4.0 / 2.0, epsilon = 1e-8);

        let sphere = crate::make_sphere(&mut model, Frame::WORLD, 3.0, T).unwrap();
        let props = volume_properties(&model, &sphere.shape, fine(), T).unwrap();
        assert_eq!(props.deflection, 0.0);
        assert_relative_eq!(props.mass, 4.0 / 3.0 * pi * 27.0, epsilon = 1e-10);
        // I = 2/5 m r^2 about any axis through the centre.
        let m = 4.0 / 3.0 * pi * 27.0;
        assert_relative_eq!(props.inertia.rows[0][0], 0.4 * m * 9.0, epsilon = 1e-8);

        let torus = crate::make_torus(&mut model, Frame::WORLD, 5.0, 1.5, T).unwrap();
        let props = volume_properties(&model, &torus.shape, fine(), T).unwrap();
        assert_eq!(props.deflection, 0.0);
        assert_relative_eq!(props.mass, 2.0 * pi * pi * 5.0 * 1.5 * 1.5, epsilon = 1e-10);

        let cone = crate::make_cone(&mut model, Frame::WORLD, 3.0, 1.0, 4.0, T).unwrap();
        let props = volume_properties(&model, &cone.shape, fine(), T).unwrap();
        assert_eq!(props.deflection, 0.0);
        // A frustum: pi h (R^2 + R r + r^2) / 3.
        assert_relative_eq!(
            props.mass,
            pi * 4.0 * (9.0 + 3.0 + 1.0) / 3.0,
            epsilon = 1e-10
        );

        // Areas ride the same path: a sphere's is 4 pi r^2, exactly.
        let props = surface_properties(&model, &sphere.shape, fine(), T).unwrap();
        assert_eq!(props.deflection, 0.0);
        assert_relative_eq!(props.mass, 4.0 * pi * 9.0, epsilon = 1e-10);
    }

    #[test]
    fn a_box_has_the_volume_centre_and_inertia_a_box_has() {
        // Every number here is one a textbook states, which is the point: the
        // simplex formula is general, and a general formula that gets the one
        // case everybody knows wrong is worth nothing.
        let (dx, dy, dz) = (2.0, 3.0, 4.0);
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (dx, dy, dz), T).unwrap();

        let props = volume_properties(&model, &built.shape, fine(), T).unwrap();
        assert_relative_eq!(props.mass, dx * dy * dz, epsilon = 1e-9);
        assert!(
            props
                .centre
                .is_equal(Point::new(dx / 2.0, dy / 2.0, dz / 2.0), T),
            "the centre of a box is its middle, got {:?}",
            props.centre
        );

        // I_xx = m(dy² + dz²)/12, and so round.
        let m = dx * dy * dz;
        assert_relative_eq!(
            props.inertia.rows[0][0],
            m * dz.mul_add(dz, dy * dy) / 12.0,
            epsilon = 1e-9
        );
        assert_relative_eq!(
            props.inertia.rows[1][1],
            m * dz.mul_add(dz, dx * dx) / 12.0,
            epsilon = 1e-9
        );
        assert_relative_eq!(
            props.inertia.rows[2][2],
            m * dy.mul_add(dy, dx * dx) / 12.0,
            epsilon = 1e-9
        );
        // A box is symmetric about its own axes, so the products vanish.
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            assert_relative_eq!(props.inertia.rows[i][j], 0.0, epsilon = 1e-9);
            assert_relative_eq!(props.inertia.rows[j][i], 0.0, epsilon = 1e-9);
        }
    }

    #[test]
    fn a_box_has_the_area_and_edge_length_a_box_has() {
        let (dx, dy, dz) = (2.0, 3.0, 4.0);
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (dx, dy, dz), T).unwrap();

        let area = surface_properties(&model, &built.shape, fine(), T).unwrap();
        assert_relative_eq!(
            area.mass,
            2.0 * dz.mul_add(dx, dx.mul_add(dy, dy * dz)),
            epsilon = 1e-9
        );
        assert!(
            area.centre
                .is_equal(Point::new(dx / 2.0, dy / 2.0, dz / 2.0), T)
        );

        // Four edges in each direction, counted once each however many faces
        // they bound.
        let length = linear_properties(&model, &built.shape, fine(), T).unwrap();
        assert_relative_eq!(length.mass, 4.0 * (dx + dy + dz), epsilon = 1e-9);
        assert!(
            length
                .centre
                .is_equal(Point::new(dx / 2.0, dy / 2.0, dz / 2.0), T)
        );
    }

    #[test]
    fn the_answer_does_not_depend_on_where_the_shape_sits() {
        // The inertia is about the centre, so translating the box must leave it
        // alone and move only the centre. An inertia accidentally left about
        // the origin would grow with the distance.
        let mut model = Model::new();
        let here = make_box(&mut model, Frame::WORLD, (1.0, 2.0, 3.0), T).unwrap();
        let far = Frame::new(
            Point::new(100.0, -50.0, 25.0),
            Direction::Z,
            Direction::X,
            T,
        )
        .unwrap();
        let there = make_box(&mut model, far, (1.0, 2.0, 3.0), T).unwrap();

        let a = volume_properties(&model, &here.shape, fine(), T).unwrap();
        let b = volume_properties(&model, &there.shape, fine(), T).unwrap();

        assert_relative_eq!(a.mass, b.mass, epsilon = 1e-9);
        assert!(
            b.centre
                .is_equal(a.centre + Vector::new(100.0, -50.0, 25.0), T)
        );
        for i in 0..3 {
            for j in 0..3 {
                assert_relative_eq!(a.inertia.rows[i][j], b.inertia.rows[i][j], epsilon = 1e-6);
            }
        }
    }

    #[test]
    fn a_scaling_placement_scales_the_exact_measures_by_their_powers() {
        // A similarity `p -> s L p + t` carries a volume by `|s|^3` and an
        // area by `s^2`, the centre by the placement itself, and the inertia
        // about it to `|s|^5 L I L^T` (`s^4` for an area). Each shape is
        // still measured on its exact surfaces, so all of it holds to
        // rounding against the closed forms.
        let mut model = Model::new();
        let pi = core::f64::consts::PI;
        let ball = crate::make_sphere(&mut model, Frame::WORLD, 10.0, T)
            .unwrap()
            .shape;
        let block = make_box(&mut model, Frame::WORLD, (1.0, 2.0, 3.0), T)
            .unwrap()
            .shape;
        let drum = crate::make_cylinder(&mut model, Frame::WORLD, 2.0, 5.0, T)
            .unwrap()
            .shape;
        // Volume, area and centre of each, as a textbook states them.
        let shapes = [
            (
                &ball,
                4.0 / 3.0 * pi * 1000.0,
                4.0 * pi * 100.0,
                Point::ORIGIN,
            ),
            (&block, 6.0, 22.0, Point::new(0.5, 1.0, 1.5)),
            (&drum, 20.0 * pi, 28.0 * pi, Point::new(0.0, 0.0, 2.5)),
        ];
        let half = Transform::scaling(Point::ORIGIN, 0.5, T).unwrap();
        let double = Transform::scaling(Point::new(1.0, -2.0, 3.0), 2.0, T).unwrap();
        let turned = Transform::translation(Vector::new(7.0, -3.0, 11.0))
            * Transform::rotation(ogeom_math::Axis::X, 0.7)
            * half;
        let mirrored = Transform::plane_mirror(Point::new(0.0, 4.0, 0.0), Direction::Y) * double;
        let inverted = Transform::scaling(Point::new(2.0, 0.0, 0.0), -0.5, T).unwrap();

        for (shape, volume, area, centre) in shapes {
            let unplaced = [
                volume_properties(&model, shape, fine(), T).unwrap(),
                surface_properties(&model, shape, fine(), T).unwrap(),
            ];
            for placement in [half, double, turned, mirrored, inverted] {
                let placed = crate::place::transformed(&mut model, shape, placement)
                    .unwrap()
                    .shape;
                let s = placement.scale_factor().abs();
                let l = placement.linear();
                let measured = [
                    volume_properties(&model, &placed, fine(), T).unwrap(),
                    surface_properties(&model, &placed, fine(), T).unwrap(),
                ];
                for ((found, before), (power, exact)) in
                    measured.iter().zip(&unplaced).zip([(3, volume), (2, area)])
                {
                    assert_eq!(found.deflection, 0.0, "the exact path was taken");
                    assert_relative_eq!(found.mass, exact * s.powi(power), max_relative = 1e-11);
                    let at = placement.apply(centre);
                    assert!(
                        found.centre.distance(at) <= 1e-10 * (1.0 + at.to_vector().magnitude()),
                        "centre {:?} against {at:?}",
                        found.centre
                    );
                    let expected = l * before.inertia * l.transposed() * s.powi(power + 2);
                    let size = (0..3).map(|i| expected.rows[i][i]).fold(0.0, f64::max);
                    for i in 0..3 {
                        for j in 0..3 {
                            assert!(
                                (found.inertia.rows[i][j] - expected.rows[i][j]).abs()
                                    <= 1e-10 * size,
                                "inertia [{i}][{j}] {} against {}",
                                found.inertia.rows[i][j],
                                expected.rows[i][j]
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn a_part_a_long_way_from_the_origin_keeps_its_precision() {
        // The reason the moments are accumulated about a point on the shape.
        // About the world origin the two terms of the inertia agree to twelve
        // digits at this distance and their difference keeps four, so the answer
        // would come back with a few percent of noise in it, or negative.
        let mut model = Model::new();
        let far = Frame::new(
            Point::new(1.0e6, -2.0e6, 5.0e5),
            Direction::Z,
            Direction::X,
            T,
        )
        .unwrap();
        let built = make_box(&mut model, far, (2.0, 3.0, 4.0), T).unwrap();
        let props = volume_properties(&model, &built.shape, fine(), T).unwrap();

        assert_relative_eq!(props.mass, 24.0, epsilon = 1e-6);
        assert_relative_eq!(
            props.inertia.rows[0][0],
            24.0 * 4.0_f64.mul_add(4.0, 3.0 * 3.0) / 12.0,
            epsilon = 1e-6
        );
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            assert_relative_eq!(props.inertia.rows[i][j], 0.0, epsilon = 1e-6);
        }
    }

    #[test]
    fn moving_the_inertia_off_the_centre_agrees_with_the_parallel_axis_theorem() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
        let props = volume_properties(&model, &built.shape, fine(), T).unwrap();

        // A cube of side a about a face-centre axis: I = m(a²/6 + a²/4).
        let m = 8.0;
        let corner = props.inertia_about(Point::ORIGIN);
        assert_relative_eq!(
            corner.rows[0][0],
            2.0_f64.mul_add(2.0, 2.0 * 2.0).mul_add(m / 12.0, m * 2.0),
            epsilon = 1e-9
        );
        // And about its own centre it is the smallest it can be.
        assert!(corner.rows[0][0] > props.inertia.rows[0][0]);
    }

    #[test]
    fn a_cubes_principal_moments_are_all_the_same() {
        // Full rotational symmetry: every axis is principal, so the three
        // moments must agree. Axes that came back non-orthogonal would mean the
        // solver was handed a non-symmetric tensor, which would itself be a bug.
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
        let props = volume_properties(&model, &built.shape, fine(), T).unwrap();

        let axes = props.principal_axes(T).unwrap();
        let expected = 8.0 * 2.0_f64.mul_add(2.0, 2.0 * 2.0) / 12.0;
        for (moment, _) in &axes {
            assert_relative_eq!(*moment, expected, epsilon = 1e-6);
        }
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            assert_relative_eq!(
                axes[i].1.vector().dot(axes[j].1.vector()),
                0.0,
                epsilon = 1e-9
            );
        }
    }

    #[test]
    fn a_long_box_spins_most_easily_about_its_length() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (10.0, 1.0, 1.0), T).unwrap();
        let props = volume_properties(&model, &built.shape, fine(), T).unwrap();

        let axes = props.principal_axes(T).unwrap();
        // The smallest moment is about the long axis.
        assert!(axes[0].1.vector().x.abs() > 0.99, "got {:?}", axes[0].1);
        assert!(axes[0].0 < axes[1].0 && axes[1].0 <= axes[2].0);

        let along = props.radius_of_gyration(Direction::X).unwrap();
        let across = props.radius_of_gyration(Direction::Y).unwrap();
        assert!(along < across, "{along} should be less than {across}");
    }

    #[test]
    fn a_sphere_converges_on_the_volume_a_sphere_has() {
        // The case a planar-exact implementation would get quietly wrong. The
        // tessellation inscribes the sphere, so the volume comes in under the
        // truth and climbs as the deflection tightens, and the deflection is
        // reported, so a caller can see how far under.
        use crate::build::make_natural_face;
        use ogeom_geom::SphereSurface;
        use ogeom_math::Sphere;

        let radius = 5.0_f64;
        let exact = 4.0 / 3.0 * std::f64::consts::PI * radius.powi(3);
        let mut previous = 0.0;

        for chord in [0.5_f64, 0.1, 0.02] {
            let mut model = Model::new();
            let surface = SphereSurface::new(Sphere::new(Frame::WORLD, radius, T).unwrap());
            let face = make_natural_face(&mut model, surface.into()).unwrap().shape;
            let shell = crate::build::make_shell(&mut model, std::slice::from_ref(&face))
                .unwrap()
                .shape;

            let deflection = Deflection {
                chord,
                ..Deflection::default()
            };
            let props = volume_properties(&model, &shell, deflection, T).unwrap();
            assert_relative_eq!(props.deflection, chord);
            assert!(props.mass < exact, "an inscribed volume cannot exceed it");
            assert!(
                props.mass > previous,
                "tightening the chord lost volume: {} after {previous}",
                props.mass
            );
            // The mesh keeps within the chord of the sphere but need not be
            // symmetric where triangles are added to keep it there: its
            // centre is the sphere's to a hundredth of the chord.
            assert!(
                props.centre.distance(Point::ORIGIN) < chord * 0.01,
                "a sphere's centre is its centre, got {:?}",
                props.centre
            );
            previous = props.mass;
        }
        assert!(
            previous > exact * 0.99,
            "{previous} should be within a percent of {exact}"
        );
    }

    #[test]
    fn an_open_shell_is_refused_rather_than_measured() {
        // Half a boundary encloses nothing, and the divergence theorem applied
        // to it returns a number that looks like a volume and is not one.
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
        let face = explore_unique(&model, &built.shape, ShapeType::Face).unwrap()[0].clone();

        assert!(volume_properties(&model, &face, fine(), T).is_err());
        // Its area, though, is perfectly well defined.
        let area = surface_properties(&model, &face, fine(), T).unwrap();
        assert_relative_eq!(area.mass, 1.0, epsilon = 1e-9);
    }

    #[test]
    fn an_inward_shell_is_refused_rather_than_reported_as_negative() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
        assert!(volume_properties(&model, &built.shape.reversed(), fine(), T).is_err());
    }

    #[test]
    fn a_shape_with_nothing_to_measure_says_so_rather_than_dividing_by_zero() {
        let mut model = Model::new();
        let vertex = model.add_point(Point::ORIGIN);

        for props in [
            volume_properties(&model, &vertex, fine(), T).unwrap(),
            surface_properties(&model, &vertex, fine(), T).unwrap(),
            linear_properties(&model, &vertex, fine(), T).unwrap(),
        ] {
            assert_relative_eq!(props.mass, 0.0);
            assert!(props.centre.is_equal(Point::ORIGIN, T));
            assert!(props.radius_of_gyration(Direction::Z).is_none());
        }
    }

    #[test]
    fn an_unusable_deflection_is_refused() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
        let bad = Deflection {
            chord: -1.0,
            ..Deflection::default()
        };
        assert!(volume_properties(&model, &built.shape, bad, T).is_err());
        assert!(surface_properties(&model, &built.shape, bad, T).is_err());
        assert!(linear_properties(&model, &built.shape, bad, T).is_err());
    }

    /// A face of a cylinder of radius 2 bounded by one rim alone, where the
    /// plane `z = 3 + 15 x` cuts it: one loop winding the chart gives the
    /// chart's loops no region, and the walk falls back to the wire's
    /// middle. In the chart the rim runs a whole turn round and some sixty
    /// along the axis, its ends a period apart, a tenth of its reach: its
    /// middle lies on the rim itself, and says nothing of which side the
    /// face is on. The walk is refused rather than read off it, and the
    /// shell's flags with it.
    #[test]
    fn a_rim_winding_the_chart_gives_no_middle_to_walk_from() {
        use ogeom_geom::{CylinderSurface, EllipseCurve, SurfaceGeometry};
        use ogeom_math::{Cylinder, Ellipse, Frame};
        let (r, k) = (2.0, 15.0);
        let mut model = Model::new();
        let normal = Direction::new(Vector::new(-k, 0.0, 1.0), T).unwrap();
        let major = Direction::new(Vector::new(1.0, 0.0, k), T).unwrap();
        let frame = Frame::new(Point::new(0.0, 0.0, 3.0), normal, major, T).unwrap();
        let ellipse = Ellipse::new(frame, r * k.hypot(1.0), r, T).unwrap();
        let rim = crate::make_edge(
            &mut model,
            EllipseCurve::new(ellipse).into(),
            (0.0, core::f64::consts::TAU),
            T,
        )
        .unwrap()
        .shape;
        let wall: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, r, T).unwrap(), (-50.0, 50.0))
                .unwrap()
                .into();
        let face = crate::make_face_with_pcurves(&mut model, wall, &[vec![rim]], T)
            .unwrap()
            .shape;
        let mut curves = PlacedCurves::default();
        assert!(matches!(
            face_walks(&model, &face, &mut curves, T).unwrap(),
            FaceWalk::Wound
        ));
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod several_solids {
    use super::*;
    use crate::make_box;
    use approx::assert_relative_eq;
    use ogeom_core::Tolerance;
    use ogeom_geom::{PlaneSurface, SurfaceGeometry};
    use ogeom_math::{Axis, Frame, Plane};

    const T: Tolerances = Tolerances::millimetres();

    /// A wedge of a cone, apex up on the z axis: the triangle (0,0,0),
    /// (1,0,0), (0,0,1) turned `angle` about z.
    fn cone_wedge(model: &mut Model, angle: f64) -> Shape {
        let wire = crate::make_polygon(
            model,
            &[
                Point::ORIGIN,
                Point::new(1.0, 0.0, 0.0),
                Point::new(0.0, 0.0, 1.0),
            ],
            true,
            T,
        )
        .unwrap()
        .shape;
        let plane = Plane::new(Frame::new(Point::ORIGIN, Direction::Y, Direction::X, T).unwrap());
        let surface =
            SurfaceGeometry::Plane(PlaneSurface::over(plane, (-5.0, 5.0), (-5.0, 5.0)).unwrap());
        let triangle = crate::make_face(model, surface, &[wire], T).unwrap().shape;
        let axis = Axis {
            location: Point::ORIGIN,
            direction: Direction::Z,
        };
        crate::make_revolution(model, &triangle, axis, angle, T)
            .unwrap()
            .shape
    }

    /// Moves the vertex of `shape` at `at` by `by`, widened to `radius`.
    fn loosen(model: &mut Model, shape: &Shape, at: Point, by: Vector, radius: f64) {
        let vertex = explore_unique(model, shape, ShapeType::Vertex)
            .unwrap()
            .into_iter()
            .find(|v| {
                model
                    .node(v)
                    .and_then(|n| n.data().as_vertex())
                    .is_some_and(|d| d.point.distance(at) <= 1e-9)
            })
            .unwrap();
        model
            .widen(&vertex, Tolerance::new(radius).unwrap())
            .unwrap();
        if let Some(node) = model.node_mut(&vertex)
            && let NodeData::Vertex(data) = node.data_mut()
        {
            data.point = at + by;
        }
    }

    #[test]
    fn two_boxes_apart_take_their_inertia_about_their_joint_centre() {
        // Unit boxes at the origin and at (2, 2, 2): the joint centre is
        // (1.5, 1.5, 1.5), and each box's centre stands d = (1, 1, 1) from
        // it, one way or the other. About its own centre a unit box has
        // diag(1/6); moved by d it gains |d|^2 I - d d^T, which has
        // products of inertia. Both boxes together: 13/3 on the diagonal,
        // -2 off it.
        let mut model = Model::new();
        let place = |model: &mut Model, at: Point| {
            make_box(
                model,
                Frame::new(at, Direction::Z, Direction::X, T).unwrap(),
                (1.0, 1.0, 1.0),
                T,
            )
            .unwrap()
            .shape
        };
        let near = place(&mut model, Point::ORIGIN);
        let far = place(&mut model, Point::new(2.0, 2.0, 2.0));
        let both = crate::make_compound(&mut model, &[near, far])
            .unwrap()
            .shape;
        let props = volume_properties(&model, &both, Deflection::default(), T).unwrap();
        assert_relative_eq!(props.mass, 2.0, epsilon = 1e-12);
        assert!(
            props.centre.distance(Point::new(1.5, 1.5, 1.5)) <= 1e-12,
            "{:?}",
            props.centre
        );
        for (i, row) in props.inertia.rows.iter().enumerate() {
            for (j, &got) in row.iter().enumerate() {
                let want = if i == j { 13.0 / 3.0 } else { -2.0 };
                assert_relative_eq!(got, want, epsilon = 1e-12);
            }
        }
    }

    #[test]
    fn several_solids_measure_the_sum_of_each_measured_alone() {
        // A cone wedge with one face turned against its neighbours, which
        // the closed forms leave to the mesh when asked as flagged, and
        // apart from it a unit box whose corner vertex stands 0.07 above
        // its top within a radius of 0.1. The box's closed forms read its
        // planes and give 1; its mesh is drawn through the loose corner and
        // gives more. Measured together, the wedge sent the box to its mesh
        // too.
        let mut model = Model::new();
        let wedge = cone_wedge(&mut model, 0.05);
        let faces: Vec<Shape> = explore(&model, &wedge, Filter::OfType(ShapeType::Face))
            .unwrap()
            .into_iter()
            .enumerate()
            .map(|(i, f)| if i == 1 { f.reversed() } else { f })
            .collect();
        let shell = crate::make_shell(&mut model, &faces).unwrap().shape;
        let wedge = crate::make_solid(&mut model, &[shell]).unwrap().shape;
        let block = make_box(
            &mut model,
            Frame::new(Point::new(3.0, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap(),
            (1.0, 1.0, 1.0),
            T,
        )
        .unwrap()
        .shape;
        loosen(
            &mut model,
            &block,
            Point::new(4.0, 1.0, 1.0),
            Vector::new(0.0, 0.0, 0.07),
            0.1,
        );
        let both = crate::make_compound(&mut model, &[wedge.clone(), block.clone()])
            .unwrap()
            .shape;
        let flagged =
            |s: &Shape| volume_as_flagged(&model, s, Deflection::default(), None, T).unwrap();
        let probed = |s: &Shape| volume_properties(&model, s, Deflection::default(), T).unwrap();
        // The wedge is a twentieth of a radian of the unit cone: 0.05 / 6.
        let closed = 1.0 + 0.05 / 6.0;
        for measure in [&flagged as &dyn Fn(&Shape) -> MassProperties, &probed] {
            let (w, b, all) = (measure(&wedge), measure(&block), measure(&both));
            assert_relative_eq!(b.mass, 1.0, epsilon = 1e-12);
            // The sum of the two, to rounding.
            assert_relative_eq!(all.mass, w.mass + b.mass, epsilon = 1e-12);
            let centre = Point::ORIGIN
                + ((w.centre - Point::ORIGIN) * w.mass + (b.centre - Point::ORIGIN) * b.mass)
                    * (1.0 / all.mass);
            assert!(all.centre.distance(centre) <= 1e-12, "{:?}", all.centre);
            // The closed form, to the wedge's mesh where it is meshed.
            assert_relative_eq!(all.mass, closed, epsilon = 1e-5);
        }
    }
}
