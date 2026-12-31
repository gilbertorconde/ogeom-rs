//! Primitive solids.
//!
//! Built from numbers rather than from existing topology, so their history has
//! nothing to report, but their *provenance* very much does. Each face gets a
//! role naming which face of the primitive it is ([`roles`]), so a reference to
//! "the top of that box" survives the box being rebuilt at a different size.
//! Without it the reference would be to a handle that no longer exists.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use ogeom_core::{OgeomResult, Role, Tolerances, ogeom_bail};
use ogeom_geom::{
    CircleCurve, Curve, LineCurve, PlanarCurve, PlaneSurface, SphereSurface, Surface,
};
use ogeom_math::{
    Circle, Cone, Cylinder, Direction, Direction2, Frame, Plane, Point, Point2, Sphere, Torus,
};
use ogeom_topo::{Model, Shape, ShapeType};

use crate::build::{make_edge_between, make_face_on, make_shell, make_wire};
use crate::history::Built;
use ogeom_topo::{EdgeData, VertexData};

/// Roles naming which part of a primitive an entity is.
pub mod roles {
    use ogeom_core::Role;

    /// The face at the low end of the frame's `x` axis.
    pub const FACE_MIN_X: Role = Role::op_defined(10);
    /// The face at the high end of the frame's `x` axis.
    pub const FACE_MAX_X: Role = Role::op_defined(11);
    /// The face at the low end of the frame's `y` axis.
    pub const FACE_MIN_Y: Role = Role::op_defined(12);
    /// The face at the high end of the frame's `y` axis.
    pub const FACE_MAX_Y: Role = Role::op_defined(13);
    /// The face at the low end of the frame's `z` axis.
    pub const FACE_MIN_Z: Role = Role::op_defined(14);
    /// The face at the high end of the frame's `z` axis.
    pub const FACE_MAX_Z: Role = Role::op_defined(15);
    /// The face swept around the frame's `z` axis: a cylinder's side, a
    /// sphere's whole surface, a cone's flank.
    pub const FACE_LATERAL: Role = Role::op_defined(16);
}

/// The eight corners of a box, indexed so that bit 0 is `x`, bit 1 is `y` and
/// bit 2 is `z`.
const CORNERS: [(usize, usize, usize); 8] = [
    (0, 0, 0),
    (1, 0, 0),
    (1, 1, 0),
    (0, 1, 0),
    (0, 0, 1),
    (1, 0, 1),
    (1, 1, 1),
    (0, 1, 1),
];

/// The twelve edges, as corner index pairs in a canonical direction.
const EDGES: [(usize, usize); 12] = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 0), // bottom ring
    (4, 5),
    (5, 6),
    (6, 7),
    (7, 4), // top ring
    (0, 4),
    (1, 5),
    (2, 6),
    (3, 7), // verticals
];

/// The six faces, each as four corner indices wound counter-clockwise *seen
/// from outside*, which is what makes every face normal point outward and the
/// shell consistently oriented.
///
/// Getting a winding backwards produces a solid that is inside out along one
/// face. Nothing about the geometry says so; the first thing to notice is a
/// volume that comes out negative, or a boolean that keeps the wrong side.
const FACES: [([usize; 4], Role); 6] = [
    ([0, 3, 2, 1], roles::FACE_MIN_Z),
    ([4, 5, 6, 7], roles::FACE_MAX_Z),
    ([0, 1, 5, 4], roles::FACE_MIN_Y),
    ([2, 3, 7, 6], roles::FACE_MAX_Y),
    ([0, 4, 7, 3], roles::FACE_MIN_X),
    ([1, 2, 6, 5], roles::FACE_MAX_X),
];

/// A right-handed frame on `frame`'s origin and `z`, its `x` kept: the
/// same axis for a solid round it, turning the other way. A mirrored
/// (left-handed) frame is built on this one, and the solid is the same
/// point set with its faces looking out.
fn right_handed_about_z(frame: Frame, tol: Tolerances) -> OgeomResult<Frame> {
    if frame.handedness() == ogeom_math::Handedness::Right {
        return Ok(frame);
    }
    Frame::new(frame.origin(), frame.z(), frame.x(), tol)
}

/// For a mirrored (left-handed) frame, the same frame with `x` and `y`
/// exchanged, which is right-handed and spans the same corner: a box or a
/// wedge laid out on it, with its `x` and `y` sizes exchanged, is the same
/// solid. `None` for a right-handed frame.
fn exchanged_xy(frame: Frame, tol: Tolerances) -> OgeomResult<Option<Frame>> {
    if frame.handedness() == ogeom_math::Handedness::Right {
        return Ok(None);
    }
    Ok(Some(Frame::from_axes(
        frame.origin(),
        frame.y(),
        frame.x(),
        frame.z(),
        tol,
    )?))
}

/// Build an axis-aligned box in `frame`, spanning `size` along each of its
/// axes from the frame's origin.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if any dimension
/// is not finite and positive.
pub fn make_box(
    model: &mut Model,
    frame: Frame,
    size: (f64, f64, f64),
    tol: Tolerances,
) -> OgeomResult<Built> {
    let (dx, dy, dz) = size;
    for (name, value) in [("x", dx), ("y", dy), ("z", dz)] {
        if !value.is_finite() || value <= tol.confusion() {
            ogeom_bail!(
                Construction,
                "box {name} size {value} must be finite and positive"
            );
        }
    }
    if let Some(exchanged) = exchanged_xy(frame, tol)? {
        let corner_points: Vec<Point> = CORNERS
            .iter()
            .map(|&(i, j, k)| {
                #[allow(clippy::cast_precision_loss)]
                let local = Point::new(i as f64 * dy, j as f64 * dx, k as f64 * dz);
                exchanged.to_world(local)
            })
            .collect();
        model.begin_operation();
        return box_like_named(model, &corner_points, true, tol);
    }
    model.begin_operation();

    let extent = [dx, dy, dz];
    let corner_points: Vec<Point> = CORNERS
        .iter()
        .map(|&(i, j, k)| {
            #[allow(clippy::cast_precision_loss)]
            let local = [
                i as f64 * extent[0],
                j as f64 * extent[1],
                k as f64 * extent[2],
            ];
            frame.to_world(Point::new(local[0], local[1], local[2]))
        })
        .collect();

    box_like(model, &corner_points, tol)
}

/// `length` as a share of a millimetre, one at a millimetre or more: the
/// guards below read a solid a millimetre across or more by fixed areas
/// and volumes, and a smaller one by its heights, so a solid a few
/// micrometres across is not taken for a flat one.
fn under_a_millimetre(length: f64, tol: Tolerances) -> f64 {
    let millimetre = 1.0 / tol.unit();
    length.min(millimetre) / millimetre
}

/// Whether `volume`, spanned by `points`, is not a volume: not finite, or
/// at most a slab one confusion distance thick across the square of the
/// diagonal of the points' box, the square taken no larger than a
/// millimetre. Signed volumes are read by their size; `encloses_nothing`
/// reads one that must face out.
fn spans_nothing(volume: f64, points: &[Point], tol: Tolerances) -> bool {
    !volume.is_finite() || encloses_nothing(volume.abs(), points, tol)
}

/// Whether the signed `volume` faces over `points` enclose is not a volume
/// facing out: negative, or at most a slab one confusion distance thick
/// across the square of the diagonal of the points' box, the square taken
/// no larger than a millimetre.
fn encloses_nothing(volume: f64, points: &[Point], tol: Tolerances) -> bool {
    let span = ogeom_math::Aabb::of_points(points).diagonal();
    volume.is_nan() || volume <= tol.confusion() * under_a_millimetre(span, tol).powi(2)
}

/// A parallelepiped: the solid spanned at `origin` by three edge vectors.
///
/// A box whose edges need not be square to each other: a corner tool's
/// block at an oblique vertex, a sheared block to stand one on. The three
/// vectors may come in either handedness; the layout is wound so the faces
/// look outward whichever way they came.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a
/// vector is not finite or the three are coplanar.
pub fn make_parallelepiped(
    model: &mut Model,
    origin: Point,
    edges: [ogeom_math::Vector; 3],
    tol: Tolerances,
) -> OgeomResult<Built> {
    let volume = edges[0].cross(edges[1]).dot(edges[2]);
    let [ea, eb, ec] = edges;
    let corners = [
        origin,
        origin + ea,
        origin + eb,
        origin + ec,
        origin + ea + eb,
        origin + ea + ec,
        origin + eb + ec,
        origin + ea + eb + ec,
    ];
    if spans_nothing(volume, &corners, tol) {
        ogeom_bail!(
            Construction,
            "a parallelepiped needs three edges that span a volume"
        );
    }
    let [a, b, c] = if volume > 0.0 {
        edges
    } else {
        [edges[1], edges[0], edges[2]]
    };
    model.begin_operation();
    let corner_points: Vec<Point> = CORNERS
        .iter()
        .map(|&(i, j, k)| {
            #[allow(clippy::cast_precision_loss)]
            let at = origin + a * (i as f64) + b * (j as f64) + c * (k as f64);
            at
        })
        .collect();
    box_like(model, &corner_points, tol)
}

/// A hexahedron: the solid on eight corners laid out like a box's, whose
/// six faces are planar. The corners come in a box's order: the four of
/// the bottom face counter-clockwise from the origin corner (`(0,0,0)`,
/// `(1,0,0)`, `(1,1,0)`, `(0,1,0)`), then the four above them in the same
/// order.
///
/// A box and a parallelepiped are the square and sheared cases; a corner
/// tool's block at an oblique vertex, bounded by the three host planes and
/// three planes through the ball's centre, is the general one. Each face's
/// four corners must be coplanar; a corner off its face's plane is refused.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a
/// corner is not finite, a face's four corners are not coplanar, or the
/// corners span no volume.
pub fn make_hexahedron(
    model: &mut Model,
    corners: [Point; 8],
    tol: Tolerances,
) -> OgeomResult<Built> {
    for (face, _) in FACES {
        let [a, b, c, d] = [
            corners[face[0]],
            corners[face[1]],
            corners[face[2]],
            corners[face[3]],
        ];
        let n = (b - a).cross(c - a);
        let m = n.magnitude();
        let side = ogeom_math::Aabb::of_points(&[a, b, c, d]).diagonal();
        if !m.is_finite() || m <= tol.confusion() * under_a_millimetre(side, tol) {
            ogeom_bail!(Construction, "a hexahedron's face has no area");
        }
        let off = ((d - a).dot(n) / m).abs();
        if off > tol.confusion() * 10.0 {
            ogeom_bail!(
                Construction,
                "a hexahedron's face is not planar; its fourth corner sits {off} off"
            );
        }
    }
    let volume = (corners[1] - corners[0])
        .cross(corners[3] - corners[0])
        .dot(corners[4] - corners[0]);
    if spans_nothing(volume, &corners, tol) {
        ogeom_bail!(Construction, "a hexahedron's corners span no volume");
    }
    // Wound like a parallelepiped: the first two edges swapped when the
    // three come left-handed, so the faces look outward either way.
    let ordered: Vec<Point> = if volume > 0.0 {
        corners.to_vec()
    } else {
        CORNERS
            .iter()
            .map(|&(i, j, k)| {
                let at = CORNERS.iter().position(|&c| c == (j, i, k)).unwrap_or(0);
                corners[at]
            })
            .collect()
    };
    model.begin_operation();
    box_like(model, &ordered, tol)
}

/// A convex solid from planar rings over shared points.
///
/// `rings` name the faces, each a loop of indices into `points` in either
/// winding: the builder winds every ring outward itself, judged against the
/// centroid of all the points, which is what makes the solid's convexity a
/// requirement rather than a courtesy. Every ring must be planar, and every
/// edge (a pair of consecutive points on a ring) must be shared by exactly
/// two rings, or the shell would not close. The corner tool's block at an
/// N-edged vertex is one: the N host planes and, through the ball's centre,
/// the N planes square to the edges.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a
/// point is not finite, a ring names fewer than three points or a point out
/// of range, a ring is not planar, an edge is not shared by exactly two
/// rings, or the rings span no volume.
pub fn make_polyhedron(
    model: &mut Model,
    points: &[Point],
    rings: &[Vec<usize>],
    tol: Tolerances,
) -> OgeomResult<Built> {
    if points.len() < 4 || rings.len() < 4 {
        ogeom_bail!(
            Construction,
            "a polyhedron has at least four points and four faces"
        );
    }
    if points
        .iter()
        .any(|p| !p.to_vector().magnitude().is_finite())
    {
        ogeom_bail!(Construction, "a polyhedron's point is not finite");
    }
    let mut centroid = ogeom_math::Vector::ZERO;
    for p in points {
        centroid += p.to_vector();
    }
    let centroid =
        Point::ORIGIN + centroid / f64::from(u32::try_from(points.len()).unwrap_or(u32::MAX));
    let mut wound: Vec<Vec<usize>> = Vec::with_capacity(rings.len());
    let mut uses: ogeom_core::FastMap<(usize, usize), usize> = ogeom_core::FastMap::default();
    for ring in rings {
        if ring.len() < 3 {
            ogeom_bail!(
                Construction,
                "a polyhedron's face has fewer than three corners"
            );
        }
        if ring.iter().any(|&i| i >= points.len()) {
            ogeom_bail!(
                Construction,
                "a polyhedron's face names a point it does not have"
            );
        }
        let a = points[ring[0]];
        let n = ring_normal(points, ring);
        let m = n.magnitude();
        let perimeter: f64 = (0..ring.len())
            .map(|i| points[ring[i]].distance(points[ring[(i + 1) % ring.len()]]))
            .sum();
        if !m.is_finite() || m <= tol.confusion() * perimeter {
            ogeom_bail!(Construction, "a polyhedron's face has no area");
        }
        let n = n / m;
        let mut mid = ogeom_math::Vector::ZERO;
        for &i in ring {
            let off = (points[i] - a).dot(n).abs();
            if off > tol.confusion() * 10.0 {
                ogeom_bail!(
                    Construction,
                    "a polyhedron's face is not planar; a corner sits {off} off"
                );
            }
            mid += points[i].to_vector();
        }
        let mid = Point::ORIGIN + mid / f64::from(u32::try_from(ring.len()).unwrap_or(u32::MAX));
        let outward = n.dot(mid - centroid) > 0.0;
        // Reversed about its first point, so the ring's chart keeps the
        // origin it was named with.
        let ring: Vec<usize> = if outward {
            ring.clone()
        } else {
            std::iter::once(ring[0])
                .chain(ring[1..].iter().rev().copied())
                .collect()
        };
        for step in 0..ring.len() {
            let (from, to) = (ring[step], ring[(step + 1) % ring.len()]);
            if from == to {
                ogeom_bail!(Construction, "a polyhedron's face repeats a corner");
            }
            *uses.entry((from.min(to), from.max(to))).or_insert(0) += 1;
        }
        wound.push(ring);
    }
    if let Some((edge, count)) = uses.iter().find(|(_, count)| **count != 2) {
        ogeom_bail!(
            Construction,
            "a polyhedron's edge {edge:?} is used by {count} faces, not two; the shell would not close"
        );
    }
    // The volume by divergence over the outward rings: none, and the rings
    // are flat or their windings disagree.
    let mut volume = 0.0;
    for ring in &wound {
        let a = points[ring[0]];
        for step in 1..ring.len() - 1 {
            let (b, c) = (points[ring[step]], points[ring[step + 1]]);
            volume += (a - centroid).dot((b - centroid).cross(c - centroid));
        }
    }
    if encloses_nothing(volume / 6.0, points, tol) {
        ogeom_bail!(Construction, "a polyhedron's faces span no volume");
    }
    let borrowed: Vec<&[usize]> = wound.iter().map(Vec::as_slice).collect();
    model.begin_operation();
    faceted_solid(model, points, &borrowed, tol)
}

/// A planar ring's normal by Newell's sum, twice its area long: the whole
/// ring's winding, whatever its first corners (collinear, or a reflex turn
/// of a concave ring) would say.
fn ring_normal(points: &[Point], ring: &[usize]) -> ogeom_math::Vector {
    let mut n = ogeom_math::Vector::ZERO;
    let a = points[ring[0]];
    for step in 1..ring.len() - 1 {
        n += (points[ring[step]] - a).cross(points[ring[step + 1]] - a);
    }
    n
}

/// Build a solid from eight corners laid out like [`CORNERS`], with the six
/// faces of [`FACES`].
///
/// A box and a wedge differ only in where the corners are: both have the same
/// eight, the same twelve edges and the same six planar faces. Sharing the
/// construction is what keeps the two from drifting apart in their winding,
/// their roles or their pcurves.
fn box_like(model: &mut Model, corner_points: &[Point], tol: Tolerances) -> OgeomResult<Built> {
    box_like_named(model, corner_points, false, tol)
}

/// [`box_like`], its `x` and `y` faces' roles swapped where `swap_xy`: a
/// box laid out in a mirrored frame is built with the frame's `x` and `y`
/// exchanged, and its faces keep the names the caller's frame gives them.
fn box_like_named(
    model: &mut Model,
    corner_points: &[Point],
    swap_xy: bool,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let vertices: Vec<Shape> = corner_points
        .iter()
        .map(|p| model.add_vertex(ogeom_topo::VertexData::new_in(*p, tol)))
        .collect();

    // One edge per pair, shared by the two faces that meet along it. Building
    // an edge per face instead would leave every edge used once, and the shell
    // would not close.
    let mut edges = Vec::with_capacity(EDGES.len());
    for &(from, to) in &EDGES {
        let curve: Curve = LineCurve::segment(corner_points[from], corner_points[to], tol)?.into();
        let length = corner_points[from].distance(corner_points[to]);
        edges.push(
            make_edge_between(
                model,
                curve,
                (0.0, length),
                &vertices[from],
                &vertices[to],
                tol,
            )?
            .shape,
        );
    }

    let mut faces = Vec::with_capacity(FACES.len());
    for (corners, role) in FACES {
        let plane = face_plane(corner_points, corners, tol)?;
        // One id for this face's surface, shared by the face and by every
        // pcurve on it. Registering it per pcurve would give each its own id,
        // and the face would find no pcurve on itself.
        let surface = model
            .geometry_mut()
            .add_surface(PlaneSurface::new(plane).into());
        let mut ring = Vec::with_capacity(4);
        for step in 0..4 {
            let (from, to) = (corners[step], corners[(step + 1) % 4]);
            let (index, forward) = find_edge(from, to)?;
            ring.push(if forward {
                edges[index].clone()
            } else {
                edges[index].reversed()
            });

            // The pcurve follows the edge's own parameterization, not the
            // face's traversal of it, so the two representations agree on what
            // a parameter means. Following the traversal instead would leave a
            // reversed edge's pcurve running backwards against its curve.
            let (canonical_from, canonical_to) = EDGES[index];
            attach_plane_pcurve(
                model,
                &edges[index],
                &plane,
                surface,
                corner_points[canonical_from],
                corner_points[canonical_to],
                tol,
            )?;
        }

        let wire = make_wire(model, &ring, tol)?.shape;
        let face = make_face_on(model, surface, std::slice::from_ref(&wire), tol)?.shape;
        let role = if swap_xy {
            match role {
                r if r == roles::FACE_MIN_X => roles::FACE_MIN_Y,
                r if r == roles::FACE_MAX_X => roles::FACE_MAX_Y,
                r if r == roles::FACE_MIN_Y => roles::FACE_MIN_X,
                r if r == roles::FACE_MAX_Y => roles::FACE_MAX_X,
                r => r,
            }
        } else {
            role
        };
        model.set_derived(&face, &[], role)?;
        faces.push(face);
    }

    let shell = make_shell(model, &faces)?.shape;
    let solid = outward_solid(model, &shell)?;
    Ok(Built::from_nothing(solid))
}

/// A solid from explicit planar rings over shared corners.
///
/// The generalization `box_like` is a special case of: vertices per corner,
/// one edge per corner pair shared by both faces that meet along it, each
/// ring wound counter-clockwise seen from outside. Every ring must be
/// planar; the collapsed wedges are, by construction.
fn faceted_solid(
    model: &mut Model,
    points: &[Point],
    rings: &[&[usize]],
    tol: Tolerances,
) -> OgeomResult<Built> {
    let loops: Vec<Vec<&[usize]>> = rings.iter().map(|ring| vec![*ring]).collect();
    let faces = faceted_faces(model, points, &loops, &[], false, tol)?;
    let shell = make_shell(model, &faces)?.shape;
    let solid = outward_solid(model, &shell)?;
    Ok(Built::from_nothing(solid))
}

/// A solid from planar rings over shared points, each ring already wound
/// counter-clockwise seen from outside, and its faces in the rings' order.
///
/// Unlike [`make_polyhedron`] the solid need not be convex: the winding is
/// the caller's, and is checked rather than judged. A ring given a plane in
/// `planes` (by index; missing or `None` for none) is built on that plane
/// where its normal faces the way the ring does, so a face rebuilt from one
/// keeps its surface and its chart. Every edge lies on a line running on
/// past its ends, so a later operation may carry it on. Every ring must be
/// planar and name at least three distinct points, every edge (a pair of
/// consecutive points on a ring) must be walked once each way by exactly
/// two rings, and the rings must enclose a volume.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a
/// point is not finite, a ring is short, names a point out of range or
/// repeats one in turn, a ring is not planar, an edge is not walked once
/// each way, or the rings enclose no volume.
pub fn make_faceted_solid(
    model: &mut Model,
    points: &[Point],
    rings: &[Vec<usize>],
    planes: &[Option<Plane>],
    tol: Tolerances,
) -> OgeomResult<(Built, Vec<Shape>)> {
    let loops: Vec<Vec<&[usize]>> = rings.iter().map(|ring| vec![ring.as_slice()]).collect();
    faceted_solid_from_loops(model, points, &loops, planes, tol)
}

/// [`make_faceted_solid`] with faces holding holes: each face its outer ring,
/// wound counter-clockwise seen from outside, then a ring per hole, wound
/// clockwise seen from outside, every ring of a face on its one plane. A
/// face's plane in `planes` and the errors are as there, every ring of the
/// face counted; a hole names at least three distinct points too.
///
/// # Errors
///
/// As [`make_faceted_solid`].
pub fn make_faceted_solid_with_holes(
    model: &mut Model,
    points: &[Point],
    faces: &[Vec<Vec<usize>>],
    planes: &[Option<Plane>],
    tol: Tolerances,
) -> OgeomResult<(Built, Vec<Shape>)> {
    let loops: Vec<Vec<&[usize]>> = faces
        .iter()
        .map(|face| face.iter().map(Vec::as_slice).collect())
        .collect();
    faceted_solid_from_loops(model, points, &loops, planes, tol)
}

/// The solid of [`make_faceted_solid_with_holes`], each face its rings.
fn faceted_solid_from_loops(
    model: &mut Model,
    points: &[Point],
    faces: &[Vec<&[usize]>],
    planes: &[Option<Plane>],
    tol: Tolerances,
) -> OgeomResult<(Built, Vec<Shape>)> {
    if faces.len() < 4
        || faces.iter().any(Vec::is_empty)
        || points
            .iter()
            .any(|p| !p.to_vector().magnitude().is_finite())
    {
        ogeom_bail!(
            Construction,
            "a faceted solid has at least four faces over finite points"
        );
    }
    let mut walked: ogeom_core::FastMap<(usize, usize), usize> = ogeom_core::FastMap::default();
    let mut volume = 0.0;
    let origin = points[faces[0][0][0]];
    for face in faces {
        for ring in face {
            if ring.len() < 3 || ring.iter().any(|&i| i >= points.len()) {
                ogeom_bail!(
                    Construction,
                    "a faceted solid's face names fewer than three points or one it does not have"
                );
            }
        }
        let outer = face[0];
        let n = ring_normal(points, outer);
        let m = n.magnitude();
        let perimeter: f64 = (0..outer.len())
            .map(|i| points[outer[i]].distance(points[outer[(i + 1) % outer.len()]]))
            .sum();
        if !m.is_finite() || m <= tol.confusion() * perimeter {
            ogeom_bail!(Construction, "a faceted solid's face has no area");
        }
        let n = n / m;
        let a = points[outer[0]];
        for ring in face {
            for step in 0..ring.len() {
                let (from, to) = (ring[step], ring[(step + 1) % ring.len()]);
                if from == to {
                    ogeom_bail!(Construction, "a faceted solid's face repeats a corner");
                }
                let off = (points[from] - a).dot(n).abs();
                if off > tol.confusion() * 10.0 {
                    ogeom_bail!(
                        Construction,
                        "a faceted solid's face is not planar; a corner sits {off} off"
                    );
                }
                *walked.entry((from, to)).or_insert(0) += 1;
            }
            let r0 = points[ring[0]];
            for step in 1..ring.len() - 1 {
                let (b, c) = (points[ring[step]], points[ring[step + 1]]);
                volume += (r0 - origin).dot((b - origin).cross(c - origin));
            }
        }
    }
    if let Some(((from, to), _)) = walked
        .iter()
        .find(|((from, to), count)| **count != 1 || walked.get(&(*to, *from)) != Some(&1))
    {
        ogeom_bail!(
            Construction,
            "a faceted solid's edge from point {from} to {to} is not walked once each way; \
             the shell would not close or its faces disagree in winding"
        );
    }
    if encloses_nothing(volume / 6.0, points, tol) {
        ogeom_bail!(Construction, "a faceted solid's faces enclose no volume");
    }
    model.begin_operation();
    let faces = faceted_faces(model, points, faces, planes, true, tol)?;
    let shell = make_shell(model, &faces)?.shape;
    let solid = outward_solid(model, &shell)?;
    Ok((Built::from_nothing(solid), faces))
}

/// The faces of [`faceted_solid`], in the rings' order: each on its plane
/// in `planes` where one is given and faces the ring's way, its edges on
/// lines running on past their ends where `open_lines`, else on segments.
fn faceted_faces(
    model: &mut Model,
    points: &[Point],
    faces_rings: &[Vec<&[usize]>],
    planes: &[Option<Plane>],
    open_lines: bool,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let vertices: Vec<Shape> = points
        .iter()
        .map(|p| model.add_vertex(ogeom_topo::VertexData::new_in(*p, tol)))
        .collect();
    let mut edge_of: ogeom_core::FastMap<(usize, usize), Shape> = ogeom_core::FastMap::default();
    let mut faces = Vec::with_capacity(faces_rings.len());
    for (index, loops) in faces_rings.iter().enumerate() {
        let ring_corners = loops[0];
        let origin = points[ring_corners[0]];
        // The normal is twice the ring's area long: a ring whose area is
        // more than a confusion distance times its perimeter faces a way
        // however small it is.
        let twice_area = ring_normal(points, ring_corners);
        let perimeter: f64 = (0..ring_corners.len())
            .map(|i| {
                points[ring_corners[i]].distance(points[ring_corners[(i + 1) % ring_corners.len()]])
            })
            .sum();
        let normal = if twice_area.magnitude() > tol.confusion() * perimeter {
            Direction::from_ratios(twice_area)?
        } else {
            Direction::new(twice_area, tol)?
        };
        let given = planes
            .get(index)
            .copied()
            .flatten()
            .filter(|p| p.frame().z().vector().dot(normal.vector()) > 0.0);
        let plane = match given {
            Some(plane) => plane,
            None => {
                let x = Direction::new(points[ring_corners[1]] - origin, tol)?;
                Plane::new(Frame::new(origin, normal, x, tol)?)
            }
        };
        let surface = model
            .geometry_mut()
            .add_surface(PlaneSurface::new(plane).into());
        let mut wires = Vec::with_capacity(loops.len());
        for ring_corners in loops {
            let mut ring = Vec::with_capacity(ring_corners.len());
            for step in 0..ring_corners.len() {
                let (from, to) = (
                    ring_corners[step],
                    ring_corners[(step + 1) % ring_corners.len()],
                );
                let key = (from.min(to), from.max(to));
                let edge = match edge_of.get(&key) {
                    Some(edge) => edge.clone(),
                    None => {
                        let curve: Curve = if open_lines {
                            let axis = ogeom_math::Axis::new(
                                points[key.0],
                                Direction::new(points[key.1] - points[key.0], tol)?,
                            );
                            LineCurve::new(axis).into()
                        } else {
                            LineCurve::segment(points[key.0], points[key.1], tol)?.into()
                        };
                        let length = points[key.0].distance(points[key.1]);
                        let edge = make_edge_between(
                            model,
                            curve,
                            (0.0, length),
                            &vertices[key.0],
                            &vertices[key.1],
                            tol,
                        )?
                        .shape;
                        edge_of.insert(key, edge.clone());
                        edge
                    }
                };
                // The pcurve follows the edge's own parameterization (its
                // canonical low-to-high corner order), not the ring's traversal.
                attach_plane_pcurve(
                    model,
                    &edge,
                    &plane,
                    surface,
                    points[key.0],
                    points[key.1],
                    tol,
                )?;
                ring.push(if from == key.0 { edge } else { edge.reversed() });
            }
            wires.push(make_wire(model, &ring, tol)?.shape);
        }
        faces.push(make_face_on(model, surface, &wires, tol)?.shape);
    }
    Ok(faces)
}

/// The solid bounded by a primitive's one shell.
///
/// Every primitive winds its faces to look out of the volume they bound
/// (a mirrored frame is made right-handed first), so the shell is put
/// together as built: the probe [`make_solid`](crate::make_solid) runs for
/// a shell facing in would mesh it only to find it facing out.
fn outward_solid(model: &mut Model, shell: &Shape) -> OgeomResult<Shape> {
    model.add_solid(std::slice::from_ref(shell))
}

/// The plane of a box face, with its normal pointing outward.
fn face_plane(points: &[Point], corners: [usize; 4], tol: Tolerances) -> OgeomResult<Plane> {
    let origin = points[corners[0]];
    // The winding is counter-clockwise seen from outside, so the right-hand
    // rule over the first three corners gives the outward normal.
    let normal = Direction::from_cross(
        points[corners[1]] - origin,
        points[corners[2]] - points[corners[1]],
        tol,
    )?;
    let x = Direction::new(points[corners[1]] - origin, tol)?;
    Ok(Plane::new(Frame::new(origin, normal, x, tol)?))
}

/// Attach a line pcurve running between two points, expressed in a plane's
/// parameter space.
fn attach_plane_pcurve(
    model: &mut Model,
    edge: &Shape,
    plane: &Plane,
    surface: ogeom_topo::SurfaceId,
    from: Point,
    to: Point,
    tol: Tolerances,
) -> OgeomResult<()> {
    let local = |p: Point| {
        let l = plane.frame().to_local(p);
        Point2::new(l.x, l.y)
    };
    let (a, b) = (local(from), local(to));
    let pcurve: PlanarCurve = ogeom_geom::Line2d::segment(a, b, tol)?.into();
    crate::build::attach_pcurve(
        model,
        edge,
        pcurve,
        surface,
        ogeom_topo::Location::identity(),
        (0.0, a.distance(b)),
    )
}

/// Find the canonical edge joining two corners, and whether it runs that way.
fn find_edge(from: usize, to: usize) -> OgeomResult<(usize, bool)> {
    for (index, &(a, b)) in EDGES.iter().enumerate() {
        if a == from && b == to {
            return Ok((index, true));
        }
        if a == to && b == from {
            return Ok((index, false));
        }
    }
    ogeom_bail!(
        Construction,
        "corners {from} and {to} are not joined by a box edge"
    )
}

/// Build a cylinder in `frame`: `radius` about its `z`, `height` along it.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if either
/// dimension is not finite and positive.
pub fn make_cylinder(
    model: &mut Model,
    frame: Frame,
    radius: f64,
    height: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    check_size("cylinder radius", radius, tol)?;
    check_size("cylinder height", height, tol)?;
    let frame = right_handed_about_z(frame, tol)?;
    model.begin_operation();

    let top_frame = raised(frame, height, tol)?;
    let bottom_circle = Circle::new(frame, radius, tol)?;
    let top_circle = Circle::new(top_frame, radius, tol)?;

    // One vertex on each rim, where the seam meets it. A full circle has to be
    // bounded somewhere or it cannot join a wire, and putting the bound on the
    // seam is what lets the lateral face close.
    let low = model.add_vertex(VertexData::new_in(rim_point(bottom_circle), tol));
    let high = model.add_vertex(VertexData::new_in(rim_point(top_circle), tol));

    let bottom_edge = full_circle_edge(model, bottom_circle, &low, tol)?;
    let top_edge = full_circle_edge(model, top_circle, &high, tol)?;
    let seam = make_edge_between(
        model,
        LineCurve::segment(rim_point(bottom_circle), rim_point(top_circle), tol)?.into(),
        (0.0, height),
        &low,
        &high,
        tol,
    )?
    .shape;

    let lateral_id = model.geometry_mut().add_surface(
        ogeom_geom::CylinderSurface::new(Cylinder::new(frame, radius, tol)?, (0.0, height))?.into(),
    );
    let lateral = rectangle_face(
        model,
        lateral_id,
        (TAU, height),
        [&bottom_edge, &top_edge, &seam],
        tol,
    )?;
    model.set_derived(&lateral, &[], roles::FACE_LATERAL)?;

    let bottom = cap_face(model, frame, false, &bottom_edge, bottom_circle, tol)?;
    model.set_derived(&bottom, &[], roles::FACE_MIN_Z)?;
    let top = cap_face(model, top_frame, true, &top_edge, top_circle, tol)?;
    model.set_derived(&top, &[], roles::FACE_MAX_Z)?;

    let shell = make_shell(model, &[lateral, bottom, top])?.shape;
    let solid = outward_solid(model, &shell)?;
    Ok(Built::from_nothing(solid))
}

/// Build a sphere of `radius` centred at `frame`'s origin.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if `radius` is not
/// finite and positive.
pub fn make_sphere(
    model: &mut Model,
    frame: Frame,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    check_size("sphere radius", radius, tol)?;
    let frame = right_handed_about_z(frame, tol)?;
    model.begin_operation();

    let centre = frame.origin();
    let south = model.add_vertex(VertexData::new_in(
        centre - frame.z().vector() * radius,
        tol,
    ));
    let north = model.add_vertex(VertexData::new_in(
        centre + frame.z().vector() * radius,
        tol,
    ));

    // The seam is the meridian at longitude zero, pole to pole through the
    // frame's `x`. Its plane is spanned by `x` and `z`, so the circle's normal
    // is `-y`, which makes its angle parameter the latitude exactly, and the
    // mapping onto the surface's `v` the identity rather than a rescaling.
    let meridian = Circle::new(Frame::new(centre, -frame.y(), frame.x(), tol)?, radius, tol)?;
    let seam = make_edge_between(
        model,
        CircleCurve::new(meridian).into(),
        (-FRAC_PI_2, FRAC_PI_2),
        &south,
        &north,
        tol,
    )?
    .shape;

    // The poles bound the face in parameter space and have no length in space.
    // Dropping them would leave the boundary open along the top and bottom of
    // the parameter rectangle, with nothing for the triangulator to trim to.
    let bottom_edge = degenerate_edge(model, &south, tol)?;
    let top_edge = degenerate_edge(model, &north, tol)?;

    let surface = model
        .geometry_mut()
        .add_surface(SphereSurface::new(Sphere::new(frame, radius, tol)?).into());
    let face = rectangle_face(
        model,
        surface,
        (TAU, PI),
        [&bottom_edge, &top_edge, &seam],
        tol,
    )?;
    // The sphere's `v` runs from -pi/2, not from zero, so the rectangle's
    // corner is not at the parameter origin.
    model.set_derived(&face, &[], roles::FACE_LATERAL)?;

    let shell = make_shell(model, std::slice::from_ref(&face))?.shape;
    let solid = outward_solid(model, &shell)?;
    Ok(Built::from_nothing(solid))
}

/// Where a circle's own parameterization starts: its frame's `x`, one radius
/// out. The seam has to meet the rim exactly there, not merely nearby.
fn rim_point(circle: Circle) -> Point {
    circle.centre() + circle.frame().x().vector() * circle.radius()
}

/// A frame moved along its own `z`.
fn raised(frame: Frame, distance: f64, tol: Tolerances) -> OgeomResult<Frame> {
    Frame::new(
        frame.to_world(Point::new(0.0, 0.0, distance)),
        frame.z(),
        frame.x(),
        tol,
    )
}

/// Reject a dimension that cannot describe a solid.
fn check_size(what: &str, value: f64, tol: Tolerances) -> OgeomResult<()> {
    if !value.is_finite() || value <= tol.confusion() {
        ogeom_bail!(Construction, "{what} {value} must be finite and positive");
    }
    Ok(())
}

/// A closed circular edge, bounded twice by the same vertex.
fn full_circle_edge(
    model: &mut Model,
    circle: Circle,
    at: &Shape,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    Ok(make_edge_between(
        model,
        CircleCurve::new(circle).into(),
        (0.0, TAU),
        at,
        at,
        tol,
    )?
    .shape)
}

/// An edge with no length, bounded twice by the same vertex.
///
/// A pole or an apex: it bounds a face in parameter space and collapses to a
/// point in space. It carries no 3D curve, because there is no curve to carry;
/// its pcurve is the whole story, and the `degenerate` flag says so rather than
/// leaving a caller to notice the missing representation.
fn degenerate_edge(model: &mut Model, at: &Shape, tol: Tolerances) -> OgeomResult<Shape> {
    let mut data = EdgeData::new_in(tol);
    data.degenerate = true;
    model.add_edge(data, &[at.clone(), at.clone()])
}

/// A face covering a rectangle of a surface's parameter space, bounded by two
/// edges across and one seam up both sides.
///
/// The shape every surface of revolution has: `u` closes on itself, so the face
/// is a rectangle whose left and right sides are the *same* edge seen twice.
/// That edge carries two pcurves and appears in the wire twice, once each way.
///
/// `extent` is the size of the rectangle; its lower corner comes from the
/// surface's own domain, so a sphere's `v` starting at `-pi/2` needs no special
/// case here.
fn rectangle_face(
    model: &mut Model,
    surface: ogeom_topo::SurfaceId,
    extent: (f64, f64),
    edges: [&Shape; 3],
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let [bottom, top, seam] = edges;
    let Some(geometry) = model.geometry().surface(surface) else {
        ogeom_bail!(Dangling, "surface is not in this model");
    };
    let ((ua, _), (va, _)) = geometry.domain();
    let (du, dv) = extent;
    let (ub, vb) = (ua + du, va + dv);

    line_pcurve(
        model,
        bottom,
        surface,
        Point2::new(ua, va),
        Point2::new(ub, va),
        tol,
    )?;
    line_pcurve(
        model,
        top,
        surface,
        Point2::new(ua, vb),
        Point2::new(ub, vb),
        tol,
    )?;
    seam_pcurves(
        model,
        seam,
        surface,
        (Point2::new(ub, va), Point2::new(ub, vb)),
        (Point2::new(ua, va), Point2::new(ua, vb)),
        tol,
    )?;

    // Counter-clockwise around the rectangle: across the bottom, up the far
    // side of the seam, back across the top, down the near side.
    let ring = [
        bottom.clone(),
        seam.clone(),
        top.reversed(),
        seam.reversed(),
    ];
    let wire = make_wire(model, &ring, tol)?.shape;
    Ok(make_face_on(model, surface, std::slice::from_ref(&wire), tol)?.shape)
}

/// A planar cap closing one end of a solid of revolution.
///
/// `outward` says whether the cap's normal follows the frame's `z` or opposes
/// it, which is the difference between a solid and one that is inside out
/// along one face, and nothing in the geometry says which was meant.
fn cap_face(
    model: &mut Model,
    frame: Frame,
    outward: bool,
    rim: &Shape,
    circle: Circle,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let normal = if outward { frame.z() } else { -frame.z() };
    let plane = Plane::new(Frame::new(frame.origin(), normal, frame.x(), tol)?);
    let surface = model
        .geometry_mut()
        .add_surface(PlaneSurface::new(plane).into());

    circle_pcurve_on_plane(model, rim, surface, circle, plane, tol)?;

    // The rim runs one way round; the cap that faces the other way walks it
    // backwards, so its boundary is traversed consistently with its normal.
    let edge = if outward { rim.clone() } else { rim.reversed() };
    let wire = make_wire(model, std::slice::from_ref(&edge), tol)?.shape;
    Ok(make_face_on(model, surface, std::slice::from_ref(&wire), tol)?.shape)
}

/// Attach a straight pcurve running between two parameter points.
fn line_pcurve(
    model: &mut Model,
    edge: &Shape,
    surface: ogeom_topo::SurfaceId,
    from: Point2,
    to: Point2,
    tol: Tolerances,
) -> OgeomResult<()> {
    let pcurve: PlanarCurve = ogeom_geom::Line2d::segment(from, to, tol)?.into();
    crate::build::attach_pcurve(
        model,
        edge,
        pcurve,
        surface,
        ogeom_topo::Location::identity(),
        (0.0, from.distance(to)),
    )
}

/// Attach a seam edge's two pcurves, one for each side of the parameter
/// rectangle it bounds.
fn seam_pcurves(
    model: &mut Model,
    edge: &Shape,
    surface: ogeom_topo::SurfaceId,
    forward: (Point2, Point2),
    reversed: (Point2, Point2),
    tol: Tolerances,
) -> OgeomResult<()> {
    let length = forward.0.distance(forward.1);
    let first = model
        .geometry_mut()
        .add_pcurve(ogeom_geom::Line2d::segment(forward.0, forward.1, tol)?.into());
    let second = model
        .geometry_mut()
        .add_pcurve(ogeom_geom::Line2d::segment(reversed.0, reversed.1, tol)?.into());

    let Some(node) = model.node_mut(edge) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let ogeom_topo::NodeData::Edge(data) = node.data_mut() else {
        ogeom_bail!(Construction, "edge node holds no edge data");
    };
    data.add(ogeom_topo::EdgeRepr::Seam {
        forward: first,
        reversed: second,
        surface,
        location: ogeom_topo::Location::identity(),
        range: (0.0, length),
    });
    Ok(())
}

/// Attach the pcurve of a circle lying in a plane.
///
/// Built from the circle's own axes expressed in the plane's frame, rather than
/// from the angle alone. A cap whose normal opposes the circle's sees the same
/// circle running the other way, and taking the axes through the conversion is
/// what makes that fall out instead of needing a sign to be remembered.
fn circle_pcurve_on_plane(
    model: &mut Model,
    edge: &Shape,
    surface: ogeom_topo::SurfaceId,
    circle: Circle,
    plane: Plane,
    tol: Tolerances,
) -> OgeomResult<()> {
    let frame = plane.frame();
    let flat = |p: Point| {
        let local = frame.to_local(p);
        Point2::new(local.x, local.y)
    };
    // Turned into the plane's axes alone, clear of the rounding of the
    // origin's coordinates.
    let flat_direction = |d: Direction| -> OgeomResult<Direction2> {
        let local = frame.vector_to_local(d.vector());
        Direction2::new(ogeom_math::Vector2::new(local.x, local.y), tol)
    };

    let frame2 = ogeom_math::Frame2::from_axes(
        flat(circle.centre()),
        flat_direction(circle.frame().x())?,
        flat_direction(circle.frame().y())?,
        tol,
    )?;
    let pcurve: PlanarCurve =
        ogeom_geom::Circle2d::new(ogeom_math::Circle2::new(frame2, circle.radius(), tol)?).into();
    crate::build::attach_pcurve(
        model,
        edge,
        pcurve,
        surface,
        ogeom_topo::Location::identity(),
        (0.0, TAU),
    )
}

/// Build a cone or a truncated cone in `frame`.
///
/// `base_radius` is at the frame's origin and `top_radius` at `height` along
/// its `z`. A zero top radius makes a true cone, whose apex is a degenerate
/// edge and which has no top cap.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the height is
/// not positive, a radius is negative, both radii are zero, or the two radii
/// are equal; that last is a cylinder, which is a different surface with its
/// own type, and admitting it here would ask for a cone whose apex is at
/// infinity.
pub fn make_cone(
    model: &mut Model,
    frame: Frame,
    base_radius: f64,
    top_radius: f64,
    height: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    check_size("cone height", height, tol)?;
    let frame = right_handed_about_z(frame, tol)?;
    for (what, r) in [("base radius", base_radius), ("top radius", top_radius)] {
        if !r.is_finite() || r < 0.0 {
            ogeom_bail!(
                Construction,
                "cone {what} {r} must be finite and non-negative"
            );
        }
    }
    if (base_radius - top_radius).abs() <= tol.confusion() {
        ogeom_bail!(
            Construction,
            "a cone with equal radii is a cylinder; use make_cylinder"
        );
    }
    if base_radius <= tol.confusion() && top_radius <= tol.confusion() {
        ogeom_bail!(Construction, "a cone needs one end with a radius");
    }
    model.begin_operation();

    // The surface is built along whichever direction it *widens*, because a
    // cone's half angle is signed and only the widening sense is a cone at all.
    // A narrowing solid therefore gets a surface frame pointing the other way,
    // and the rest of this function works in that frame's parameters.
    let widening = top_radius > base_radius;
    let (surface_frame, near_radius, far_radius) = if widening {
        (frame, base_radius, top_radius)
    } else {
        (flipped(frame, height, tol)?, top_radius, base_radius)
    };
    let half_angle = ((far_radius - near_radius) / height).atan();
    let cone = Cone::new(surface_frame, near_radius, half_angle, tol)?;

    let near_circle = circle_at(surface_frame, near_radius, 0.0, tol);
    let far_frame = raised(surface_frame, height, tol)?;
    // The wide end always has a radius: the two radii differ and the wider is
    // by definition not the collapsed one.
    let Some(far) = circle_at(far_frame, far_radius, 0.0, tol) else {
        ogeom_bail!(Construction, "the wide end of a cone must have a radius");
    };

    let near_vertex = model.add_vertex(VertexData::new_in(
        match near_circle {
            Some(c) => rim_point(c),
            None => surface_frame.origin(),
        },
        tol,
    ));
    let far_vertex = model.add_vertex(VertexData::new_in(rim_point(far), tol));

    // A zero radius is an apex: a rim of no length, which still bounds the face
    // in parameter space and still has to be there.
    let near_edge = match near_circle {
        Some(c) => full_circle_edge(model, c, &near_vertex, tol)?,
        None => degenerate_edge(model, &near_vertex, tol)?,
    };
    let far_edge = full_circle_edge(model, far, &far_vertex, tol)?;

    let seam_start = near_circle.map_or_else(|| surface_frame.origin(), rim_point);
    let seam_end = rim_point(far);
    let seam = make_edge_between(
        model,
        LineCurve::segment(seam_start, seam_end, tol)?.into(),
        (0.0, slant(near_radius, far_radius, height)),
        &near_vertex,
        &far_vertex,
        tol,
    )?
    .shape;

    let lateral_id = model
        .geometry_mut()
        .add_surface(ogeom_geom::ConeSurface::new(cone, (0.0, height))?.into());
    let lateral = rectangle_face(
        model,
        lateral_id,
        (TAU, height),
        [&near_edge, &far_edge, &seam],
        tol,
    )?;
    model.set_derived(&lateral, &[], roles::FACE_LATERAL)?;

    let mut faces = vec![lateral];
    // The near end only needs a cap if it has any area.
    if let Some(c) = near_circle {
        let cap = cap_face(model, surface_frame, false, &near_edge, c, tol)?;
        model.set_derived(
            &cap,
            &[],
            if widening {
                roles::FACE_MIN_Z
            } else {
                roles::FACE_MAX_Z
            },
        )?;
        faces.push(cap);
    }
    let far_cap = cap_face(model, far_frame, true, &far_edge, far, tol)?;
    model.set_derived(
        &far_cap,
        &[],
        if widening {
            roles::FACE_MAX_Z
        } else {
            roles::FACE_MIN_Z
        },
    )?;
    faces.push(far_cap);

    let shell = make_shell(model, &faces)?.shape;
    let solid = outward_solid(model, &shell)?;
    Ok(Built::from_nothing(solid))
}

/// Build a torus in `frame`: `major` from the axis to the tube's centre,
/// `minor` the tube's own radius.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if either radius
/// is not finite and positive.
pub fn make_torus(
    model: &mut Model,
    frame: Frame,
    major: f64,
    minor: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    check_size("torus major radius", major, tol)?;
    check_size("torus minor radius", minor, tol)?;
    let frame = right_handed_about_z(frame, tol)?;
    model.begin_operation();

    // Closed in *both* directions, so the face has a seam on all four sides of
    // its parameter rectangle and one vertex where the two seams cross. A
    // cylinder's single seam is the easy case; this is the one that decides
    // whether seam handling is general or a special case for one primitive.
    let start = frame.to_world(Point::new(major + minor, 0.0, 0.0));
    let corner = model.add_vertex(VertexData::new_in(start, tol));

    // The outer equator, along which the tube parameter is zero.
    let equator = Circle::new(frame, major + minor, tol)?;
    let along_u = full_circle_edge(model, equator, &corner, tol)?;

    // The tube's own circle at longitude zero: its plane holds the frame's `x`
    // and `z`, centred one major radius out.
    let tube_frame = Frame::new(
        frame.to_world(Point::new(major, 0.0, 0.0)),
        -frame.y(),
        frame.x(),
        tol,
    )?;
    let along_v = full_circle_edge(model, Circle::new(tube_frame, minor, tol)?, &corner, tol)?;

    let surface = model
        .geometry_mut()
        .add_surface(ogeom_geom::TorusSurface::new(Torus::new(frame, major, minor, tol)?).into());
    let face = doubly_seamed_face(model, surface, &along_u, &along_v, 0.0, tol)?;
    model.set_derived(&face, &[], roles::FACE_LATERAL)?;

    let shell = make_shell(model, std::slice::from_ref(&face))?.shape;
    let solid = outward_solid(model, &shell)?;
    Ok(Built::from_nothing(solid))
}

/// A whole torus's face whose seam round the axis is the parallel at tube
/// angle `v0` rather than the outer equator: its chart spans `[0, 2pi]` by
/// `[v0, v0 + 2pi]`, and its seam round the tube is the tube's circle at
/// longitude zero. The face alone, on `frame` made right-handed as
/// [`make_torus`] makes it.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a
/// radius is not a size.
pub fn torus_face_seamed_at(
    model: &mut Model,
    frame: Frame,
    major: f64,
    minor: f64,
    v0: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    check_size("torus major radius", major, tol)?;
    check_size("torus minor radius", minor, tol)?;
    let frame = right_handed_about_z(frame, tol)?;
    let (sin, cos) = v0.sin_cos();
    let reach = minor.mul_add(cos, major);
    let corner = model.add_vertex(VertexData::new_in(
        frame.to_world(Point::new(reach, 0.0, minor * sin)),
        tol,
    ));
    // The parallel at `v0`: a circle about the axis, its parameter the
    // torus's angle round it.
    let parallel_frame = Frame::new(
        frame.to_world(Point::new(0.0, 0.0, minor * sin)),
        frame.z(),
        frame.x(),
        tol,
    )?;
    let along_u = full_circle_edge(
        model,
        Circle::new(parallel_frame, reach, tol)?,
        &corner,
        tol,
    )?;
    // The tube's circle at longitude zero, its parameter starting at `v0`.
    let start = Direction::new(frame.x().vector() * cos + frame.z().vector() * sin, tol)?;
    let tube_frame = Frame::new(
        frame.to_world(Point::new(major, 0.0, 0.0)),
        -frame.y(),
        start,
        tol,
    )?;
    let along_v = full_circle_edge(model, Circle::new(tube_frame, minor, tol)?, &corner, tol)?;
    let surface = model
        .geometry_mut()
        .add_surface(ogeom_geom::TorusSurface::new(Torus::new(frame, major, minor, tol)?).into());
    doubly_seamed_face(model, surface, &along_u, &along_v, v0, tol)
}

/// Build a wedge: a box whose top face is inset.
///
/// `size` is the box at the frame's origin; `top` is the `(x, y)` extent of the
/// upper face, over the same corner. Equal extents give a box.
///
/// A top extent may be zero. A top collapsed to a ridge (one extent zero) or
/// to a point (both) is built as its own topology, five faces either way,
/// rather than as a box with a face of no area.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a size is not
/// finite and positive, or a top extent is not finite and non-negative.
pub fn make_wedge(
    model: &mut Model,
    frame: Frame,
    size: (f64, f64, f64),
    top: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Built> {
    let (dx, dy, dz) = size;
    for (name, value) in [("x", dx), ("y", dy), ("z", dz)] {
        check_size(&format!("wedge {name} size"), value, tol)?;
    }
    for (name, value) in [("x", top.0), ("y", top.1)] {
        if !value.is_finite() || value < 0.0 {
            ogeom_bail!(
                Construction,
                "wedge top {name} extent {value} must be finite and non-negative"
            );
        }
    }
    if let Some(exchanged) = exchanged_xy(frame, tol)? {
        return wedge_in(model, exchanged, (dy, dx, dz), (top.1, top.0), true, tol);
    }
    wedge_in(model, frame, size, top, false, tol)
}

/// [`make_wedge`] on a right-handed frame, its `x` and `y` faces' roles
/// swapped where `swap_xy` (the frame is the caller's mirrored one with
/// `x` and `y` exchanged).
fn wedge_in(
    model: &mut Model,
    frame: Frame,
    size: (f64, f64, f64),
    top: (f64, f64),
    swap_xy: bool,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let (dx, dy, dz) = size;
    model.begin_operation();

    // A zero top extent is a different topology, not a box with a flat face
    // of no area: the top collapses to a ridge (five faces) or to a point
    // (five faces, four of them triangles), and each is built as itself.
    let (dx_, dy_, dz_) = size;
    let collapsed = (top.0 <= tol.confusion(), top.1 <= tol.confusion());
    match collapsed {
        (true, true) => {
            let local = [
                Point::new(0.0, 0.0, 0.0),
                Point::new(dx_, 0.0, 0.0),
                Point::new(dx_, dy_, 0.0),
                Point::new(0.0, dy_, 0.0),
                Point::new(0.0, 0.0, dz_),
            ];
            let points: Vec<Point> = local.iter().map(|p| frame.to_world(*p)).collect();
            let rings: [&[usize]; 5] = [
                &[0, 3, 2, 1],
                &[0, 1, 4],
                &[1, 2, 4],
                &[2, 3, 4],
                &[3, 0, 4],
            ];
            return faceted_solid(model, &points, &rings, tol);
        }
        (false, true) => {
            let local = [
                Point::new(0.0, 0.0, 0.0),
                Point::new(dx_, 0.0, 0.0),
                Point::new(dx_, dy_, 0.0),
                Point::new(0.0, dy_, 0.0),
                Point::new(0.0, 0.0, dz_),
                Point::new(top.0, 0.0, dz_),
            ];
            let points: Vec<Point> = local.iter().map(|p| frame.to_world(*p)).collect();
            let rings: [&[usize]; 5] = [
                &[0, 3, 2, 1],
                &[0, 1, 5, 4],
                &[1, 2, 5],
                &[2, 3, 4, 5],
                &[3, 0, 4],
            ];
            return faceted_solid(model, &points, &rings, tol);
        }
        (true, false) => {
            let local = [
                Point::new(0.0, 0.0, 0.0),
                Point::new(dx_, 0.0, 0.0),
                Point::new(dx_, dy_, 0.0),
                Point::new(0.0, dy_, 0.0),
                Point::new(0.0, 0.0, dz_),
                Point::new(0.0, top.1, dz_),
            ];
            let points: Vec<Point> = local.iter().map(|p| frame.to_world(*p)).collect();
            let rings: [&[usize]; 5] = [
                &[0, 3, 2, 1],
                &[0, 4, 5, 3],
                &[0, 1, 4],
                &[1, 2, 5, 4],
                &[2, 3, 5],
            ];
            return faceted_solid(model, &points, &rings, tol);
        }
        (false, false) => {}
    }

    // Same eight corners and the same six faces as a box; only where the top
    // four sit differs. Every side stays planar because the top face stays a
    // rectangle parallel to the bottom, which is what makes the wedge a
    // reparameterization of the box rather than a separate construction.
    let corners: Vec<Point> = CORNERS
        .iter()
        .map(|&(i, j, k)| {
            #[allow(clippy::cast_precision_loss)]
            let (fi, fj) = (i as f64, j as f64);
            let (ex, ey) = if k == 0 { (dx, dy) } else { (top.0, top.1) };
            #[allow(clippy::cast_precision_loss)]
            frame.to_world(Point::new(fi * ex, fj * ey, k as f64 * dz))
        })
        .collect();
    box_like_named(model, &corners, swap_xy, tol)
}

/// Build the unbounded solid on one side of a face.
///
/// `inside` names the side: it is a point in the material. The face is oriented
/// so its normal leads *away* from that point, which is what "outward" means
/// for a solid, and the result is a solid bounded by that one face.
///
/// # It is only as unbounded as its surface is
///
/// A half space is genuinely infinite; a surface in this kernel is not. A plane
/// declares a finite domain (very large, but finite), and the solid built here
/// reaches exactly as far as its face's surface does. So its *volume* and its
/// centre of mass are properties of that declared extent rather than of a half
/// space, and mean nothing. What does mean something is which side of the face
/// a point is on, which is the question a half space exists to answer.
///
/// A half space is an argument to a boolean: cut a solid with one and you
/// have trimmed it by a surface. `cut`, `common` and
/// `section` all accept one as either operand; `fuse` refuses it by name,
/// because an unbounded fuse has no volume to keep. Classification against it
/// works too and is what the tests here use.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if `face` is not a
/// face, or if `inside` lies on it; a point on the boundary names no side.
pub fn make_half_space(
    model: &mut Model,
    face: &Shape,
    inside: Point,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if model.kind_of(face)? != ShapeType::Face {
        ogeom_bail!(Construction, "a half space is bounded by a face");
    }
    // The side is read where the surface comes nearest the point: a normal
    // sampled anywhere else on a closed surface (a rod's far side) can face
    // the point across the surface and name the wrong side.
    let (at, normal) = nearest_normal(model, face, inside, tol)?;
    let towards = inside - at;
    let reach = towards.magnitude();
    if reach <= tol.confusion() {
        ogeom_bail!(
            Construction,
            "the point naming the solid side lies on the face itself, so it \
             names no side"
        );
    }
    let along = normal.dot(towards) / reach;
    if along.abs() <= tol.angular() {
        ogeom_bail!(
            Construction,
            "the point naming the solid side lies in the face's own surface, so \
             it names no side"
        );
    }
    model.begin_operation();

    // Outward means away from the material, and the material is where `inside`
    // is. A normal pointing towards it is pointing in.
    let boundary = if along > 0.0 {
        face.reversed()
    } else {
        face.clone()
    };
    let shell = make_shell(model, std::slice::from_ref(&boundary))?.shape;
    // Put together raw: the material outside a closed face is a shell
    // facing into what it encloses, which `make_solid` would turn out.
    let solid = model.add_solid(std::slice::from_ref(&shell))?;
    model.set_derived(&solid, std::slice::from_ref(face), roles::FACE_LATERAL)?;

    let mut history = crate::history::History::new();
    history.generate(face, shell);
    history.generate(face, solid.clone());
    Ok(Built::new(solid, history))
}

/// The point of a face's surface nearest `target`, and the face's normal
/// there (flipped where the face presents the surface's other side).
fn nearest_normal(
    model: &Model,
    face: &Shape,
    target: Point,
    tol: Tolerances,
) -> OgeomResult<(Point, ogeom_math::Vector)> {
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        ogeom_bail!(Construction, "face node holds no face data");
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };
    let placement = face.transform(model.datums())?;
    let local = placement.inverse()?.apply(target);
    let foot = crate::measure::project_on_surface(surface, local, 32, tol)?;
    let (u, v) = foot.parameters;
    // At a pole or an apex the surface has no normal of its own; a hair
    // towards the middle of the domain it has, pointing the same way out.
    let normal = match surface.normal_at(u, v, tol) {
        Ok(n) => n,
        Err(_) => {
            let ((ua, ub), (va, vb)) = surface.domain();
            let (mu, mv) = (f64::midpoint(ua, ub), f64::midpoint(va, vb));
            let nudge = |x: f64, mid: f64| x + (mid - x).signum() * 1e-6 * (1.0 + x.abs());
            surface.normal_at(nudge(u, mu), nudge(v, mv), tol)?
        }
    };
    let normal = placement.apply_vector(normal.vector());
    let normal = if face.orientation() == ogeom_topo::Orientation::Reversed {
        -normal
    } else {
        normal
    };
    Ok((placement.apply(foot.point), normal))
}

/// A frame turned end for end: its origin at `height` along the old `z`, and
/// its `z` pointing back the way it came.
fn flipped(frame: Frame, height: f64, tol: Tolerances) -> OgeomResult<Frame> {
    Frame::new(
        frame.to_world(Point::new(0.0, 0.0, height)),
        -frame.z(),
        frame.x(),
        tol,
    )
}

/// A circle in a frame's plane, or `None` if the radius has collapsed.
fn circle_at(frame: Frame, radius: f64, _at: f64, tol: Tolerances) -> Option<Circle> {
    if radius <= tol.confusion() {
        return None;
    }
    Circle::new(frame, radius, tol).ok()
}

/// The slant length of a cone's side, which is what its seam edge measures.
fn slant(near: f64, far: f64, height: f64) -> f64 {
    (far - near).hypot(height)
}

/// A face on a surface closed in *both* parameter directions.
///
/// A torus. Both sides of the rectangle are seams and both ends are seams, so
/// all four boundary edges are two edges used twice, and one vertex serves all
/// four corners.
fn doubly_seamed_face(
    model: &mut Model,
    surface: ogeom_topo::SurfaceId,
    along_u: &Shape,
    along_v: &Shape,
    v0: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let (o, e) = (0.0, TAU);
    let (vo, ve) = (v0, v0 + TAU);
    // The edge running in u is a seam in *v*: it is the same curve at v = v0
    // and at v = v0 + 2pi.
    seam_pcurves(
        model,
        along_u,
        surface,
        (Point2::new(o, vo), Point2::new(e, vo)),
        (Point2::new(o, ve), Point2::new(e, ve)),
        tol,
    )?;
    seam_pcurves(
        model,
        along_v,
        surface,
        (Point2::new(e, vo), Point2::new(e, ve)),
        (Point2::new(o, vo), Point2::new(o, ve)),
        tol,
    )?;

    let ring = [
        along_u.clone(),
        along_v.clone(),
        along_u.reversed(),
        along_v.reversed(),
    ];
    let wire = make_wire(model, &ring, tol)?.shape;
    Ok(make_face_on(model, surface, std::slice::from_ref(&wire), tol)?.shape)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::build::is_shell_closed;
    use ogeom_geom::Surface;
    use ogeom_topo::{ShapeType, explore_unique};

    const T: Tolerances = Tolerances::millimetres();

    /// A square frame, 4 across with a 2-wide square hole through it and 1
    /// tall: its top and bottom faces each one face holding the hole as a
    /// second ring, the solid valid, closed, and of volume 16 - 4.
    #[test]
    fn a_faceted_solid_keeps_its_faces_holes() {
        let mut model = Model::new();
        let square = |lo: f64, hi: f64, z: f64| {
            [(lo, lo), (hi, lo), (hi, hi), (lo, hi)].map(|(x, y)| Point::new(x, y, z))
        };
        let mut points: Vec<Point> = Vec::new();
        for (lo, hi) in [(0.0, 4.0), (1.0, 3.0)] {
            points.extend(square(lo, hi, 0.0));
            points.extend(square(lo, hi, 1.0));
        }
        let mut faces: Vec<Vec<Vec<usize>>> = vec![
            vec![vec![3, 2, 1, 0], vec![8, 9, 10, 11]],
            vec![vec![4, 5, 6, 7], vec![15, 14, 13, 12]],
        ];
        for i in 0..4 {
            let j = (i + 1) % 4;
            faces.push(vec![vec![i, j, 4 + j, 4 + i]]);
            faces.push(vec![vec![8 + j, 8 + i, 12 + i, 12 + j]]);
        }
        let (built, made) =
            make_faceted_solid_with_holes(&mut model, &points, &faces, &[], T).unwrap();
        assert_eq!(made.len(), 10);
        let rings: Vec<usize> = made
            .iter()
            .map(|f| model.children_of(f).unwrap().len())
            .collect();
        assert_eq!(&rings[..2], &[2, 2]);
        assert!(crate::check(&model, &built.shape, T).unwrap().is_valid());
        let mass =
            crate::volume_properties(&model, &built.shape, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass;
        assert!((mass - 12.0).abs() < 1e-9, "volume {mass}");
    }

    #[test]
    fn a_box_has_the_topology_a_box_should_have() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T).unwrap();
        let solid = &built.shape;

        assert_eq!(model.kind_of(solid).unwrap(), ShapeType::Solid);
        assert_eq!(
            explore_unique(&model, solid, ShapeType::Shell)
                .unwrap()
                .len(),
            1
        );
        assert_eq!(
            explore_unique(&model, solid, ShapeType::Face)
                .unwrap()
                .len(),
            6
        );
        assert_eq!(
            explore_unique(&model, solid, ShapeType::Wire)
                .unwrap()
                .len(),
            6
        );
        assert_eq!(
            explore_unique(&model, solid, ShapeType::Edge)
                .unwrap()
                .len(),
            12,
            "edges are shared between adjacent faces, not duplicated per face"
        );
        assert_eq!(
            explore_unique(&model, solid, ShapeType::Vertex)
                .unwrap()
                .len(),
            8
        );
    }

    #[test]
    fn a_boxs_shell_is_closed() {
        // Every edge used by exactly two faces. Building an edge per face would
        // give twenty-four edges each used once, and nothing would enclose.
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
        let shell = explore_unique(&model, &built.shape, ShapeType::Shell).unwrap();
        assert!(is_shell_closed(&model, &shell[0]).unwrap());
    }

    #[test]
    fn every_face_normal_points_out_of_the_box() {
        // A backwards winding gives a solid that is inside out along one face.
        // Nothing about the geometry says so, and the first symptom is usually
        // a negative volume or a boolean keeping the wrong side.
        let mut model = Model::new();
        let size = (2.0, 3.0, 4.0);
        let built = make_box(&mut model, Frame::WORLD, size, T).unwrap();
        let centre = Point::new(size.0 / 2.0, size.1 / 2.0, size.2 / 2.0);

        let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
        assert_eq!(faces.len(), 6);
        for face in &faces {
            let node = model.node(face).unwrap();
            let data = node.data().as_face().unwrap();
            let surface = model.geometry().surface(data.surface).unwrap();
            let ((ua, ub), (va, vb)) = surface.domain();
            let point = surface
                .point_at((ua + ub) / 2.0, (va + vb) / 2.0, T)
                .unwrap();
            let normal = surface
                .normal_at((ua + ub) / 2.0, (va + vb) / 2.0, T)
                .unwrap();

            // A plane's parameter origin is a box corner, so sample at the
            // corner itself and check the normal leads away from the centre.
            let outward = surface.point_at(0.0, 0.0, T).unwrap() - centre;
            assert!(
                normal.dot_vector(outward) > 0.0,
                "a face normal points inward: at {point:?}, normal {normal:?}"
            );
        }
    }

    #[test]
    fn the_six_faces_carry_distinct_roles() {
        // The roles are what a rebuild matches against: "the top of that box"
        // has to survive the box being rebuilt at a different size, and a
        // handle will not.
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 2.0, 3.0), T).unwrap();
        let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();

        let mut roles: Vec<Role> = faces
            .iter()
            .map(|f| match model.provenance_of(f).unwrap() {
                ogeom_core::Provenance::Derived { role, .. } => *role,
                other => panic!("expected a derived face, got {other:?}"),
            })
            .collect();
        roles.sort_unstable();
        roles.dedup();
        assert_eq!(roles.len(), 6, "each face is identifiable on its own");
    }

    #[test]
    fn rebuilding_at_a_different_size_gives_the_faces_the_same_roles() {
        // The point of provenance: a reference to a face survives a parameter
        // change, because the role is what identifies it and the role does not
        // depend on the size.
        let roles_of = |size| {
            let mut model = Model::new();
            let built = make_box(&mut model, Frame::WORLD, size, T).unwrap();
            let mut roles: Vec<Role> = explore_unique(&model, &built.shape, ShapeType::Face)
                .unwrap()
                .iter()
                .map(|f| match model.provenance_of(f).unwrap() {
                    ogeom_core::Provenance::Derived { role, .. } => *role,
                    other => panic!("expected a derived face, got {other:?}"),
                })
                .collect();
            roles.sort_unstable();
            roles
        };
        assert_eq!(roles_of((1.0, 1.0, 1.0)), roles_of((10.0, 0.5, 7.0)));
    }

    #[test]
    fn every_edge_carries_a_pcurve_for_each_face_it_bounds() {
        // Face splitting during a boolean happens in parameter space, so an
        // edge without a pcurve on a face is an edge that face cannot be split
        // along.
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 2.0, 3.0), T).unwrap();
        for edge in explore_unique(&model, &built.shape, ShapeType::Edge).unwrap() {
            let data = model.node(&edge).unwrap().data().as_edge().unwrap();
            assert_eq!(
                data.parametric_surfaces().len(),
                2,
                "a box edge borders exactly two faces"
            );
            assert!(data.curve3d().is_some());
        }
    }

    /// Every primitive laid out in a mirrored (left-handed) frame is a sound
    /// solid, looking outward: a round one fills what it fills in the
    /// frame's right-handed twin (the same origin and axis), a box or a
    /// wedge the reflection of it across the twin's `x`-`z` plane.
    #[test]
    fn primitives_in_a_mirrored_frame_are_sound() {
        let twin = Frame::new(
            Point::new(3.0, -2.0, 5.0),
            ogeom_math::Direction::from_coords(1.0, 2.0, 2.0, T).unwrap(),
            ogeom_math::Direction::from_coords(2.0, -1.0, 0.0, T).unwrap(),
            T,
        )
        .unwrap();
        let mirrored = twin.mirrored();
        type Make = fn(&mut Model, Frame) -> OgeomResult<Built>;
        let round: [(&str, Make); 6] = [
            ("cylinder", |m, f| make_cylinder(m, f, 2.0, 5.0, T)),
            ("widening cone", |m, f| make_cone(m, f, 1.0, 3.0, 4.0, T)),
            ("narrowing cone", |m, f| make_cone(m, f, 3.0, 1.0, 4.0, T)),
            ("pointed cone", |m, f| make_cone(m, f, 3.0, 0.0, 4.0, T)),
            ("sphere", |m, f| make_sphere(m, f, 2.5, T)),
            ("torus", |m, f| make_torus(m, f, 4.0, 1.0, T)),
        ];
        let boxy: [(&str, Make); 3] = [
            ("box", |m, f| make_box(m, f, (4.0, 2.0, 3.0), T)),
            ("wedge", |m, f| {
                make_wedge(m, f, (4.0, 2.0, 3.0), (1.5, 0.5), T)
            }),
            ("ridge wedge", |m, f| {
                make_wedge(m, f, (4.0, 2.0, 3.0), (0.0, 1.0), T)
            }),
        ];
        let fine = ogeom_mesh::Deflection::with_chord(1e-3).unwrap();
        let measure = |make: Make, frame: Frame, name: &str| {
            let mut model = Model::new();
            let solid = make(&mut model, frame)
                .unwrap_or_else(|e| panic!("{name}: {e}"))
                .shape;
            let diagnosis = crate::check(&model, &solid, T).unwrap();
            assert!(diagnosis.is_valid(), "{name}: {diagnosis}");
            let props = crate::volume_properties(&model, &solid, fine, T)
                .unwrap_or_else(|e| panic!("{name}: {e}"));
            (props.mass, props.centre)
        };
        for (name, make) in round {
            let (v, c) = measure(make, twin, name);
            let (vm, cm) = measure(make, mirrored, name);
            assert!((v - vm).abs() < 1e-6 * v, "{name}: {vm} against {v}");
            assert!(c.distance(cm) < 1e-6, "{name}: {cm:?} against {c:?}");
        }
        for (name, make) in boxy {
            let (v, c) = measure(make, twin, name);
            let (vm, cm) = measure(make, mirrored, name);
            assert!((v - vm).abs() < 1e-6 * v, "{name}: {vm} against {v}");
            let local = twin.to_local(c);
            let reflected = twin.to_world(Point::new(local.x, -local.y, local.z));
            assert!(
                cm.distance(reflected) < 1e-6,
                "{name}: {cm:?} against {reflected:?}"
            );
        }
    }

    #[test]
    fn a_parallelepiped_spans_its_triple_product_in_either_handedness() {
        use ogeom_math::Vector;
        let edges = [
            Vector::new(10.0, 0.0, 0.0),
            Vector::new(3.0, 10.0, 0.0),
            Vector::new(2.0, 1.0, 10.0),
        ];
        for order in [[0, 1, 2], [1, 0, 2]] {
            let mut model = Model::new();
            let spanned = [edges[order[0]], edges[order[1]], edges[order[2]]];
            let solid = make_parallelepiped(&mut model, Point::new(1.0, 2.0, 3.0), spanned, T)
                .unwrap()
                .shape;
            assert_eq!(model.kind_of(&solid).unwrap(), ShapeType::Solid);
            let faces = explore_unique(&model, &solid, ShapeType::Face).unwrap();
            assert_eq!(faces.len(), 6);
            assert_eq!(
                explore_unique(&model, &solid, ShapeType::Edge)
                    .unwrap()
                    .len(),
                12
            );
            assert_eq!(
                explore_unique(&model, &solid, ShapeType::Vertex)
                    .unwrap()
                    .len(),
                8
            );
            let shell = explore_unique(&model, &solid, ShapeType::Shell)
                .unwrap()
                .remove(0);
            assert!(crate::is_shell_closed(&model, &shell).unwrap());
            // Every face looks outward: the solid's outward normals at the
            // face centroids point away from the block's own centre.
            let centre = Point::new(1.0, 2.0, 3.0) + (edges[0] + edges[1] + edges[2]) * 0.5;
            for face in &faces {
                let corners: Vec<Point> = explore_unique(&model, face, ShapeType::Vertex)
                    .unwrap()
                    .iter()
                    .map(|v| model.node(v).unwrap().data().as_vertex().unwrap().point)
                    .collect();
                let mut mid = ogeom_math::Vector::ZERO;
                for c in &corners {
                    mid += c.to_vector();
                }
                let mid = Point::ORIGIN + mid * 0.25;
                let data = model.node(face).unwrap().data().as_face().unwrap().clone();
                let Some(ogeom_geom::SurfaceGeometry::Plane(plane)) =
                    model.geometry().surface(data.surface)
                else {
                    panic!("a parallelepiped's faces are planes");
                };
                let mut normal = plane.plane().normal().vector();
                if face.orientation() == ogeom_topo::Orientation::Reversed {
                    normal = -normal;
                }
                assert!(normal.dot(mid - centre) > 0.0, "a face looks outward");
            }
        }
        let mut model = Model::new();
        assert!(
            make_parallelepiped(
                &mut model,
                Point::ORIGIN,
                [edges[0], edges[1], edges[0] + edges[1]],
                T
            )
            .is_err(),
            "coplanar edges span no volume"
        );
    }

    /// A truncated pyramid on eight corners: planar trapezoid walls, the
    /// frustum's own volume, and a corner off its face's plane refused.
    #[test]
    fn a_hexahedron_is_a_frustum_when_its_corners_say_so() {
        let mut model = Model::new();
        let (h, a, b) = (3.0, 2.0, 1.0);
        let corners = [
            Point::new(-a, -a, 0.0),
            Point::new(a, -a, 0.0),
            Point::new(a, a, 0.0),
            Point::new(-a, a, 0.0),
            Point::new(-b, -b, h),
            Point::new(b, -b, h),
            Point::new(b, b, h),
            Point::new(-b, b, h),
        ];
        let solid = make_hexahedron(&mut model, corners, T).unwrap().shape;
        assert_eq!(model.kind_of(&solid).unwrap(), ShapeType::Solid);
        assert_eq!(
            explore_unique(&model, &solid, ShapeType::Face)
                .unwrap()
                .len(),
            6
        );
        let shell = explore_unique(&model, &solid, ShapeType::Shell)
            .unwrap()
            .remove(0);
        assert!(crate::is_shell_closed(&model, &shell).unwrap());
        let (bottom, top) = (4.0 * a * a, 4.0 * b * b);
        let expected = h / 3.0 * (bottom + top + (bottom * top).sqrt());
        let measured =
            crate::volume_properties(&model, &solid, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass;
        assert!(
            (measured - expected).abs() < expected * 1e-6,
            "frustum volume {measured} against {expected}"
        );
        // A corner lifted off its wall's plane is refused.
        let mut skewed = corners;
        skewed[6] = Point::new(b, b + 0.5, h);
        assert!(make_hexahedron(&mut model, skewed, T).is_err());
    }

    /// A triangular prism from five rings named in mixed windings: the
    /// builder winds them outward itself, the shell closes on nine shared
    /// edges, and the volume is the prism's. A ring left out leaves edges
    /// used once, and the open shell is refused before it is built.
    #[test]
    fn a_polyhedron_winds_its_rings_outward_and_closes() {
        let mut model = Model::new();
        let points = [
            Point::new(0.0, 0.0, 0.0),
            Point::new(4.0, 0.0, 0.0),
            Point::new(0.0, 3.0, 0.0),
            Point::new(0.0, 0.0, 5.0),
            Point::new(4.0, 0.0, 5.0),
            Point::new(0.0, 3.0, 5.0),
        ];
        let rings = vec![
            vec![0, 1, 2],    // bottom, wound inward
            vec![3, 4, 5],    // top, wound outward
            vec![0, 1, 4, 3], // the y = 0 wall, wound inward
            vec![1, 2, 5, 4], // the slanted wall, wound outward
            vec![0, 3, 5, 2], // the x = 0 wall, wound outward
        ];
        let solid = make_polyhedron(&mut model, &points, &rings, T)
            .unwrap()
            .shape;
        assert_eq!(model.kind_of(&solid).unwrap(), ShapeType::Solid);
        assert_eq!(
            explore_unique(&model, &solid, ShapeType::Edge)
                .unwrap()
                .len(),
            9
        );
        let shell = explore_unique(&model, &solid, ShapeType::Shell)
            .unwrap()
            .remove(0);
        assert!(crate::is_shell_closed(&model, &shell).unwrap());
        let expected = 0.5 * 4.0 * 3.0 * 5.0;
        let measured =
            crate::volume_properties(&model, &solid, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass;
        assert!(
            (measured - expected).abs() < expected * 1e-6,
            "prism volume {measured} against {expected}"
        );
        // Four of the five rings leave three edges used once.
        let open = make_polyhedron(&mut model, &points, &rings[..4], T);
        assert!(open.is_err());
        // A ring off its plane is refused.
        let mut bent = points;
        bent[4] = Point::new(4.0, 0.5, 5.0);
        assert!(make_polyhedron(&mut model, &bent, &rings, T).is_err());
    }

    /// A square pyramid with a corner midway along one base edge: the base
    /// and the front face both start on three collinear corners, and the
    /// whole ring's winding says which way they face.
    #[test]
    fn a_polyhedron_face_may_start_on_a_straight_run() {
        let mut model = Model::new();
        let points = [
            Point::new(0.0, 0.0, 0.0),
            Point::new(1.0, 0.0, 0.0),
            Point::new(2.0, 0.0, 0.0),
            Point::new(2.0, 2.0, 0.0),
            Point::new(0.0, 2.0, 0.0),
            Point::new(1.0, 1.0, 3.0),
        ];
        let rings = vec![
            vec![0, 1, 2, 3, 4],
            vec![0, 1, 2, 5],
            vec![2, 3, 5],
            vec![3, 4, 5],
            vec![4, 0, 5],
        ];
        let solid = make_polyhedron(&mut model, &points, &rings, T)
            .unwrap()
            .shape;
        assert!(crate::check(&model, &solid, T).unwrap().is_valid());
        let expected = 4.0 * 3.0 / 3.0;
        let measured =
            crate::volume_properties(&model, &solid, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass;
        assert!(
            (measured - expected).abs() < expected * 1e-9,
            "pyramid volume {measured} against {expected}"
        );
    }

    #[test]
    fn a_box_in_a_tilted_frame_is_still_a_box() {
        let frame = Frame::new(
            Point::new(5.0, -2.0, 1.0),
            Direction::from_coords(1.0, 1.0, 1.0, T).unwrap(),
            Direction::from_coords(1.0, -1.0, 0.0, T).unwrap(),
            T,
        )
        .unwrap();
        let mut model = Model::new();
        let built = make_box(&mut model, frame, (2.0, 2.0, 2.0), T).unwrap();

        assert_eq!(
            explore_unique(&model, &built.shape, ShapeType::Face)
                .unwrap()
                .len(),
            6
        );
        let shell = explore_unique(&model, &built.shape, ShapeType::Shell).unwrap();
        assert!(is_shell_closed(&model, &shell[0]).unwrap());

        // The corners are where the frame puts them.
        let vertices = explore_unique(&model, &built.shape, ShapeType::Vertex).unwrap();
        let origin_corner = frame.to_world(Point::ORIGIN);
        assert!(
            vertices.iter().any(|v| {
                model
                    .node(v)
                    .unwrap()
                    .data()
                    .as_vertex()
                    .unwrap()
                    .point
                    .is_equal(origin_corner, T)
            }),
            "no vertex at the frame origin"
        );
    }

    #[test]
    fn degenerate_dimensions_are_refused() {
        let mut model = Model::new();
        for size in [
            (0.0, 1.0, 1.0),
            (1.0, -1.0, 1.0),
            (1.0, 1.0, f64::NAN),
            (f64::INFINITY, 1.0, 1.0),
        ] {
            assert!(
                make_box(&mut model, Frame::WORLD, size, T).is_err(),
                "accepted {size:?}"
            );
        }
        assert!(make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).is_ok());
    }

    #[test]
    fn a_primitive_reports_no_history_because_it_consumed_nothing() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
        assert!(
            built.history.is_empty(),
            "built from numbers, so there are no inputs to report on"
        );
    }

    #[test]
    fn every_corner_pair_of_a_face_is_a_real_edge() {
        // Guards the tables themselves: a face naming two corners that share no
        // edge would silently build a wire from the wrong ones.
        for (corners, _) in FACES {
            for step in 0..4 {
                let (from, to) = (corners[step], corners[(step + 1) % 4]);
                assert!(
                    find_edge(from, to).is_ok(),
                    "face corners {from} and {to} are not joined"
                );
            }
        }
        assert!(find_edge(0, 6).is_err(), "opposite corners share no edge");
    }

    #[test]
    fn every_edge_is_used_by_exactly_two_faces_in_the_tables() {
        // Checked against the tables directly, independently of the model: if
        // this were wrong the shell would not close, and the failure would
        // point at the topology rather than at the data that caused it.
        let mut uses = [0_usize; EDGES.len()];
        for (corners, _) in FACES {
            for step in 0..4 {
                let (from, to) = (corners[step], corners[(step + 1) % 4]);
                let (index, _) = find_edge(from, to).unwrap();
                uses[index] += 1;
            }
        }
        assert!(uses.iter().all(|&n| n == 2), "edge use counts: {uses:?}");
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod revolution_tests {
    use super::*;
    use crate::build::is_shell_closed;
    use crate::mass::{surface_properties, volume_properties};
    use approx::assert_relative_eq;
    use ogeom_mesh::{Deflection, triangulate};
    use ogeom_topo::{ShapeType, explore_unique};

    const T: Tolerances = Tolerances::millimetres();

    fn deflection(chord: f64) -> Deflection {
        Deflection {
            chord,
            ..Deflection::default()
        }
    }

    #[test]
    fn a_cylinder_has_the_topology_a_cylinder_has() {
        let mut model = Model::new();
        let built = make_cylinder(&mut model, Frame::WORLD, 2.0, 5.0, T).unwrap();

        let counts = |kind| explore_unique(&model, &built.shape, kind).unwrap().len();
        assert_eq!(counts(ShapeType::Face), 3, "a side and two caps");
        assert_eq!(counts(ShapeType::Edge), 3, "two rims and one seam");
        assert_eq!(counts(ShapeType::Vertex), 2, "one on each rim");

        let shell = explore_unique(&model, &built.shape, ShapeType::Shell).unwrap()[0].clone();
        assert!(
            is_shell_closed(&model, &shell).unwrap(),
            "every edge should be used an even number of times"
        );
    }

    #[test]
    fn a_cylinder_tessellates_into_a_closed_mesh_of_the_right_size() {
        // The seam is what this proves. Without both of its pcurves the lateral
        // face's boundary does not close in parameter space, and the mesh comes
        // out with a slot down one side.
        let (radius, height) = (2.0_f64, 5.0);
        let exact = PI * radius * radius * height;
        let mut model = Model::new();
        let built = make_cylinder(&mut model, Frame::WORLD, radius, height, T).unwrap();

        // The *mesh* is inscribed and converges from below. The measurement
        // itself runs on the exact surface and lands on the closed form.
        // Converges, not climbs: the angular deflection holds the rim at
        // thirty-two segments until the chord is finer than that, so the
        // first two chords draw the same polygon and the volume stands still.
        let mut previous = 0.0;
        for chord in [0.1_f64, 0.02, 0.005] {
            let mesh = triangulate(&model, &built.shape, deflection(chord), T).unwrap();
            assert!(mesh.is_closed(), "the mesh has a hole at chord {chord}");
            assert!(
                mesh.volume() < exact,
                "an inscribed volume cannot exceed it"
            );
            assert!(mesh.volume() >= previous, "refining lost volume");
            previous = mesh.volume();
        }
        assert!(previous > exact * 0.995, "{previous} against {exact}");
        let props = volume_properties(&model, &built.shape, deflection(0.005), T).unwrap();
        assert_relative_eq!(props.mass, exact, epsilon = 1e-9);
        assert_eq!(props.deflection, 0.0, "measured on the exact surface");
    }

    #[test]
    fn a_cylinders_caps_face_outward() {
        // A cap wound the wrong way makes the solid inside out along one face,
        // and the volume comes out short by exactly that cap's contribution
        // rather than obviously wrong.
        let mut model = Model::new();
        let built = make_cylinder(&mut model, Frame::WORLD, 1.0, 3.0, T).unwrap();
        let props = volume_properties(&model, &built.shape, deflection(0.005), T).unwrap();

        assert!(
            props.centre.distance(Point::new(0.0, 0.0, 1.5)) < 1e-3,
            "the centre of a cylinder is halfway up its axis, got {:?}",
            props.centre
        );
    }

    #[test]
    fn a_sphere_has_the_topology_a_sphere_has() {
        let mut model = Model::new();
        let built = make_sphere(&mut model, Frame::WORLD, 3.0, T).unwrap();

        let counts = |kind| explore_unique(&model, &built.shape, kind).unwrap().len();
        assert_eq!(counts(ShapeType::Face), 1, "one surface covers a sphere");
        assert_eq!(counts(ShapeType::Edge), 3, "a seam and two poles");
        assert_eq!(counts(ShapeType::Vertex), 2, "the two poles");

        // The poles have no length and say so, rather than leaving a caller to
        // discover it by dividing by their length.
        let degenerate = explore_unique(&model, &built.shape, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| {
                model
                    .node(e)
                    .and_then(|n| n.data().as_edge())
                    .is_some_and(|d| d.degenerate)
            })
            .count();
        assert_eq!(degenerate, 2);
    }

    #[test]
    fn a_sphere_converges_on_the_volume_and_area_a_sphere_has() {
        let radius = 4.0_f64;
        let volume = 4.0 / 3.0 * PI * radius.powi(3);
        let area = 4.0 * PI * radius * radius;
        let mut model = Model::new();
        let built = make_sphere(&mut model, Frame::WORLD, radius, T).unwrap();

        let props = volume_properties(&model, &built.shape, deflection(0.01), T).unwrap();
        assert_relative_eq!(props.mass, volume, epsilon = 1e-9);
        assert_eq!(props.deflection, 0.0, "measured on the exact surface");
        assert!(
            props.centre.distance(Point::ORIGIN) < 1e-9,
            "got {:?}",
            props.centre
        );

        let surface = surface_properties(&model, &built.shape, deflection(0.01), T).unwrap();
        assert_relative_eq!(surface.mass, area, epsilon = 1e-9);
        assert_eq!(surface.deflection, 0.0, "measured on the exact surface");
    }

    #[test]
    fn a_placed_primitive_lands_where_it_was_placed() {
        let frame = Frame::new(Point::new(10.0, -5.0, 2.0), Direction::X, Direction::Y, T).unwrap();
        let mut model = Model::new();
        let built = make_cylinder(&mut model, frame, 1.0, 4.0, T).unwrap();
        let props = volume_properties(&model, &built.shape, deflection(0.005), T).unwrap();

        // Half way along the frame's own z, which here is world +x.
        assert!(
            props.centre.distance(Point::new(12.0, -5.0, 2.0)) < 1e-3,
            "got {:?}",
            props.centre
        );
        // Inscribed, so a little under the exact pi r^2 h.
        assert_relative_eq!(props.mass, PI * 4.0, max_relative = 0.01);
    }

    #[test]
    fn dimensions_that_describe_no_solid_are_refused() {
        let mut model = Model::new();
        for (r, h) in [(0.0, 1.0), (1.0, 0.0), (-1.0, 1.0), (f64::NAN, 1.0)] {
            assert!(make_cylinder(&mut model, Frame::WORLD, r, h, T).is_err());
        }
        for r in [0.0, -1.0, f64::INFINITY] {
            assert!(make_sphere(&mut model, Frame::WORLD, r, T).is_err());
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod more_primitive_tests {
    use super::*;
    use crate::build::is_shell_closed;
    use crate::mass::volume_properties;
    use approx::assert_relative_eq;
    use ogeom_mesh::{Deflection, triangulate};
    use ogeom_topo::{ShapeType, explore_unique};

    const T: Tolerances = Tolerances::millimetres();

    fn deflection(chord: f64) -> Deflection {
        Deflection {
            chord,
            ..Deflection::default()
        }
    }

    fn closed(model: &Model, solid: &Shape) -> bool {
        let shell = explore_unique(model, solid, ShapeType::Shell).unwrap()[0].clone();
        is_shell_closed(model, &shell).unwrap()
    }

    #[test]
    fn a_truncated_cone_has_the_volume_a_frustum_has() {
        let (r0, r1, h) = (3.0_f64, 1.0_f64, 4.0_f64);
        let exact = PI * h / 3.0 * r1.mul_add(r1, r0.mul_add(r0, r0 * r1));
        let mut model = Model::new();
        let built = make_cone(&mut model, Frame::WORLD, r0, r1, h, T).unwrap();

        assert!(closed(&model, &built.shape));
        let props = volume_properties(&model, &built.shape, deflection(0.005), T).unwrap();
        // Integrated on the exact cone, not on an inscribed mesh.
        assert!(
            (props.mass - exact).abs() <= exact * 1e-12,
            "{} against {exact}",
            props.mass
        );
    }

    #[test]
    fn a_true_cone_ends_in_an_apex_and_has_no_top_cap() {
        // The apex is an edge of no length. Without it the lateral face's
        // boundary is open along the top of its parameter rectangle; with a cap
        // there instead, the solid would have a face of no area.
        let (radius, height) = (2.0_f64, 5.0);
        let exact = PI * radius * radius * height / 3.0;
        let mut model = Model::new();
        let built = make_cone(&mut model, Frame::WORLD, radius, 0.0, height, T).unwrap();

        assert_eq!(
            explore_unique(&model, &built.shape, ShapeType::Face)
                .unwrap()
                .len(),
            2,
            "a flank and one cap"
        );
        assert!(closed(&model, &built.shape));
        let props = volume_properties(&model, &built.shape, deflection(0.005), T).unwrap();
        assert!(props.mass < exact);
        assert!(props.mass > exact * 0.99, "{} against {exact}", props.mass);
    }

    #[test]
    fn a_cone_widening_upward_is_built_the_same_way_round() {
        // The surface's half angle only makes sense in the widening direction,
        // so a narrowing solid gets a flipped surface frame. Both had better
        // give the same solid seen from the other end.
        let mut model = Model::new();
        let up = make_cone(&mut model, Frame::WORLD, 1.0, 3.0, 4.0, T).unwrap();
        let down = make_cone(&mut model, Frame::WORLD, 3.0, 1.0, 4.0, T).unwrap();

        let a = volume_properties(&model, &up.shape, deflection(0.005), T).unwrap();
        let b = volume_properties(&model, &down.shape, deflection(0.005), T).unwrap();
        assert_relative_eq!(a.mass, b.mass, max_relative = 1e-9);
        // Mirrored about the middle of the height.
        assert_relative_eq!(a.centre.z, 4.0 - b.centre.z, epsilon = 1e-9);
    }

    #[test]
    fn a_torus_has_two_seams_one_vertex_and_the_volume_a_torus_has() {
        // Closed in both parameter directions: the case that decides whether
        // seam handling is general or a special case for the cylinder.
        let (major, minor) = (5.0_f64, 2.0);
        let exact = 2.0 * PI * PI * major * minor * minor;
        let mut model = Model::new();
        let built = make_torus(&mut model, Frame::WORLD, major, minor, T).unwrap();

        let counts = |kind| explore_unique(&model, &built.shape, kind).unwrap().len();
        assert_eq!(counts(ShapeType::Face), 1);
        assert_eq!(counts(ShapeType::Edge), 2, "one seam each way");
        assert_eq!(counts(ShapeType::Vertex), 1, "where the two seams cross");
        assert!(closed(&model, &built.shape));

        let mesh = triangulate(&model, &built.shape, deflection(0.02), T).unwrap();
        assert!(mesh.is_closed(), "the mesh has a hole");

        let props = volume_properties(&model, &built.shape, deflection(0.02), T).unwrap();
        assert_relative_eq!(props.mass, exact, epsilon = 1e-9);
        assert_eq!(props.deflection, 0.0, "measured on the exact surface");
        assert!(props.centre.distance(Point::ORIGIN) < 1e-9);
    }

    /// A whole torus seamed round its axis on any parallel is the same
    /// solid: valid, meshed closed, the torus's volume and area.
    #[test]
    fn a_torus_seamed_on_any_parallel_is_the_whole_torus() {
        let (major, minor) = (5.0_f64, 2.0);
        let volume = 2.0 * PI * PI * major * minor * minor;
        let area = 4.0 * PI * PI * major * minor;
        for v0 in [0.0, 1.0, FRAC_PI_2, PI, 4.0, -2.5] {
            let mut model = Model::new();
            let face = torus_face_seamed_at(&mut model, Frame::WORLD, major, minor, v0, T).unwrap();
            let shell = make_shell(&mut model, std::slice::from_ref(&face))
                .unwrap()
                .shape;
            let solid = crate::make_solid(&mut model, std::slice::from_ref(&shell))
                .unwrap()
                .shape;
            let diagnosis = crate::check(&model, &solid, T).unwrap();
            assert!(diagnosis.is_valid(), "seamed at {v0}: {diagnosis}");
            let mesh = triangulate(&model, &solid, deflection(0.02), T).unwrap();
            assert!(mesh.is_closed(), "seamed at {v0}: the mesh has a hole");
            let fine = deflection(1e-3);
            let props = volume_properties(&model, &solid, fine, T).unwrap();
            assert_relative_eq!(props.mass, volume, max_relative = 1e-9);
            let skin = crate::surface_properties(&model, &solid, fine, T).unwrap();
            assert_relative_eq!(skin.mass, area, max_relative = 1e-6);
        }
    }

    #[test]
    fn a_wedge_with_equal_extents_is_a_box() {
        let mut model = Model::new();
        let wedge = make_wedge(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), (2.0, 3.0), T).unwrap();
        let props = volume_properties(&model, &wedge.shape, deflection(0.01), T).unwrap();
        assert_relative_eq!(props.mass, 24.0, epsilon = 1e-9);
        assert!(closed(&model, &wedge.shape));
    }

    #[test]
    fn a_tapered_wedge_has_the_volume_a_frustum_of_a_pyramid_has() {
        // A prismatoid: h/6 * (A_bottom + 4*A_middle + A_top).
        let mut model = Model::new();
        let wedge = make_wedge(&mut model, Frame::WORLD, (4.0, 4.0, 6.0), (2.0, 2.0), T).unwrap();
        let props = volume_properties(&model, &wedge.shape, deflection(0.01), T).unwrap();
        assert_relative_eq!(
            props.mass,
            6.0 / 6.0 * 4.0_f64.mul_add(9.0, 16.0 + 4.0),
            epsilon = 1e-9
        );
        assert!(closed(&model, &wedge.shape));
    }

    #[test]
    fn a_wedge_collapsing_to_a_ridge_is_five_faces_and_a_prismatoid_volume() {
        // Top y extent zero: the top is a ridge along x at y = 0. The
        // prismatoid volume integral in closed form:
        // dz*dy*(dx/2 + (a - dx)/6) for ridge length a.
        let mut model = Model::new();
        let wedge = make_wedge(&mut model, Frame::WORLD, (4.0, 3.0, 6.0), (2.0, 0.0), T).unwrap();
        let faces = ogeom_topo::explore_unique(&model, &wedge.shape, ShapeType::Face)
            .unwrap()
            .len();
        assert_eq!(faces, 5, "a ridge wedge has five faces, none of them empty");
        let props = volume_properties(&model, &wedge.shape, deflection(0.01), T).unwrap();
        assert_relative_eq!(props.mass, 6.0 * 3.0 * (2.0 - 2.0 / 6.0), epsilon = 1e-9);
        assert!(closed(&model, &wedge.shape));

        // And the other axis mirrors.
        let other = make_wedge(&mut model, Frame::WORLD, (3.0, 4.0, 6.0), (0.0, 2.0), T).unwrap();
        let props = volume_properties(&model, &other.shape, deflection(0.01), T).unwrap();
        assert_relative_eq!(props.mass, 6.0 * 3.0 * (2.0 - 2.0 / 6.0), epsilon = 1e-9);
        assert!(closed(&model, &other.shape));
    }

    #[test]
    fn a_wedge_collapsing_to_a_point_is_a_pyramid() {
        let mut model = Model::new();
        let wedge = make_wedge(&mut model, Frame::WORLD, (4.0, 3.0, 6.0), (0.0, 0.0), T).unwrap();
        let faces = ogeom_topo::explore_unique(&model, &wedge.shape, ShapeType::Face)
            .unwrap()
            .len();
        assert_eq!(faces, 5, "a base and four triangles");
        let props = volume_properties(&model, &wedge.shape, deflection(0.01), T).unwrap();
        assert_relative_eq!(props.mass, 4.0 * 3.0 * 6.0 / 3.0, epsilon = 1e-9);
        assert!(closed(&model, &wedge.shape));
    }

    #[test]
    fn dimensions_that_describe_no_solid_are_refused() {
        let mut model = Model::new();
        // Equal radii are a cylinder, and no radius at all is nothing.
        assert!(make_cone(&mut model, Frame::WORLD, 2.0, 2.0, 1.0, T).is_err());
        assert!(make_cone(&mut model, Frame::WORLD, 0.0, 0.0, 1.0, T).is_err());
        assert!(make_cone(&mut model, Frame::WORLD, 1.0, 2.0, 0.0, T).is_err());
        assert!(make_cone(&mut model, Frame::WORLD, -1.0, 2.0, 1.0, T).is_err());

        assert!(make_torus(&mut model, Frame::WORLD, 0.0, 1.0, T).is_err());
        assert!(make_torus(&mut model, Frame::WORLD, 1.0, f64::NAN, T).is_err());

        assert!(make_wedge(&mut model, Frame::WORLD, (0.0, 1.0, 1.0), (1.0, 1.0), T).is_err());
        assert!(make_wedge(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), (-1.0, 1.0), T).is_err());
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod half_space_tests {
    use super::*;
    use crate::classify::Containment;
    use crate::{classify_in_solid, make_natural_face};
    use ogeom_geom::PlaneSurface;
    use ogeom_math::Direction;
    use ogeom_mesh::Deflection;
    use ogeom_topo::explore_unique;

    const T: Tolerances = Tolerances::millimetres();

    fn coarse() -> Deflection {
        Deflection {
            chord: 1.0,
            ..Deflection::default()
        }
    }

    /// The whole of the z = 0 plane, as a face.
    fn ground(model: &mut Model) -> Shape {
        make_natural_face(model, PlaneSurface::new(Plane::new(Frame::WORLD)).into())
            .unwrap()
            .shape
    }

    #[test]
    fn the_face_is_oriented_away_from_the_side_that_is_solid() {
        // Outward means away from the material, and the material is where the
        // naming point is. The two calls differ only in which side was named,
        // so the boundary they produce must differ in orientation.
        let mut model = Model::new();
        let face = ground(&mut model);
        let above = make_half_space(&mut model, &face, Point::new(0.0, 0.0, 5.0), T).unwrap();
        let below = make_half_space(&mut model, &face, Point::new(0.0, 0.0, -5.0), T).unwrap();

        let boundary = |built: &crate::Built| {
            explore_unique(&model, &built.shape, ShapeType::Face).unwrap()[0].clone()
        };
        let (a, b) = (boundary(&above), boundary(&below));
        assert!(a.is_partner(&b), "the same face, both times");
        assert_ne!(
            a.orientation(),
            b.orientation(),
            "naming the other side should turn the boundary round"
        );
        assert_eq!(model.kind_of(&above.shape).unwrap(), ShapeType::Solid);
        assert_eq!(
            explore_unique(&model, &above.shape, ShapeType::Face)
                .unwrap()
                .len(),
            1,
            "one face bounds a half space"
        );
    }

    #[test]
    fn nothing_can_yet_be_asked_about_the_inside_of_one() {
        // Recorded rather than worked around. A half space's boundary is one
        // face with free edges all round, so it is *not* a closed shell, and
        // every query that needs an inside says so instead of guessing. That is
        // the correct answer for a shape whose boundary does not close, and it
        // is why a half space is only useful as a boolean argument.
        let mut model = Model::new();
        let face = ground(&mut model);
        let built = make_half_space(&mut model, &face, Point::new(0.0, 0.0, 5.0), T).unwrap();

        let shell = explore_unique(&model, &built.shape, ShapeType::Shell).unwrap()[0].clone();
        assert!(!crate::is_shell_closed(&model, &shell).unwrap());

        let err = classify_in_solid(&model, &built.shape, Point::new(0.0, 0.0, 5.0), coarse(), T)
            .unwrap_err();
        assert!(
            err.to_string().contains("not closed"),
            "unexpected message: {err}"
        );
        let _ = Containment::In;
    }

    #[test]
    fn a_point_on_the_face_names_no_side() {
        let mut model = Model::new();
        let face = ground(&mut model);
        let err = make_half_space(&mut model, &face, Point::ORIGIN, T).unwrap_err();
        assert!(err.to_string().contains("names no side"), "got {err}");

        // And one that is off the origin but still in the plane.
        let err = make_half_space(&mut model, &face, Point::new(3.0, 4.0, 0.0), T).unwrap_err();
        assert!(err.to_string().contains("names no side"), "got {err}");
    }

    #[test]
    fn a_half_space_is_bounded_by_a_face_and_nothing_else() {
        let mut model = Model::new();
        let solid = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T)
            .unwrap()
            .shape;
        assert!(make_half_space(&mut model, &solid, Point::ORIGIN, T).is_err());

        let vertex = model.add_point(Point::ORIGIN);
        assert!(make_half_space(&mut model, &vertex, Point::ORIGIN, T).is_err());
    }

    #[test]
    fn it_reaches_only_as_far_as_its_surface_says() {
        // The documented limitation, pinned so it cannot quietly become a
        // claim of infinity. The face is a plane with a declared domain, so the
        // solid is a very large region rather than a half space, and anything
        // that integrates over it is measuring that domain.
        let mut model = Model::new();
        let face = ground(&mut model);
        let built = make_half_space(&mut model, &face, Point::new(0.0, 0.0, 1.0), T).unwrap();

        // The bound comes back *empty*, which is the honest answer and a
        // better one than a very large box: `surface_bounds` refuses to bound
        // an unbounded plane rather than quoting its declared extent, so
        // nothing downstream mistakes that extent for the shape's size.
        let bounds = crate::shape_bounds(&model, &built.shape, T).unwrap();
        assert!(
            bounds.is_empty(),
            "an unbounded plane should decline to bound itself, got {bounds:?}"
        );
        let _ = Direction::Z;
    }
}
