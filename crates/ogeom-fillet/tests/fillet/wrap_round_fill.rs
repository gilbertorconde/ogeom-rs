//! A concave round whose ball rests on the far edge of the narrow face
//! beside it, asked with a convex edge that ends where it ends: the convex
//! round is carried round the fill's end.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_4, PI};
use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::{Curve3d as _, SurfaceGeometry, Transformable as _};
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The seam's radius, the narrow face's width up its slope, and its lean
/// back from upright.
const RS: f64 = 0.6;
const WIDE: f64 = 0.25;
const LEAN: f64 = PI / 12.0;

/// The volume of `s`. Its faces are planes, cylinders and tori, which the
/// volume integrates in closed form, so the chord asked for does not enter
/// it (the test reads it at two chords a thousandfold apart).
fn volume(m: &Model, s: &Shape) -> f64 {
    let at = |chord| {
        let deflection = ogeom_mesh::Deflection {
            chord,
            ..ogeom_mesh::Deflection::default()
        };
        ogeom_algo::volume_properties(m, s, deflection, T)
            .unwrap()
            .mass
    };
    let (fine, coarse) = (at(1e-6), at(1e-3));
    assert!(
        (fine - coarse).abs() < 1e-12,
        "a volume read from a mesh: {fine} at a fine chord, {coarse} at a coarse one"
    );
    fine
}

/// The edge of `s` from `a` to `b`, either way round.
fn edge_between(m: &Model, s: &Shape, a: Point, b: Point) -> Shape {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let Some((c, (lo, hi))) = ogeom_algo::placed_edge_curve(m, e, T).unwrap() else {
                return false;
            };
            let (p, q) = (c.point_at(lo, T).unwrap(), c.point_at(hi, T).unwrap());
            (p.distance(a) < 1e-7 && q.distance(b) < 1e-7)
                || (p.distance(b) < 1e-7 && q.distance(a) < 1e-7)
        })
        .expect("the edge")
}

/// A box on `frame`'s axes, from its origin.
fn block(m: &mut Model, at: Point, z: Vector, x: Vector, size: (f64, f64, f64)) -> Shape {
    let frame = Frame::new(
        at,
        Direction::new(z, T).unwrap(),
        Direction::new(x, T).unwrap(),
        T,
    )
    .unwrap();
    ogeom_algo::make_box(m, frame, size, T).unwrap().shape
}

/// A block 10 by 10 by 2 whose top `F1` is crossed along y = 5 by a slab
/// leaning back `lean` from upright, standing out of it `WIDE` up its
/// front face before its top edge, which runs level, parallel to `F1`.
/// The slab overhangs the block's side x = 0 and ends flush with its side
/// x = 10, one plane `G` with the slab's side: the seam ends there in a
/// vertex of `F1`, `G` and the slab's front, where the block's top edge on
/// that side, convex, meets it.
fn leaning_slab(m: &mut Model, lean: f64) -> Shape {
    slab_from(m, lean, -1.0)
}

/// [`leaning_slab`] with the slab starting at `x0` along the block's top.
fn slab_from(m: &mut Model, lean: f64, x0: f64) -> Shape {
    let a = block(
        m,
        Point::ORIGIN,
        Vector::new(0.0, 0.0, 1.0),
        Vector::new(1.0, 0.0, 0.0),
        (10.0, 10.0, 2.0),
    );
    let up = Vector::new(0.0, lean.sin(), lean.cos());
    let below = 1.0;
    let at = Point::new(x0, 5.0, 2.0) - up * below;
    let b = block(
        m,
        at,
        up,
        Vector::new(1.0, 0.0, 0.0),
        (10.0 - x0, 3.0, below + WIDE),
    );
    ogeom_bool::fuse(m, &a, &b, T).unwrap().shape
}

/// The seam's fill, in the section square to it: its axis's y and z, and
/// the angle about the axis from straight down to the narrow face's far
/// edge, on which the ball rests. The ball's centre stands `RS` over `F1`
/// and `RS` from the far edge.
fn fill_axis() -> (f64, f64, f64) {
    let (y, z) = (5.0 + WIDE * LEAN.sin(), 2.0 + WIDE * LEAN.cos());
    let centre = (y - (RS * RS - (2.0 + RS - z).powi(2)).sqrt(), 2.0 + RS);
    let far = (y - centre.0).atan2(centre.1 - z);
    (centre.0, centre.1, far)
}

/// The volume of `s` inside the box from `lo` to `hi`.
fn within(m: &mut Model, s: &Shape, lo: Point, hi: Point) -> f64 {
    let size = hi - lo;
    let window = block(
        m,
        lo,
        Vector::new(0.0, 0.0, 1.0),
        Vector::new(1.0, 0.0, 0.0),
        (size.x, size.y, size.z),
    );
    let common = ogeom_bool::common(m, s, &window, T).unwrap().shape;
    volume(m, &common)
}

/// The volume of `s` in the wedge about the fill's axis from straight down
/// to `upto` toward the slab, for x from 9 to 11.
fn in_wedge(m: &mut Model, s: &Shape, upto: f64) -> f64 {
    let (cy, cz, _) = fill_axis();
    let x = Vector::new(1.0, 0.0, 0.0);
    let reach = 5.0;
    let past_down = block(
        m,
        Point::new(9.0, cy, cz + reach),
        Vector::new(0.0, 1.0, 0.0),
        x,
        (2.0, 2.0 * reach, reach),
    );
    let before_upto = Vector::new(0.0, -upto.cos(), -upto.sin());
    let across = before_upto.cross(x);
    let before = block(
        m,
        Point::new(9.0, cy, cz) - across * reach,
        before_upto,
        x,
        (2.0, 2.0 * reach, reach),
    );
    let wedge = ogeom_bool::common(m, &past_down, &before, T).unwrap().shape;
    let common = ogeom_bool::common(m, s, &wedge, T).unwrap().shape;
    volume(m, &common)
}

/// The kind of surface `face` lies on, placed.
fn surface_of(m: &Model, face: &Shape) -> SurfaceGeometry {
    let data = m.node(face).unwrap().data().as_face().unwrap();
    m.geometry()
        .surface(data.surface)
        .unwrap()
        .clone()
        .transformed(&face.transform(m.datums()).unwrap(), T)
        .unwrap()
}

/// Whether `face` lies on the plane `normal . x = offset`.
fn on_plane(m: &Model, face: &Shape, normal: Vector, offset: f64) -> bool {
    let SurfaceGeometry::Plane(placed) = surface_of(m, face) else {
        return false;
    };
    let plane = placed.plane();
    let n = plane.normal().vector();
    n.cross(normal).magnitude() < 1e-9
        && (plane.origin().to_vector().dot(normal) - offset).abs() < 1e-9
}

/// Whether `c` is the seam's fill: radius `RS` about its axis.
fn is_fill(c: ogeom_math::Cylinder) -> bool {
    let (cy, cz, _) = fill_axis();
    let axis = c.axis();
    let off = axis.location - Point::new(0.0, cy, cz);
    let along = axis.direction.vector();
    (c.radius() - RS).abs() < 1e-9
        && along.cross(Vector::new(1.0, 0.0, 0.0)).magnitude() < 1e-9
        && off.cross(Vector::new(1.0, 0.0, 0.0)).magnitude() < 1e-9
}

/// The seam and the block's convex top edge at x = 10, which ends at the
/// seam's end, rounded together: the seam at `RS`, the convex edge at `rc`.
/// The convex round runs along the block's top edge as the cylinder a
/// radius in from `F1` and `G`, then round the fill's end as the torus on
/// the fill's axis, of major radius `RS + rc` and minor radius `rc`.
fn wraps_round_the_fill(rc: f64) {
    let mut m = Model::new();
    let solid = leaning_slab(&mut m, LEAN);
    let seam = edge_between(
        &m,
        &solid,
        Point::new(0.0, 5.0, 2.0),
        Point::new(10.0, 5.0, 2.0),
    );
    let convex = edge_between(
        &m,
        &solid,
        Point::new(10.0, 0.0, 2.0),
        Point::new(10.0, 5.0, 2.0),
    );
    let filled = BlendRequest::new()
        .round([seam.clone()], RS)
        .build(&mut m, &solid, T)
        .unwrap()
        .shape;
    let rounded = BlendRequest::new()
        .round([seam], RS)
        .round([convex.clone()], rc)
        .build(&mut m, &solid, T)
        .unwrap();
    let built = rounded.shape.clone();
    assert!(ogeom_algo::check(&m, &built, T).unwrap().is_valid());

    // The convex edge's round is its band along the edge and the torus
    // round the fill's end.
    let kinds: Vec<SurfaceGeometry> = rounded
        .history
        .generated(&convex)
        .iter()
        .map(|f| surface_of(&m, f))
        .collect();
    assert!(
        kinds
            .iter()
            .any(|k| matches!(k, SurfaceGeometry::Cylinder(_)))
            && kinds.iter().any(|k| matches!(k, SurfaceGeometry::Torus(_))),
        "the convex edge's round in its history: {kinds:?}"
    );

    // Along the block's top edge the round takes (1 - pi / 4) rc^2 off
    // each unit of length.
    let along = (Point::new(8.0, 0.5, 0.0), Point::new(11.0, 3.5, 3.0));
    let taken = within(&mut m, &solid, along.0, along.1) - within(&mut m, &built, along.0, along.1);
    let want = (1.0 - FRAC_PI_4) * rc * rc * 3.0;
    assert!(
        (taken - want).abs() < 1e-9,
        "the convex round takes {taken} along the edge, not {want}"
    );

    // Round the fill's end the section the round takes, in the plane
    // through the fill's axis, is the same corner: area (1 - pi / 4) rc^2,
    // its centroid (10 - 3 pi) / (3 (4 - pi)) rc out from the fill. Swept
    // an angle about the axis it takes that area times the angle times
    // its centroid's distance from the axis (Pappus).
    let (cy, cz, far) = fill_axis();
    let upto = 0.5 * far;
    let area = (1.0 - FRAC_PI_4) * rc * rc;
    let centroid = RS + rc * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want = area * centroid * upto;
    let taken = in_wedge(&mut m, &filled, upto) - in_wedge(&mut m, &built, upto);
    assert!(
        (taken - want).abs() < 1e-9,
        "the convex round takes {taken} round the fill's end, not {want}"
    );

    // No wall is left where the two meet, square to the edge at the fill's
    // contact, and no sharp edge where the fill met `G`: a face on the
    // torus on the fill's axis takes the corner.
    let faces = explore_unique(&m, &built, ShapeType::Face).unwrap();
    assert!(
        !faces
            .iter()
            .any(|f| on_plane(&m, f, Vector::new(0.0, 1.0, 0.0), cy)),
        "a wall square to the convex edge where it meets the fill"
    );
    for edge in explore_unique(&m, &built, ShapeType::Edge).unwrap() {
        let pair = ogeom_topo::ancestors_of(&m, &built, &edge, ShapeType::Face).unwrap();
        let on_g = pair
            .iter()
            .any(|f| on_plane(&m, f, Vector::new(1.0, 0.0, 0.0), 10.0));
        let on_fill = pair.iter().any(
            |f| matches!(surface_of(&m, f), SurfaceGeometry::Cylinder(c) if is_fill(c.cylinder())),
        );
        assert!(!(on_g && on_fill), "the fill's end arc left sharp");
    }
    let torus = faces.iter().find_map(|f| match surface_of(&m, f) {
        SurfaceGeometry::Torus(t) => Some(t.torus()),
        _ => None,
    });
    let torus = torus.expect("a face on a torus round the fill's end");
    let axis = torus.axis();
    assert!(
        axis.direction
            .vector()
            .cross(Vector::new(1.0, 0.0, 0.0))
            .magnitude()
            < 1e-9
    );
    let centre = torus.centre();
    assert!(
        centre.distance(Point::new(10.0 - rc, cy, cz)) < 1e-9,
        "the torus centred at {centre:?}"
    );
    assert!((torus.major_radius() - (RS + rc)).abs() < 1e-9);
    assert!((torus.minor_radius() - rc).abs() < 1e-9);
}

#[test]
fn a_convex_round_at_a_rolled_seam_s_end_wraps_round_its_fill() {
    wraps_round_the_fill(RS);
}

#[test]
fn a_smaller_convex_round_at_a_rolled_seam_s_end_wraps_round_its_fill() {
    wraps_round_the_fill(0.4);
}

/// Leaning back further, the slab's front comes down under `F1` into the
/// convex band before the band reaches the fill's contact (the front is
/// 0.01 short of it a radius below `F1`), so the band and the round about
/// the fill's end do not meet whole in one section: the request keeps its
/// refusal by name.
#[test]
fn a_convex_round_the_narrow_face_leans_into_is_refused_by_name() {
    let mut m = Model::new();
    let solid = leaning_slab(&mut m, PI / 6.0);
    let seam = edge_between(
        &m,
        &solid,
        Point::new(0.0, 5.0, 2.0),
        Point::new(10.0, 5.0, 2.0),
    );
    let convex = edge_between(
        &m,
        &solid,
        Point::new(10.0, 0.0, 2.0),
        Point::new(10.0, 5.0, 2.0),
    );
    let refused = BlendRequest::new()
        .round([seam, convex], RS)
        .build(&mut m, &solid, T)
        .map(|_| ())
        .expect_err("a wall left between the bands")
        .to_string();
    assert!(
        refused.contains(
            "meets a convex round of the request at a vertex, a corner of both kinds past a \
             narrow face not built: the convex band and the round about the fill's end do not \
             meet whole where the fill touches the wide face"
        ),
        "{refused}"
    );
}

/// The seam and the convex edge of `solid`, the seam from `(x0, 5, 2)` to
/// `(x1, 5, 2)` and the convex edge from `(x2, 0, 2)` to `(x1, 5, 2)`.
fn seam_and_convex(m: &Model, solid: &Shape, x0: f64, x1: f64, x2: f64) -> (Shape, Shape) {
    let end = Point::new(x1, 5.0, 2.0);
    (
        edge_between(m, solid, Point::new(x0, 5.0, 2.0), end),
        edge_between(m, solid, Point::new(x2, 0.0, 2.0), end),
    )
}

/// The request's refusal.
fn refusal(m: &mut Model, solid: &Shape, request: &BlendRequest) -> String {
    request
        .build(m, solid, T)
        .map(|_| ())
        .expect_err("refused")
        .to_string()
}

/// The words the wrap's refusals all begin with, then `why`.
fn refused_for(refused: &str, why: &str) {
    assert!(
        refused.contains(&format!(
            "a corner of both kinds past a narrow face not built: {why}"
        )),
        "{refused}"
    );
}

/// `solid` less the box from `lo` to `hi`.
fn notched(m: &mut Model, solid: &Shape, lo: Point, hi: Point) -> Shape {
    let size = hi - lo;
    let tool = block(
        m,
        lo,
        Vector::new(0.0, 0.0, 1.0),
        Vector::new(1.0, 0.0, 0.0),
        (size.x, size.y, size.z),
    );
    ogeom_bool::cut(m, solid, &tool, T).unwrap().shape
}

/// The side face `G` reaches only `RS - 0.05` under the convex edge, all
/// along it, and steps down at its end: the convex round's ball, of radius
/// `RS`, touches `G` a radius under `F1`, 0.05 under `G`'s lower edge and
/// parallel to it, crossing no edge of `G`.
#[test]
fn a_side_face_short_of_the_convex_contact_along_the_edge_is_refused_by_name() {
    let mut m = Model::new();
    let solid = leaning_slab(&mut m, LEAN);
    let solid = notched(
        &mut m,
        &solid,
        Point::new(9.5, -1.0, -1.0),
        Point::new(11.0, 5.0, 2.0 - RS + 0.05),
    );
    let (seam, convex) = seam_and_convex(&m, &solid, 0.0, 10.0, 10.0);
    let refused = refusal(
        &mut m,
        &solid,
        &BlendRequest::new().round([seam, convex], RS),
    );
    refused_for(
        &refused,
        "the convex round's contact along the edge leaves the side face",
    );
}

/// `G` is notched up to 1.6 from y = 5 on, under the fill's end: the
/// contact round the fill's end, the circle of radius `2 RS` about the
/// fill's axis (2.6 up), stands at 1.475 where it reaches y = 5, under the
/// notch's top.
#[test]
fn a_side_face_short_of_the_contact_round_the_fill_s_end_is_refused_by_name() {
    let mut m = Model::new();
    let solid = leaning_slab(&mut m, LEAN);
    let solid = notched(
        &mut m,
        &solid,
        Point::new(9.5, 5.0, -1.0),
        Point::new(11.0, 8.0, 1.6),
    );
    let (seam, convex) = seam_and_convex(&m, &solid, 0.0, 10.0, 10.0);
    let refused = refusal(
        &mut m,
        &solid,
        &BlendRequest::new().round([seam, convex], RS),
    );
    refused_for(
        &refused,
        "the convex round's contact round the fill's end leaves the side face",
    );
}

/// A pocket 0.1 wide in `F1` across the line a radius in from the convex
/// edge, where the convex round's ball touches `F1`.
#[test]
fn a_wide_face_short_of_the_convex_contact_is_refused_by_name() {
    let mut m = Model::new();
    let solid = leaning_slab(&mut m, LEAN);
    let solid = notched(
        &mut m,
        &solid,
        Point::new(10.0 - RS - 0.05, 1.5, 1.5),
        Point::new(10.0 - RS + 0.05, 2.5, 3.0),
    );
    let (seam, convex) = seam_and_convex(&m, &solid, 0.0, 10.0, 10.0);
    let refused = refusal(
        &mut m,
        &solid,
        &BlendRequest::new().round([seam, convex], RS),
    );
    refused_for(
        &refused,
        "the convex round's contact along the edge leaves the wide face",
    );
}

/// The slab stands `RS - 0.05` along the block's top edge, so the fill is
/// that long along its axis: the convex round's ball touches the fill a
/// radius `RS` in from `G`, 0.05 past the fill's far end.
#[test]
fn a_fill_shorter_than_the_convex_radius_is_refused_by_name() {
    let mut m = Model::new();
    let x0 = 10.0 - RS + 0.05;
    let solid = slab_from(&mut m, LEAN, x0);
    let (seam, convex) = seam_and_convex(&m, &solid, x0, 10.0, 10.0);
    let refused = refusal(
        &mut m,
        &solid,
        &BlendRequest::new().round([seam, convex], RS),
    );
    refused_for(
        &refused,
        "the convex round's contact round the fill's end leaves the fill",
    );
}

/// `G` turned 10 degrees about the vertical through `(9, 5)`, and the
/// block's front cut square to the convex edge 4 back from the seam: the
/// convex round's contacts lie on `F1` and `G`, but the fill's axis, along
/// the seam, is not square to `G`.
#[test]
fn a_side_face_oblique_to_the_fill_is_refused_by_name() {
    let mut m = Model::new();
    let solid = leaning_slab(&mut m, LEAN);
    let turn = 10f64.to_radians();
    let normal = Vector::new(turn.cos(), turn.sin(), 0.0);
    let along = Vector::new(-turn.sin(), turn.cos(), 0.0);
    let end = Point::new(9.0, 5.0, 2.0);
    let far = end - along * 4.0;
    let down = Vector::new(0.0, 0.0, -12.0);
    let side = block(
        &mut m,
        end + down - along * 20.0,
        normal,
        along,
        (40.0, 24.0, 10.0),
    );
    let solid = ogeom_bool::cut(&mut m, &solid, &side, T).unwrap().shape;
    let front = block(
        &mut m,
        far + down - normal * 20.0,
        -along,
        normal,
        (40.0, 24.0, 10.0),
    );
    let solid = ogeom_bool::cut(&mut m, &solid, &front, T).unwrap().shape;
    let seam = edge_between(&m, &solid, Point::new(0.0, 5.0, 2.0), end);
    let convex = edge_between(&m, &solid, far, end);
    let refused = refusal(
        &mut m,
        &solid,
        &BlendRequest::new().round([seam, convex], RS),
    );
    refused_for(
        &refused,
        &format!("the fill is not a cylinder of radius {RS} about an axis square to the side face"),
    );
}

/// The convex edge asked at a second radius, refused by the request
/// before any round is tried; and an edge besides the two.
#[test]
fn a_request_past_the_two_edges_is_refused_by_name() {
    let mut m = Model::new();
    let solid = leaning_slab(&mut m, LEAN);
    let (seam, convex) = seam_and_convex(&m, &solid, 0.0, 10.0, 10.0);
    let twice = BlendRequest::new()
        .round([seam.clone(), convex.clone()], RS)
        .round([convex.clone()], 0.4);
    let refused = refusal(&mut m, &solid, &twice);
    assert!(
        refused.contains("an edge asked at two radii, 0.4 and another, rounds neither"),
        "{refused}"
    );
    let bottom = edge_between(
        &m,
        &solid,
        Point::new(0.0, 0.0, 0.0),
        Point::new(10.0, 0.0, 0.0),
    );
    let more = BlendRequest::new()
        .round([seam, convex], RS)
        .round([bottom], 0.3);
    refused_for(
        &refusal(&mut m, &solid, &more),
        "the request holds other edges",
    );
}

/// A block stepped down to a floor 10 over its base, swept 25 along x: the
/// step's foot (concave, its ball resting on the riser's top) and the
/// floor's edge on the end face x = 0 (convex), which ends at the foot's
/// end. Under the floor the end face stands 10 tall, so the convex round's
/// ball, touching it a radius under the floor, leaves it past a radius of
/// 10.
#[test]
fn a_convex_round_deeper_than_its_side_face_is_refused_by_name() {
    let mut m = Model::new();
    let points: Vec<Point> = [
        (0.0, 0.0),
        (30.0, 0.0),
        (30.0, 10.0),
        (15.0, 10.0),
        (15.0, 20.0),
        (0.0, 20.0),
    ]
    .iter()
    .map(|&(y, z)| Point::new(0.0, y, z))
    .collect();
    let wire = ogeom_algo::make_polygon(&mut m, &points, true, T)
        .unwrap()
        .shape;
    let plane = ogeom_geom::PlaneSurface::over(
        ogeom_math::Plane::through(Point::ORIGIN, Direction::X),
        (-1000.0, 1000.0),
        (-1000.0, 1000.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(&mut m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    let swept = ogeom_algo::make_prism(&mut m, &face, Vector::new(25.0, 0.0, 0.0), T)
        .unwrap()
        .shape;
    let solid = ogeom_algo::baked_shape(&mut m, &swept, T).unwrap().shape;
    let foot = edge_between(
        &m,
        &solid,
        Point::new(0.0, 15.0, 10.0),
        Point::new(25.0, 15.0, 10.0),
    );
    let side = edge_between(
        &m,
        &solid,
        Point::new(0.0, 15.0, 10.0),
        Point::new(0.0, 30.0, 10.0),
    );
    let refused = refusal(
        &mut m,
        &solid,
        &BlendRequest::new().round([foot, side], 10.0 * (1.0 + 1e-3)),
    );
    refused_for(
        &refused,
        "the convex round's contact along the edge leaves the side face",
    );
}
