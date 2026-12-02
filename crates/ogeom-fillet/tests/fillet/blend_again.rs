//! Faces the blend engine builds round a closed surface, blended again: a
//! bore's wall and top after its rim is chamfered, a post's wall and the
//! block's top after its foot is rounded. Each face's rings must close in
//! its surface's chart for the face blend's cuts to find them.
#![allow(
    deprecated,
    reason = "exercises the edge-blend calls BlendRequest replaces"
)]
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::SurfaceKind;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A frame at `(x, y, z)` with its axis along `axis`.
fn frame(x: f64, y: f64, z: f64, axis: Vector) -> Frame {
    let axis = Direction::new(axis, T).unwrap();
    let across = Direction::new(axis.vector().cross(Vector::new(0.3, 0.5, 0.7)), T).unwrap();
    Frame::new(Point::new(x, y, z), axis, across, T).unwrap()
}

/// A leaning axis, so no chart is the one a world-aligned solid gets.
fn leaning() -> Vector {
    Vector::new(0.300_882, -0.814_548, -0.495_965)
}

fn kind(m: &Model, face: &Shape) -> SurfaceKind {
    use ogeom_geom::Surface as _;
    let data = m.node(face).unwrap().data().as_face().unwrap();
    m.geometry().surface(data.surface).unwrap().kind()
}

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// The face of `want` holding the point `at`, a point of its surface.
fn face_at(m: &Model, solid: &Shape, want: SurfaceKind, at: Point) -> Shape {
    let found: Vec<Shape> = explore_unique(m, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| kind(m, f) == want)
        .filter(|f| {
            ogeom_algo::classify_on_face(m, f, at, ogeom_mesh::Deflection::default(), T).unwrap()
                == ogeom_algo::Containment::In
        })
        .collect();
    let [face] = found.as_slice() else {
        panic!("{} faces of {want:?} at {at:?}", found.len());
    };
    face.clone()
}

/// The circular edges between `a` and `b`.
fn rim(m: &Model, a: &Shape, b: &Shape) -> Vec<Shape> {
    let of_b = explore_unique(m, b, ShapeType::Edge).unwrap();
    explore_unique(m, a, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| of_b.iter().any(|x| x.is_same(e)))
        .collect()
}

/// A block 10 by 10 by 3 on a leaning axis, bored through with radius 1.5,
/// its top rim chamfered 0.1; then the bore's wall and the top blended at
/// 0.6. The ball rolls in the corner the chamfer leaves between them, and
/// the round takes off more than the chamfer did.
#[test]
fn a_chamfered_bore_s_wall_and_top_blend_again() {
    let mut m = Model::new();
    let base = frame(0.7, 1.4, -2.6, leaning());
    let axis = base.z().vector();
    let o = base.origin();
    let (x, y) = (base.x().vector(), base.y().vector());
    let corner = o - x * 5.0 - y * 5.0;
    let block_frame = Frame::new(corner, base.z(), base.x(), T).unwrap();
    let block = ogeom_algo::make_box(&mut m, block_frame, (10.0, 10.0, 3.0), T)
        .unwrap()
        .shape;
    let drill = ogeom_algo::make_cylinder(
        &mut m,
        Frame::new(o - axis * 1.0, base.z(), base.x(), T).unwrap(),
        1.5,
        5.0,
        T,
    )
    .unwrap()
    .shape;
    let bored = ogeom_bool::cut(&mut m, &block, &drill, T).unwrap().shape;
    let top_at = o + axis * 3.0;
    let wall = face_at(
        &m,
        &bored,
        SurfaceKind::Cylinder,
        o + axis * 1.5 + (x * 0.6 + y * 0.8) * 1.5,
    );
    let top = face_at(&m, &bored, SurfaceKind::Plane, top_at + x * 3.0);
    let edges = rim(&m, &wall, &top);
    assert!(!edges.is_empty());
    let chamfered = ogeom_fillet::chamfer_edges(&mut m, &bored, &edges, 0.1, T)
        .unwrap()
        .shape;
    let before = volume(&m, &chamfered);
    let wall = face_at(
        &m,
        &chamfered,
        SurfaceKind::Cylinder,
        o + axis * 1.5 + (x * 0.6 + y * 0.8) * 1.5,
    );
    let top = face_at(&m, &chamfered, SurfaceKind::Plane, top_at + x * 3.0);
    let blended = ogeom_fillet::blend_faces(&mut m, &chamfered, &wall, &top, 0.6, T).unwrap();
    assert!(ogeom_algo::check(&m, &blended.shape, T).unwrap().is_valid());
    let after = volume(&m, &blended.shape);
    // The round of 0.6 over the sharp corner takes off (1 - pi/4) 0.36 of
    // section, the chamfer half of 0.01; turned about the axis at a radius
    // past the bore's.
    assert!(after < before, "{after} against {before}");
    let section = (1.0 - core::f64::consts::FRAC_PI_4) * 0.36 - 0.005;
    let most = section * core::f64::consts::TAU * (1.5 + 0.6);
    assert!(before - after < most, "{} past {most}", before - after);
}

/// A post of radius 2, 3.5 tall, fused on a block 12 by 8 by 1 on a
/// leaning axis, its foot rounded 0.1; then the post's wall and the block's
/// top blended at 0.25. The ball rolls in the corner the round leaves, and
/// the blend fills more than the round did.
#[test]
fn a_rounded_post_s_foot_blends_again() {
    let mut m = Model::new();
    let base = frame(-2.4, 1.9, 2.5, leaning());
    let axis = base.z().vector();
    let o = base.origin();
    let (x, y) = (base.x().vector(), base.y().vector());
    let corner = o - x * 6.0 - y * 4.0;
    let block_frame = Frame::new(corner, base.z(), base.x(), T).unwrap();
    let block = ogeom_algo::make_box(&mut m, block_frame, (12.0, 8.0, 1.0), T)
        .unwrap()
        .shape;
    let post = ogeom_algo::make_cylinder(
        &mut m,
        Frame::new(o + axis * 0.5, base.z(), base.x(), T).unwrap(),
        2.0,
        4.0,
        T,
    )
    .unwrap()
    .shape;
    let solid = ogeom_bool::fuse(&mut m, &block, &post, T).unwrap().shape;
    let foot_at = o + axis * 1.0;
    let wall = face_at(
        &m,
        &solid,
        SurfaceKind::Cylinder,
        foot_at + axis * 1.0 + (x * 0.6 + y * 0.8) * 2.0,
    );
    let top = face_at(&m, &solid, SurfaceKind::Plane, foot_at + x * 4.0);
    let edges = rim(&m, &wall, &top);
    assert!(!edges.is_empty());
    let rounded = ogeom_fillet::fillet_edges(&mut m, &solid, &edges, 0.1, T)
        .unwrap()
        .shape;
    let before = volume(&m, &rounded);
    let wall = face_at(
        &m,
        &rounded,
        SurfaceKind::Cylinder,
        foot_at + axis * 2.0 + (x * 0.6 + y * 0.8) * 2.0,
    );
    let top = face_at(&m, &rounded, SurfaceKind::Plane, foot_at + x * 4.0);
    let blended = ogeom_fillet::blend_faces(&mut m, &rounded, &wall, &top, 0.25, T).unwrap();
    assert!(ogeom_algo::check(&m, &blended.shape, T).unwrap().is_valid());
    let after = volume(&m, &blended.shape);
    // The fill of 0.25 in the sharp corner adds (1 - pi/4) 0.0625 of
    // section, the round of 0.1 had (1 - pi/4) 0.01; turned about the axis
    // at a radius past the post's.
    assert!(after > before, "{after} against {before}");
    let section = (1.0 - core::f64::consts::FRAC_PI_4) * (0.0625 - 0.01);
    let most = section * core::f64::consts::TAU * (2.0 + 0.25);
    assert!(after - before < most, "{} past {most}", after - before);
}

/// A block bored through on a leaning frame, its top rim chamfered by the
/// blend engine, which leaves one arc of the chamfer's foot on parameters
/// past the end of its circle's turn; then the wall and the top blended at
/// a radius that swallows the chamfer. The cut that takes the round off
/// must image that arc onto the wall over the arc's own range.
/// The round past the chamfer leaves the solid a round on the sharp rim
/// would: by Pappus, the spandrel of the sharp corner, `(1 - pi/4) r^2`,
/// turned about the axis at its centroid, `r (10 - 3 pi) / (12 - 3 pi)`
/// out from the bore's wall.
#[test]
fn a_chamfered_bore_whose_rim_arc_runs_past_the_turn_blends_again() {
    use core::f64::consts::PI;
    let mut m = Model::new();
    let z = Direction::new(Vector::new(0.754_199, 0.551_889, 0.355_813), T).unwrap();
    let x = Direction::new(Vector::new(0.0, 0.541_864, -0.840_466), T).unwrap();
    let base = Frame::new(Point::new(2.414_492, -2.790_763, 2.248_487), z, x, T).unwrap();
    let (axis, o) = (base.z().vector(), base.origin());
    let (x, y) = (base.x().vector(), base.y().vector());
    let (w, d, h, bore, bevel, radius) = (9.4321, 6.6697, 3.3337, 1.6019, 0.064_742_8, 0.765_911);
    let block_frame = Frame::new(o - x * (w / 2.0) - y * (d / 2.0), base.z(), base.x(), T).unwrap();
    let block = ogeom_algo::make_box(&mut m, block_frame, (w, d, h), T)
        .unwrap()
        .shape;
    let drill = ogeom_algo::make_cylinder(
        &mut m,
        Frame::new(o - axis, base.z(), base.x(), T).unwrap(),
        bore,
        h + 2.0,
        T,
    )
    .unwrap()
    .shape;
    let bored = ogeom_bool::cut(&mut m, &block, &drill, T).unwrap().shape;
    let on_wall = o + axis * (h / 2.0 - bevel) + (x * 2f64.cos() + y * 2f64.sin()) * bore;
    let on_top = o + axis * h + (x * 2f64.cos() + y * 2f64.sin()) * (bore + d / 4.0);
    let wall = face_at(&m, &bored, SurfaceKind::Cylinder, on_wall);
    let top = face_at(&m, &bored, SurfaceKind::Plane, on_top);
    let edges = rim(&m, &wall, &top);
    assert!(!edges.is_empty());
    let chamfered = ogeom_fillet::BlendRequest::new()
        .chamfer(edges, bevel)
        .build(&mut m, &bored, T)
        .unwrap()
        .shape;
    let wall = face_at(&m, &chamfered, SurfaceKind::Cylinder, on_wall);
    let top = face_at(&m, &chamfered, SurfaceKind::Plane, on_top);
    let blended = ogeom_fillet::blend_faces(&mut m, &chamfered, &wall, &top, radius, T).unwrap();
    assert!(ogeom_algo::check(&m, &blended.shape, T).unwrap().is_valid());
    let after = volume(&m, &blended.shape);
    let spandrel = (1.0 - PI / 4.0) * radius * radius;
    let centroid = radius * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    // A millionth of the ring the round takes off: the chamfer it swallows
    // is near two hundredths of that ring, so any of it left fails here.
    let ring = spandrel * 2.0 * PI * (bore + centroid);
    let expected = (w * d - PI * bore * bore) * h - ring;
    assert!(
        (after - expected).abs() < 1e-6 * ring,
        "{after} against {expected}"
    );
}

/// A post of radius 1.5 leaning 12 degrees toward `+x`, fused on a block
/// 10 by 10 by 1 with its foot rounded 0.1, and a diamond pocket cut into
/// the top beside it, its corner `d` across the line where a ball of 0.6
/// in front of the post's wall and the top touches the top (at `+y` of the
/// post, where that line runs along `x`; negative `d` keeps the pocket
/// clear of it). The wall and the top blended at 0.6: the volume after.
fn post_beside_a_pocket(d: f64) -> f64 {
    let (post, r, lean) = (1.5_f64, 0.6_f64, 12.0_f64.to_radians());
    let mut m = Model::new();
    let block = ogeom_algo::make_box(&mut m, Frame::WORLD, (10.0, 10.0, 1.0), T)
        .unwrap()
        .shape;
    let foot = Point::new(5.0, 4.0, 1.0);
    let axis = Vector::new(lean.sin(), 0.0, lean.cos());
    let sunk = 0.5 / lean.cos();
    let at = Frame::new(
        foot - axis * sunk,
        Direction::new(axis, T).unwrap(),
        Direction::Y,
        T,
    )
    .unwrap();
    let drum = ogeom_algo::make_cylinder(&mut m, at, post, sunk + 3.0, T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::fuse(&mut m, &block, &drum, T).unwrap().shape;
    // The ball's centre stands r over the top and post + r from the axis,
    // whose point r over the top is r tan(lean) along x from the foot: at
    // +y the ball touches the top post + r beyond that point.
    let reach = foot.y + post + r;
    let corner = Point::new(foot.x + r * lean.tan(), reach - d, 0.6);
    let diagonal = Direction::new(Vector::new(1.0, 1.0, 0.0), T).unwrap();
    let pocket = Frame::new(corner, Direction::Z, diagonal, T).unwrap();
    let pocket = ogeom_algo::make_box(&mut m, pocket, (0.8, 0.8, 1.0), T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::cut(&mut m, &solid, &pocket, T).unwrap().shape;
    let wall_at = foot + axis * 2.0 - Vector::new(0.0, post, 0.0);
    let top_at = Point::new(1.0, 1.0, 1.0);
    let wall = face_at(&m, &solid, SurfaceKind::Cylinder, wall_at);
    let top = face_at(&m, &solid, SurfaceKind::Plane, top_at);
    let edges = rim(&m, &wall, &top);
    assert!(!edges.is_empty());
    let rounded = ogeom_fillet::fillet_edges(&mut m, &solid, &edges, 0.1, T)
        .unwrap()
        .shape;
    let wall = face_at(&m, &rounded, SurfaceKind::Cylinder, wall_at);
    let top = face_at(&m, &rounded, SurfaceKind::Plane, top_at);
    let blended = ogeom_fillet::blend_faces(&mut m, &rounded, &wall, &top, r, T)
        .unwrap_or_else(|e| panic!("pocket {d} across the line: {e}"));
    assert!(ogeom_algo::check(&m, &blended.shape, T).unwrap().is_valid());
    volume(&m, &blended.shape)
}

/// The leaning post's wall and the top blended again round its whole foot
/// but where a pocket's corner reaches across the top's line of contact.
/// There the ball leaves the top over a chord of about `2 d`: 0.1 for the
/// wide pocket, 8e-3 for the narrow one, about one step of the ball rolled
/// round the foot. Each blend is capped at its gap and leaves out the fill
/// over it, which the blend with the pocket clear of the line keeps.
///
/// The fill left out is its section, `(1 - pi/4) (0.6^2 - 0.1^2)` in the
/// right corner at `+y`, swept over the gap at a radius about the axis
/// between the wall's 1.5 and the contact's 2.1 against the chord's own
/// 2.1: per unit of `d`, between `2 A 1.5 / 2.1` and `2 A`. Both gaps must
/// leave out the same fill per unit of `d`, within 5 % (the chord's
/// curvature and the caps' slant are second order in `d`).
#[test]
#[ignore = "heavy"]
fn a_blend_round_a_foot_caps_at_a_gap_one_step_wide() {
    let whole = post_beside_a_pocket(-0.05);
    let (wide, narrow) = (0.05, 0.004);
    let per_d = |d: f64| (whole - post_beside_a_pocket(d)) / d;
    let (wide, narrow) = (per_d(wide), per_d(narrow));
    let section = (1.0 - core::f64::consts::FRAC_PI_4) * (0.36 - 0.01);
    let (least, most) = (2.0 * section * 1.5 / 2.1, 2.0 * section);
    for rate in [wide, narrow] {
        assert!(
            (least..most).contains(&rate),
            "{rate} per unit of d, outside {least}..{most}"
        );
    }
    assert!(
        (narrow - wide).abs() < 0.05 * wide,
        "the narrow gap leaves out {narrow} per unit of d, the wide {wide}"
    );
}

/// The same blend where the pocket's corner reaches less than a step of
/// the ball across the top's line of contact: a gap off the top that no
/// station of the march falls in. Each blend is capped there as the
/// wider gaps are, not bridged over the corner on no support.
///
/// The fill left out grows by the same amount per unit of `d` once the
/// round is capped at the gap: its section swept over a chord of about
/// `2 d`, the chord's curvature and the caps' slant second order. The two
/// narrow gaps must leave out what the line through the two gaps a station
/// falls in, `d = 0.0035` and `0.004`, gives at their `d`, within 1 %.
/// Bridged, a gap leaves out nothing.
#[test]
#[ignore = "heavy"]
fn a_blend_round_a_foot_caps_at_a_gap_narrower_than_a_step() {
    let whole = post_beside_a_pocket(-0.05);
    let left_out = |d: f64| whole - post_beside_a_pocket(d);
    let (a, b) = (0.0035, 0.004);
    let (at_a, at_b) = (left_out(a), left_out(b));
    let rate = (at_b - at_a) / (b - a);
    for d in [0.002, 0.003] {
        let trend = rate.mul_add(d - a, at_a);
        let measured = left_out(d);
        assert!(
            (measured - trend).abs() < 0.01 * trend,
            "pocket {d} across the line leaves out {measured}, the trend {trend}"
        );
    }
}
