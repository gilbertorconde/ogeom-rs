//! Faces the blend engine builds round a closed surface, blended again: a
//! bore's wall and top after its rim is chamfered, a post's wall and the
//! block's top after its foot is rounded. Each face's rings must close in
//! its surface's chart for the face blend's cuts to find them.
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
    let chamfered = ogeom_fillet::BlendRequest::new()
        .chamfer(edges.iter().cloned(), 0.1)
        .build(&mut m, &bored, T)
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
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(edges.iter().cloned(), 0.1)
        .build(&mut m, &solid, T)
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

/// A post of radius 1.5 leaning 12 degrees toward `+x`, its seam at
/// `seam`, fused on a block 10 by 10 by 1 with its foot rounded 0.1, and a
/// diamond pocket cut into the top beside it, its corner `d` across the
/// line where a ball of 0.6 in front of the post's wall and the top touches
/// the top (at `+y` of the post, where that line runs along `x`; negative
/// `d` keeps the pocket clear of it): the solid, its wall and its top.
fn pocketed_post(d: f64, seam: Direction) -> (Model, Shape, Shape, Shape) {
    let (post, lean) = (1.5_f64, 12.0_f64.to_radians());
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
        seam,
        T,
    )
    .unwrap();
    let drum = ogeom_algo::make_cylinder(&mut m, at, post, sunk + 3.0, T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::fuse(&mut m, &block, &drum, T).unwrap().shape;
    let corner = pocket_corner(d);
    let diagonal = Direction::new(Vector::new(1.0, 1.0, 0.0), T).unwrap();
    let pocket = Frame::new(
        Point::new(corner.x, corner.y, 0.6),
        Direction::Z,
        diagonal,
        T,
    )
    .unwrap();
    let pocket = ogeom_algo::make_box(&mut m, pocket, (0.8, 0.8, 1.0), T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::cut(&mut m, &solid, &pocket, T).unwrap().shape;
    let wall_at = foot + axis * 2.0 - seam.vector() * post;
    let top_at = Point::new(1.0, 1.0, 1.0);
    let wall = face_at(&m, &solid, SurfaceKind::Cylinder, wall_at);
    let top = face_at(&m, &solid, SurfaceKind::Plane, top_at);
    let edges = rim(&m, &wall, &top);
    assert!(!edges.is_empty());
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(edges.iter().cloned(), 0.1)
        .build(&mut m, &solid, T)
        .unwrap()
        .shape;
    let wall = face_at(&m, &rounded, SurfaceKind::Cylinder, wall_at);
    let top = face_at(&m, &rounded, SurfaceKind::Plane, top_at);
    (m, rounded, wall, top)
}

/// The corner of [`pocketed_post`]'s pocket on the top. The ball's centre
/// stands 0.6 over the top and 2.1 from the axis, whose point 0.6 over the
/// top is `0.6 tan(lean)` along `x` from the foot: at `+y` the ball touches
/// the top 2.1 beyond that point.
fn pocket_corner(d: f64) -> Point {
    Point::new(5.0 + 0.6 * 12.0_f64.to_radians().tan(), 4.0 + 2.1 - d, 1.0)
}

/// How far `p` lies inside [`pocketed_post`]'s pocket, square to its
/// nearest side; negative outside it.
fn into_pocket(p: Point, d: f64) -> f64 {
    let corner = pocket_corner(d);
    let (x, y) = (p.x - corner.x, p.y - corner.y);
    let (u, v) = ((x + y) * 0.5_f64.sqrt(), (y - x) * 0.5_f64.sqrt());
    u.min(v).min(0.8 - u).min(0.8 - v)
}

/// [`pocketed_post`]'s wall and top blended at 0.6: the volume after.
fn post_beside_a_pocket(d: f64) -> f64 {
    let (mut m, rounded, wall, top) = pocketed_post(d, Direction::Y);
    let blended = ogeom_fillet::blend_faces(&mut m, &rounded, &wall, &top, 0.6, T)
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

/// [`pocketed_post`]'s wall and top rounded at 0.6 as separate faces, left
/// as they are, the post's seam at `seam`: the round's area, and how far
/// its line of contact on the top runs into the pocket at most.
fn round_beside_a_pocket(d: f64, seam: Direction) -> (f64, f64) {
    let (mut m, _, wall, top) = pocketed_post(d, seam);
    let round = ogeom_fillet::fillet_faces(&mut m, &wall, &top, 0.6, false, T)
        .unwrap_or_else(|e| panic!("pocket {d} across the line, seam {seam:?}: {e}"))
        .shape;
    let area = ogeom_algo::surface_properties(&m, &round, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass;
    let fine = ogeom_mesh::Deflection {
        chord: 1e-5,
        ..ogeom_mesh::Deflection::default()
    };
    let mut on_top = 0;
    let mut deepest = f64::NEG_INFINITY;
    for edge in explore_unique(&m, &round, ShapeType::Edge).unwrap() {
        let line = ogeom_mesh::polyline_of_edge(&m, &edge, fine, T).unwrap();
        if line.iter().any(|p| (p.z - 1.0).abs() > 1e-6) {
            continue;
        }
        on_top += 1;
        for w in line.windows(2) {
            for k in 0..=16 {
                let p = w[0] + (w[1] - w[0]) * (f64::from(k) / 16.0);
                deepest = deepest.max(into_pocket(p, d));
            }
        }
    }
    assert!(
        on_top > 0,
        "pocket {d}: no edge of the round lies on the top"
    );
    (area, deepest)
}

/// The same corner rounded between the wall and the top taken as separate
/// faces, where only a spread of the march's stations is read: the gap off
/// the top falls between two read stations, and for `d` up to 0.004 within
/// one step of the march. Each round is capped at the gap, never bridged.
///
/// The round's line of contact on the top must stay out of the pocket, to
/// within 1e-6; bridged, it runs about `d / sqrt 2` into it. The round's
/// area left out grows by the same amount per unit of `d`, its arc swept
/// over a chord of about `2 d`: the narrow gaps must leave out what the
/// line through `d = 0.0035` and `0.004` gives at their `d`, within 1 %.
/// Bridged, a gap leaves out nothing.
///
/// The post's seam is turned to `-y`, away from the pocket, and to `+y`,
/// across the gap, where the loop is opened. The part is mirror symmetric
/// about the plane through the post's axis and `y` either way, and a
/// capped round is opened in the gap on that plane either way, so the two
/// rounds' areas must agree to 1e-9 of the area. The round with the pocket
/// clear is closed, its band's seam where the march starts, which turns
/// with the post's seam: the two are fitted through different stations,
/// each far inside its target, and must agree to 1e-7.
#[test]
#[ignore = "heavy"]
fn a_round_between_separate_faces_caps_at_a_gap_between_read_stations() {
    let left_out = |d: f64| {
        let mut areas = [0.0; 2];
        for (k, seam) in [-Direction::Y, Direction::Y].into_iter().enumerate() {
            let (area, deepest) = round_beside_a_pocket(d, seam);
            assert!(
                d < 0.0 || deepest < 1e-6,
                "pocket {d}, seam {seam:?}: the line of contact runs {deepest} into it"
            );
            if d < 0.0 {
                assert!(deepest < 0.0, "the pocket clear of the line: {deepest}");
            }
            areas[k] = area;
        }
        let bound = if d < 0.0 { 1e-7 } else { 1e-9 };
        assert!(
            (areas[0] - areas[1]).abs() <= bound * areas[0],
            "pocket {d}: the round has area {} with the seam away from the pocket, {} with it \
             toward the pocket",
            areas[0],
            areas[1]
        );
        areas[0]
    };
    let whole = left_out(-0.05);
    let left_out = |d: f64| whole - left_out(d);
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
    // A gap several read stations wide, opened in its middle.
    left_out(0.05);
}

/// A cone fused on a block on a leaning frame, its foot rounded small; then
/// the cone's wall and the block's top filleted as a sheet with a ball that
/// swallows the round. The line of contact on the wall closes a full turn
/// on a vertex a hair from where the cut ended it, so the edges moved onto
/// that vertex must still meet it. Every point of the round is a ball's
/// radius from the circle its centre runs on, in closed form: a height of
/// the top plus the radius, and out from the wall by the radius.
#[test]
fn a_rounded_cone_foot_s_wall_and_top_fillet_as_a_sheet() {
    let z = Vector::new(
        0.271_109_633_654_859_6,
        0.767_297_471_633_051_8,
        -0.581_166_203_908_188_1,
    );
    let x = Vector::new(
        -0.962_548_474_903_746_3,
        0.216_115_595_071_239_12,
        -0.163_690_204_433_485_95,
    );
    let o = Point::new(
        0.381_692_980_580_586_2,
        1.960_288_011_331_727,
        0.852_621_420_625_979_5,
    );
    let (r0, r1, tall) = (
        1.065_535_734_055_943,
        0.662_745_599_771_242_6,
        3.391_540_027_319_704_7,
    );
    let (w, d, base) = (
        11.416_256_302_762_216,
        11.478_295_904_503_957,
        2.814_611_085_108_559_5,
    );
    let (rho, r) = (0.117_110_365_842_749_68, 0.429_675_197_905_101_95);
    let mut m = Model::new();
    let z = Direction::new(z, T).unwrap();
    let x = Direction::new(x, T).unwrap();
    let frame = Frame::new(o, z, x, T).unwrap();
    let (zv, xv, yv) = (z.vector(), x.vector(), frame.y().vector());
    let block_frame = Frame::new(o - xv * (w / 2.0) - yv * (d / 2.0), z, x, T).unwrap();
    let block = ogeom_algo::make_box(&mut m, block_frame, (w, d, base), T)
        .unwrap()
        .shape;
    let below = 0.3 * base;
    let flare = (r0 - r1) / tall;
    let foot = Frame::new(o + zv * (base - below), z, x, T).unwrap();
    let cone = ogeom_algo::make_cone(&mut m, foot, r0 + flare * below, r1, tall + below, T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::fuse(&mut m, &block, &cone, T).unwrap().shape;
    let mid = (r0 + r1) / 2.0;
    // Off the seam, which the cone's chart starts on its frame's x.
    let aside = xv * 2.0_f64.cos() + yv * 2.0_f64.sin();
    let wall_at = |m: &Model, s: &Shape| {
        face_at(
            m,
            s,
            SurfaceKind::Cone,
            o + zv * (base + tall / 2.0) + aside * mid,
        )
    };
    let top_at = |m: &Model, s: &Shape| {
        face_at(
            m,
            s,
            SurfaceKind::Plane,
            o + zv * base + aside * ((r0 + w / 2.0) / 2.0),
        )
    };
    let (wall, top) = (wall_at(&m, &solid), top_at(&m, &solid));
    let edges = rim(&m, &wall, &top);
    assert!(!edges.is_empty());
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(edges.iter().cloned(), rho)
        .build(&mut m, &solid, T)
        .unwrap()
        .shape;
    let (wall, top) = (wall_at(&m, &rounded), top_at(&m, &rounded));
    let round = ogeom_fillet::fillet_faces(&mut m, &wall, &top, r, false, T)
        .unwrap()
        .shape;
    // The ball's centre in the section: above the top by r, and r out from
    // the wall's line through (r0, base) along (r1 - r0, tall).
    let slant = (r0 - r1).hypot(tall);
    let centre = (r0 + r * (slant - (r0 - r1)) / tall, base + r);
    let mut worst = 0.0_f64;
    let mut seen = 0;
    for face in explore_unique(&m, &round, ShapeType::Face).unwrap() {
        let mesh =
            ogeom_mesh::triangulate_face(&m, &face, ogeom_mesh::Deflection::default(), T).unwrap();
        for p in mesh.positions {
            let h = (p - o).dot(zv);
            let out = ((p - o) - zv * h).magnitude();
            worst = worst.max(((out - centre.0).hypot(h - centre.1) - r).abs());
            seen += 1;
        }
    }
    assert!(seen > 0, "the round has no faces");
    assert!(
        worst < 1e-6,
        "a point of the round is {worst:e} off the ball"
    );
}

/// A drum leaning 3.8 degrees on a block, fused, its wall and the block's
/// top filleted as a trimmed sheet. The line of contact on the wall goes
/// round it and crosses the wall's seam a hair from where it starts, so
/// the cut leaves a sliver of the seam shorter than the parametric
/// tolerance, too short to mesh. The ball's centre runs where the plane
/// r above the top meets the cylinder r out from the wall: every point of
/// the round stands r from that ellipse.
#[test]
fn a_leaning_drum_s_wall_and_top_fillet_trimmed_across_a_seam_sliver() {
    let mut m = Model::new();
    let g = Frame::new(
        Point::new(
            -0.187_277_103_886_190_23,
            -1.673_314_396_953_928,
            1.614_551_317_870_629,
        ),
        Direction::new(
            Vector::new(
                -0.753_718_707_868_245_4,
                0.608_752_833_942_158_1,
                0.247_645_102_065_059_35,
            ),
            T,
        )
        .unwrap(),
        Direction::new(
            Vector::new(
                -0.657_197_161_747_844_5,
                -0.698_159_435_426_869_3,
                -0.284_016_360_998_821,
            ),
            T,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    let (radius, side, depth, base, rise) = (
        2.519_768_246_265_065_2,
        21.118_609_477_590_39,
        0.467_032_097_362_056_3,
        2.067_881_731_022_789,
        3.258_133_921_042_587_5,
    );
    let foot_at = (10.858_155_888_089_442, 9.790_168_605_010_406);
    let axis = Vector::new(
        -0.710_135_492_112_812_1,
        0.645_164_630_721_324_7,
        0.281_904_562_055_867_8,
    );
    let e = Vector::new(
        -0.704_065_041_627_330_1,
        -0.650_727_241_722_044_2,
        -0.284_335_143_869_213_27,
    );
    let r = 1.291_165_270_963_287_3;
    let (o, up) = (g.origin(), g.z().vector());
    let (gx, gy) = (g.x().vector(), g.y().vector());
    let foot = o + gx * foot_at.0 + gy * foot_at.1 + up * base;
    let block = ogeom_algo::make_box(&mut m, g, (side, side, base), T)
        .unwrap()
        .shape;
    let sunk = depth / axis.dot(up);
    let axis_dir = Direction::new(axis, T).unwrap();
    let drum_frame = Frame::new(
        foot - axis * sunk,
        axis_dir,
        Direction::new(e, T).unwrap(),
        T,
    )
    .unwrap();
    let drum = ogeom_algo::make_cylinder(&mut m, drum_frame, radius, sunk + rise, T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::fuse(&mut m, &block, &drum, T).unwrap().shape;
    let (ex, fx) = (drum_frame.x().vector(), drum_frame.y().vector());
    let wall = face_at(
        &m,
        &solid,
        SurfaceKind::Cylinder,
        foot + axis * (rise * 0.8) + (ex * 2.0_f64.cos() + fx * 2.0_f64.sin()) * radius,
    );
    let top = face_at(
        &m,
        &solid,
        SurfaceKind::Plane,
        o + gx * (side * 0.05) + gy * (side * 0.05) + up * base,
    );
    let shell = ogeom_fillet::fillet_faces(&mut m, &wall, &top, r, true, T)
        .unwrap()
        .shape;
    // The spine: at angle t round the axis, r + radius out from it, and
    // up the axis to the plane r above the top.
    let q = drum_frame.origin();
    let spine = |t: f64| {
        let w = (ex * t.cos() + fx * t.sin()) * (radius + r);
        let along = (base + r - ((q + w) - o).dot(up)) / axis.dot(up);
        q + w + axis * along
    };
    let off_spine = |p: Point| {
        let n = 720;
        let (mut best, mut at) = (f64::INFINITY, 0.0);
        for k in 0..n {
            let t = core::f64::consts::TAU * f64::from(k) / f64::from(n);
            let d = p.distance(spine(t));
            if d < best {
                (best, at) = (d, t);
            }
        }
        let (mut lo, mut hi) = (at - 0.01, at + 0.01);
        for _ in 0..80 {
            let (a, b) = ((2.0 * lo + hi) / 3.0, (lo + 2.0 * hi) / 3.0);
            if p.distance(spine(a)) < p.distance(spine(b)) {
                hi = b;
            } else {
                lo = a;
            }
        }
        p.distance(spine(f64::midpoint(lo, hi)))
    };
    let mut worst = 0.0_f64;
    let mut seen = 0;
    for face in explore_unique(&m, &shell, ShapeType::Face).unwrap() {
        if matches!(kind(&m, &face), SurfaceKind::Plane | SurfaceKind::Cylinder) {
            continue;
        }
        let mesh =
            ogeom_mesh::triangulate_face(&m, &face, ogeom_mesh::Deflection::default(), T).unwrap();
        for p in mesh.positions {
            worst = worst.max((off_spine(p) - r).abs());
            seen += 1;
        }
    }
    assert!(seen > 0, "the shell has no round");
    assert!(
        worst < 1e-4,
        "a point of the round is {worst:e} off the ball"
    );
}

/// A pipe of radius 2.7818 and a branch of radius 1.4547 leaning 2.672
/// degrees off square and standing 0.4897 off the pipe's axis, on a leaning
/// frame, fused, the crease between them rounded at 0.16647, then the two
/// walls blended at 0.17778. The larger ball's band takes in the round
/// whole: the round's tangent lines lie a hundredth inside the ball's
/// contact lines on both walls, within the boolean's loose width of them.
/// The round taken in, the blend is the blend of the sharp crease, the same
/// solid to within the volume reading's own error.
#[test]
#[ignore = "heavy"]
fn a_tee_s_rounded_crease_blended_at_a_larger_radius_is_the_sharp_crease_s_blend() {
    let g = Frame::new(
        Point::new(
            1.346_356_997_276_307_9,
            0.855_535_922_076_257_7,
            0.986_940_215_279_930_5,
        ),
        Direction::new(
            Vector::new(
                -0.262_582_944_709_024_6,
                0.002_825_713_901_085_548_7,
                -0.964_905_286_797_044_6,
            ),
            T,
        )
        .unwrap(),
        Direction::new(
            Vector::new(0.0, -0.999_995_712_005_542_6, -0.002_928_475_802_863_284_4),
            T,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    let (gx, gy, gz) = (g.x().vector(), g.y().vector(), g.z().vector());
    let (r1, r2) = (2.781_845_564_179_982_4, 1.454_727_423_566_646_7);
    let (sin, cos) = 0.046_638_944_455_853_06_f64.sin_cos();
    let off = -0.489_671_731_171_362_37;
    let reach = 8.236_572_987_746_63;
    let tall = 8.555_988_979_121_233;
    let mut m = Model::new();
    let pipe_frame = Frame::new(
        g.origin() - gx * reach,
        g.x(),
        Direction::new(-gz, T).unwrap(),
        T,
    )
    .unwrap();
    let pipe = ogeom_algo::make_cylinder(&mut m, pipe_frame, r1, 2.0 * reach, T)
        .unwrap()
        .shape;
    let axis = gx * sin + gz * cos;
    let start = g.origin() + gy * off;
    let branch_frame = Frame::new(
        start,
        Direction::new(axis, T).unwrap(),
        Direction::new(-(gx * cos - gz * sin), T).unwrap(),
        T,
    )
    .unwrap();
    let branch = ogeom_algo::make_cylinder(&mut m, branch_frame, r2, tall, T)
        .unwrap()
        .shape;
    let sharp = ogeom_bool::fuse(&mut m, &pipe, &branch, T).unwrap().shape;
    let on_pipe = g.origin() + gx * (reach * 0.8) + gy * r1;
    let on_branch = start + axis * (tall * 0.85) + gy * r2;
    let walls = |m: &Model, solid: &Shape| {
        [
            face_at(m, solid, SurfaceKind::Cylinder, on_pipe),
            face_at(m, solid, SurfaceKind::Cylinder, on_branch),
        ]
    };
    let [a, b] = walls(&m, &sharp);
    let crease = rim(&m, &a, &b);
    assert!(!crease.is_empty());
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(crease.iter().cloned(), 0.166_470_055_782_793_3)
        .build(&mut m, &sharp, T)
        .unwrap()
        .shape;
    let radius = 0.177_780_428_960_553_07;
    let [a, b] = walls(&m, &rounded);
    let again = ogeom_fillet::blend_faces(&mut m, &rounded, &a, &b, radius, T).unwrap();
    assert!(ogeom_algo::check(&m, &again.shape, T).unwrap().is_valid());
    let [a, b] = walls(&m, &sharp);
    let once = ogeom_fillet::blend_faces(&mut m, &sharp, &a, &b, radius, T).unwrap();
    let chord = ogeom_mesh::Deflection::with_chord(1e-4).unwrap();
    let measure = |s: &Shape| ogeom_algo::volume_properties(&m, s, chord, T).unwrap().mass;
    let (again, once) = (measure(&again.shape), measure(&once.shape));
    // The fill the larger ball adds past the round's is a few thousandths
    // of a cubic millimetre; a blend that kept the round, or lost a strip
    // of a wall, misses by that.
    assert!(
        (again - once).abs() < 1e-7 * once,
        "{again} blended again against {once} from the sharp crease"
    );
}

/// A pipe and a branch fused on the frame `(origin, z, x)`, the crease
/// between them rounded at `rho`, as the stress tool builds its tees: the
/// pipe of radius `r1` along `x`, the branch of radius `r2` leaning `slant`
/// off `z` toward `x` and standing `off` along `y`. Back come the model,
/// the pipe's wall and the branch's, and the line the centre of a ball of
/// radius `r` rolling in the bare crease runs along, at angle `t` round
/// the branch.
#[allow(clippy::too_many_arguments, reason = "the tee's own measures")]
fn rounded_tee(
    (origin, z, x): (Point, Vector, Vector),
    (r1, r2): (f64, f64),
    slant: f64,
    off: f64,
    (reach, tall): (f64, f64),
    rho: f64,
    r: f64,
) -> (Model, Shape, Shape, impl Fn(f64) -> Point) {
    let g = Frame::new(
        origin,
        Direction::new(z, T).unwrap(),
        Direction::new(x, T).unwrap(),
        T,
    )
    .unwrap();
    let (gx, gy, gz) = (g.x().vector(), g.y().vector(), g.z().vector());
    let mut m = Model::new();
    let pipe_frame = Frame::new(
        origin - gx * reach,
        g.x(),
        Direction::new(-gz, T).unwrap(),
        T,
    )
    .unwrap();
    let pipe = ogeom_algo::make_cylinder(&mut m, pipe_frame, r1, 2.0 * reach, T)
        .unwrap()
        .shape;
    let (sb, cb) = slant.sin_cos();
    let axis = gx * sb + gz * cb;
    let start = origin + gy * off;
    let branch_frame = Frame::new(
        start,
        Direction::new(axis, T).unwrap(),
        Direction::new(-(gx * cb - gz * sb), T).unwrap(),
        T,
    )
    .unwrap();
    let branch = ogeom_algo::make_cylinder(&mut m, branch_frame, r2, tall, T)
        .unwrap()
        .shape;
    let sharp = ogeom_bool::fuse(&mut m, &pipe, &branch, T).unwrap().shape;
    let on_pipe = origin + gx * (reach * 0.8) + gy * r1;
    let on_branch = start + axis * (tall * 0.85) + gy * r2;
    let a = face_at(&m, &sharp, SurfaceKind::Cylinder, on_pipe);
    let b = face_at(&m, &sharp, SurfaceKind::Cylinder, on_branch);
    let crease = rim(&m, &a, &b);
    assert!(!crease.is_empty());
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(crease, rho)
        .build(&mut m, &sharp, T)
        .unwrap()
        .shape;
    let a = face_at(&m, &rounded, SurfaceKind::Cylinder, on_pipe);
    let b = face_at(&m, &rounded, SurfaceKind::Cylinder, on_branch);
    // The centre stands r out from both walls: r1 + r from the pipe's
    // axis and r2 + r from the branch's.
    let (b1, b2) = (r1 + r, r2 + r);
    let spine = move |t: f64| {
        let y = off + b2 * t.sin();
        let zz = (b1 * b1 - y * y).max(0.0).sqrt();
        let w = (zz + b2 * t.cos() * sb) / cb;
        origin + gx * (w * sb + b2 * t.cos() * cb) + gy * y + gz * zz
    };
    (m, a, b, spine)
}

/// The two walls of a tee whose crease is rounded at `rho`, filleted as a
/// sheet at `r`, a hair from `rho`, and trimmed: each wall's line of
/// contact runs along the edge the old round left on it, within their
/// tolerances over all or part of its length. The trimmed walls keep all
/// of themselves but a strip no wider than the two lines stand apart, and
/// every point of the round stands `r` from the ball's centre line.
fn tee_trimmed_along_its_old_round(
    frame: (Point, Vector, Vector),
    radii: (f64, f64),
    slant: f64,
    off: f64,
    lengths: (f64, f64),
    rho: f64,
    r: f64,
) {
    let (mut m, a, b, spine) = rounded_tee(frame, radii, slant, off, lengths, rho, r);
    let area = |m: &Model, f: &Shape| {
        ogeom_algo::surface_properties(m, f, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass
    };
    let before = [area(&m, &a), area(&m, &b)];
    let built = ogeom_fillet::fillet_faces(&mut m, &a, &b, r, true, T).unwrap();
    // The sheet is open along the walls' far rims alone, the pipe's two
    // ends and the branch's top, each in two halves: the round shares an
    // edge with each wall all the way round.
    let diagnosis = ogeom_algo::check(&m, &built.shape, T).unwrap();
    let [problem] = diagnosis.problems.as_slice() else {
        panic!("{diagnosis:?}");
    };
    assert!(
        problem
            .what
            .starts_with("6 edge(s) used an odd number of times"),
        "{diagnosis:?}"
    );
    let faces = explore_unique(&m, &built.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 3);
    for (wall, before) in [&a, &b].into_iter().zip(before) {
        let kept = built.history.modified(wall);
        let [kept] = kept else {
            panic!("a wall is kept as {} faces", kept.len());
        };
        let after = area(&m, kept);
        // The strip between the lines is at most a few thousandths wide
        // and runs once round the branch.
        assert!(
            after <= before + 1e-4 && after >= before - 0.05,
            "a wall of area {before} is trimmed to {after}"
        );
    }
    let off_spine = |p: Point| {
        let n = 2000;
        let (mut best, mut at) = (f64::INFINITY, 0.0);
        for k in 0..n {
            let t = core::f64::consts::TAU * f64::from(k) / f64::from(n);
            let d = p.distance(spine(t));
            if d < best {
                (best, at) = (d, t);
            }
        }
        let (mut lo, mut hi) = (at - 0.01, at + 0.01);
        for _ in 0..80 {
            let (x, y) = ((2.0 * lo + hi) / 3.0, (lo + 2.0 * hi) / 3.0);
            if p.distance(spine(x)) < p.distance(spine(y)) {
                hi = y;
            } else {
                lo = x;
            }
        }
        p.distance(spine(f64::midpoint(lo, hi)))
    };
    let mut worst = 0.0_f64;
    let mut seen = 0;
    for face in faces {
        if kind(&m, &face) == SurfaceKind::Cylinder {
            continue;
        }
        let mesh =
            ogeom_mesh::triangulate_face(&m, &face, ogeom_mesh::Deflection::default(), T).unwrap();
        for p in mesh.positions {
            worst = worst.max((off_spine(p) - r).abs());
            seen += 1;
        }
    }
    assert!(seen > 0, "the shell has no round");
    assert!(
        worst < 1e-3,
        "a point of the round is {worst:e} off the ball"
    );
}

/// The ball is 2e-5 larger than the old round, and its line of contact on
/// each wall crosses the old round's edge back and forth, never further
/// from it than the two edges' tolerances.
#[test]
fn a_tee_s_walls_fillet_trimmed_along_the_line_its_old_round_left() {
    tee_trimmed_along_its_old_round(
        (
            Point::new(
                1.164_101_012_067_651_4,
                -2.189_281_898_894_834_4,
                2.616_720_200_475_863_4,
            ),
            Vector::new(
                -0.959_556_683_271_309_2,
                -0.262_423_890_894_987_63,
                -0.101_905_216_141_766_06,
            ),
            Vector::new(0.105_606_437_273_790_61, 0.0, -0.994_408_004_999_123_6),
        ),
        (2.159_730_367_074_567_3, 0.706_517_305_654_841_3),
        0.238_587_521_510_206_12,
        -0.144_105_037_626_120_34,
        (6.866_247_672_729_409, 7.269_227_934_596_042),
        0.153_396_955_132_493_46,
        0.153_400_498_212_451_89,
    );
}

/// The ball is a thousandth larger than the old round: its line of contact
/// on the pipe stands clear inside the wall over half its length and
/// within the edges' tolerances of the old round's edge elsewhere.
#[test]
fn a_tee_s_walls_fillet_trimmed_partly_clear_of_its_old_round() {
    tee_trimmed_along_its_old_round(
        (
            Point::new(
                1.691_330_159_468_98,
                1.166_608_905_226_761_2,
                -2.648_704_549_926_313,
            ),
            Vector::new(
                -0.448_733_607_213_788_85,
                0.851_110_913_676_824_6,
                0.272_485_526_913_085_6,
            ),
            Vector::new(
                -0.893_665_569_302_578_1,
                -0.427_365_765_843_792_54,
                -0.136_822_338_921_126_55,
            ),
        ),
        (3.864_224_308_988_407_4, 1.656_473_501_175_104),
        0.345_671_413_076_184_15,
        -0.918_855_088_761_466_5,
        (9.520_697_810_163_512, 9.196_604_868_999_913),
        0.230_154_253_242_849_44,
        0.230_457_721_438_511_54,
    );
}
