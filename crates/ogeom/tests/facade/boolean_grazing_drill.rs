//! Drills whose wall grazes an edge of the part: lying on a frustum's base
//! with the rim's circle touching the line it rests on, lying along a
//! rounded box's tangent line into the corners where the rounds' end arcs
//! touch it, and an oblique drill through a vertex of a shaved cube with
//! its own seam on that vertex, and drills along a torus's axis touching it
//! inside its outer equator or standing just inside the touch, and drills
//! whose wall runs along a face a hair off touching it. Each cut, common
//! and drill less the part is valid, cut and common add up to the part,
//! the drill less the part and the common add up to the drill, and the
//! common matches the drill's share of the part integrated ray by ray
//! along the drill's axis.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]
#![allow(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    reason = "grid indices"
)]

use ogeom::algo::{check, edge_vertices, make_box, make_cone, make_cylinder, volume_properties};
use ogeom::core::{Tolerance, Tolerances};
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    volume_properties(model, shape, Deflection::with_chord(1e-3).unwrap(), T)
        .unwrap()
        .mass
}

/// A drill of `radius` and `length` from `start` along `axis`, its frame's
/// x along `across`, cut from the part, taken in common with it, and cut
/// by it: all valid, the volumes adding up to the part's and the drill's
/// within a millionth. Returns the common's volume.
fn drill(
    model: &mut Model,
    part: &Shape,
    start: Point,
    (axis, across): (Vector, Vector),
    radius: f64,
    length: f64,
) -> f64 {
    let frame = Frame::new(
        start,
        Direction::new(axis, T).unwrap(),
        Direction::new(across, T).unwrap(),
        T,
    )
    .unwrap();
    let tool = make_cylinder(model, frame, radius, length, T)
        .unwrap()
        .shape;
    let whole = volume(model, part);
    let mut volumes = Vec::new();
    for (name, made) in [
        ("cut", ogeom::boolean::cut(model, part, &tool, T)),
        ("common", ogeom::boolean::common(model, part, &tool, T)),
        ("rest", ogeom::boolean::cut(model, &tool, part, T)),
    ] {
        let made = made.unwrap_or_else(|e| panic!("{name} of r {radius}: {e}"));
        let diagnosis = check(model, &made.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{name} of r {radius}: {diagnosis}");
        volumes.push(volume(model, &made.shape));
    }
    let (cut, common, rest) = (volumes[0], volumes[1], volumes[2]);
    assert!(
        (cut + common - whole).abs() < whole * 1e-6,
        "r {radius}: cut {cut} + common {common} against the part's {whole}"
    );
    let bore = core::f64::consts::PI * radius * radius * length;
    assert!(
        (rest + common - bore).abs() < bore * 1e-6,
        "r {radius}: rest {rest} + common {common} against the drill's {bore}"
    );
    common
}

/// The integral over the drill's disc of the length `inside(a, b)` the part
/// holds along the axis ray at `(a, b)` across it, by the midpoint rule in
/// polar coordinates. Where the length has a square root's edge at the
/// part's boundary the rule converges as the ring width to the power 1.5:
/// a thousand rings stand within 4e-7 of the limit on every drill here.
fn across_disc(radius: f64, inside: impl Fn(f64, f64) -> f64) -> f64 {
    let (rings, spokes) = (1000, 4000);
    let (dr, dt) = (
        radius / f64::from(rings),
        core::f64::consts::TAU / f64::from(spokes),
    );
    let mut total = 0.0;
    for i in 0..rings {
        let r = (f64::from(i) + 0.5) * dr;
        for j in 0..spokes {
            let t = (f64::from(j) + 0.123) * dt;
            total += inside(r * t.cos(), r * t.sin()) * r * dr * dt;
        }
    }
    total
}

/// The integral of `f` over `[a, b]` by the tanh-sinh rule at step
/// `2^-level` times 8, which takes the square-root ends of a chord's
/// length at full accuracy.
fn tanh_sinh(a: f64, b: f64, level: i32, f: impl Fn(f64) -> f64) -> f64 {
    let h = 8.0 * 2.0f64.powi(-level);
    let half_pi = core::f64::consts::FRAC_PI_2;
    let mut total = 0.0;
    let mut k = -(6.0 / h) as i64;
    while (k as f64) * h <= 6.0 {
        let t = (k as f64) * h;
        let u = half_pi * t.sinh();
        let x = 0.5 * (a + b) + 0.5 * (b - a) * u.tanh();
        if a < x && x < b {
            total += half_pi * t.cosh() / u.cosh().powi(2) * f(x);
        }
        k += 1;
    }
    total * h * 0.5 * (b - a)
}

/// A frustum of radius 6 at its base and 3 at its top, 10 high, drilled
/// along y by drills lying on its base whose lowest line touches the base's
/// circle at its seam vertex. The section of each with the frustum's wall
/// touches the circle there to the fourth order. On the widest drill it
/// runs within the hug width of the circle eight times as far either side
/// of the touch as the circle runs onto the drill as a contact, and past
/// the contact that stretch splits the drill on both sides. The common is the
/// frustum's chord along y, twice the root of the radius squared less x
/// squared at each height, integrated over the drill's disc.
#[test]
fn drills_lying_on_a_frustum_s_base_through_its_rim_cut() {
    for (radius, across) in [
        (0.408_601_624_444_871_8, Vector::new(0.0, 0.0, -1.0)),
        (1.003_123_901_254_259_9, Vector::new(-1.0, 0.0, 0.0)),
        (2.101_890_415_988_687, Vector::new(-1.0, 0.0, 0.0)),
    ] {
        let mut model = Model::new();
        let part = make_cone(&mut model, Frame::WORLD, 6.0, 3.0, 10.0, T)
            .unwrap()
            .shape;
        let length = 15.939_543_389_761_981;
        let common = drill(
            &mut model,
            &part,
            Point::new(6.0, -length * 0.5, radius),
            (Vector::new(0.0, 1.0, 0.0), across),
            radius,
            length,
        );
        // Across the disc, a runs along x and b along z.
        let expected = across_disc(radius, |a, b| {
            let (x, z) = (6.0 + a, radius + b);
            let rim = 6.0 - 0.3 * z;
            if z <= 0.0 || z >= 10.0 || x.abs() >= rim {
                0.0
            } else {
                2.0 * (rim * rim - x * x).sqrt()
            }
        });
        assert!(
            (common - expected).abs() < expected * 1e-6,
            "r {radius}: common {common} against {expected} integrated"
        );
    }
}

/// A box rounded on every edge with radius 2, drilled along x by drills
/// whose lowest line runs along the tangent line of the round under the
/// front face and of the one under the back face. At each end the round's
/// arc where it meets the vertical round touches that line, to the fourth
/// order, at the corner. The rounded box is the inner box grown by the
/// radius, so its chord along x at a height and depth a distance d off the
/// inner box's section is the inner length and twice the root of 4 less d
/// squared.
#[test]
fn drills_along_a_round_s_tangent_line_into_the_corners_cut() {
    for (depth, radius) in [
        (0.0, 1.377_676_242_966_445_8),
        (14.0, 1.178_118_233_021_239_2),
    ] {
        let mut model = Model::new();
        let block = make_box(&mut model, Frame::WORLD, (20.0, 14.0, 10.0), T)
            .unwrap()
            .shape;
        let edges = explore_unique(&model, &block, ShapeType::Edge).unwrap();
        let part = ogeom::fillet::BlendRequest::new()
            .round(edges.iter().cloned(), 2.0)
            .build(&mut model, &block, T)
            .unwrap()
            .shape;
        let common = drill(
            &mut model,
            &part,
            Point::new(-10.638_181_458_367_21, depth, 2.0 + radius),
            (Vector::new(1.0, 0.0, 0.0), Vector::new(0.0, -1.0, 0.0)),
            radius,
            41.276_362_916_734_42,
        );
        // Across the disc, a runs along y and b along z.
        let expected = across_disc(radius, |a, b| {
            let (y, z) = (depth + a, 2.0 + radius + b);
            let dy = (2.0 - y).max(y - 12.0).max(0.0);
            let dz = (2.0 - z).max(z - 8.0).max(0.0);
            let d2 = dy * dy + dz * dz;
            if d2 >= 4.0 {
                0.0
            } else {
                16.0 + 2.0 * (4.0 - d2).sqrt()
            }
        });
        assert!(
            (common - expected).abs() < expected * 1e-6,
            "r {radius}: common {common} against {expected} integrated"
        );
    }
}

/// The same rounded box drilled along x by a drill whose highest line, its
/// seam, runs along the tangent line of the round over the back face. At
/// each end of that round the ball's arc along the drill touches the seam
/// at the start of the arc's circle, where a crossing found a full turn on
/// still ends the arc. The common is the rounded box's chord along x
/// integrated over the drill's disc, as above.
#[test]
fn a_drill_seamed_along_a_round_s_tangent_line_cuts() {
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (20.0, 14.0, 10.0), T)
        .unwrap()
        .shape;
    let edges = explore_unique(&model, &block, ShapeType::Edge).unwrap();
    let part = ogeom::fillet::BlendRequest::new()
        .round(edges.iter().cloned(), 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let radius = 3.188_020_563_915_961;
    let common = drill(
        &mut model,
        &part,
        Point::new(-18.638_187_957_598_905, 14.0, 8.0 - radius),
        (Vector::new(1.0, 0.0, 0.0), Vector::new(0.0, 0.0, 1.0)),
        radius,
        41.276_375_915_197_81,
    );
    // Across the disc, a runs along y and b along z. The drill's axis lies
    // in the back face's plane, where the chord drops from 16 to nothing:
    // the half disc inside is integrated as half the whole disc folded onto
    // it, so the rule meets no jump.
    let expected = 0.5
        * across_disc(radius, |a, b| {
            let (y, z) = (14.0 - a.abs(), 8.0 - radius + b);
            let dy = (2.0 - y).max(y - 12.0).max(0.0);
            let dz = (2.0 - z).max(z - 8.0).max(0.0);
            let d2 = dy * dy + dz * dz;
            if d2 >= 4.0 {
                0.0
            } else {
                16.0 + 2.0 * (4.0 - d2).sqrt()
            }
        });
    assert!(
        (common - expected).abs() < expected * 1e-6,
        "common {common} against {expected} integrated"
    );
}

/// The same rounded box drilled along y by a drill whose circle on the
/// front face passes through the point where the top round's tangent line
/// ends at the corner, the corner ball touching the front face's plane
/// there (stress drill scenario, seed 1, drill 2). The section with the
/// top face is tangent to that line at its end, and the corner ball's
/// section with the drill's wall touches the ball's rim arc there to the
/// fourth order. Cut, common and the drill less the part are valid; cut
/// and common add up to the part, and the drill less the part and the
/// common add up to the drill to a billionth. The common is the rounded
/// box's chord along y,
/// the inner depth and twice the root of 4 less the square of the distance
/// off the inner box's section, integrated over the drill's disc: across z
/// in closed form, along x by the tanh-sinh rule, whose levels 8, 10 and 12
/// agree to 4e-12.
#[test]
fn a_drill_touching_a_round_s_tangent_line_at_the_corner_cuts() {
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (20.0, 14.0, 10.0), T)
        .unwrap()
        .shape;
    let edges = explore_unique(&model, &block, ShapeType::Edge).unwrap();
    let part = ogeom::fillet::BlendRequest::new()
        .round(edges.iter().cloned(), 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let radius = 2.610_957_085_164_471_4;
    let centre = 18.0 + radius;
    let frame = Frame::new(
        Point::new(centre, -2.638_181_458_367_212, 10.0),
        Direction::Y,
        Direction::new(Vector::new(-1.0, 0.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    let tool = make_cylinder(&mut model, frame, radius, 29.276_362_916_734_424, T)
        .unwrap()
        .shape;
    let mut volumes = Vec::new();
    for (name, made) in [
        ("cut", ogeom::boolean::cut(&mut model, &part, &tool, T)),
        (
            "common",
            ogeom::boolean::common(&mut model, &part, &tool, T),
        ),
        ("rest", ogeom::boolean::cut(&mut model, &tool, &part, T)),
    ] {
        let made = made.unwrap_or_else(|e| panic!("{name}: {e}"));
        let diagnosis = check(&model, &made.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{name}: {diagnosis}");
        volumes.push(volume(&model, &made.shape));
    }
    let (cut, common, rest) = (volumes[0], volumes[1], volumes[2]);
    let whole = volume(&model, &part);
    assert!(
        (cut + common - whole).abs() < whole * 1e-6,
        "cut {cut} + common {common} against the part's {whole}"
    );
    let bore = core::f64::consts::PI * radius * radius * 29.276_362_916_734_424;
    assert!(
        (rest + common - bore).abs() < bore * 1e-9,
        "rest {rest} + common {common} against the drill's {bore}"
    );
    // At a distance a = x - 18 past the inner box, the chord is 10 plus
    // twice the root of c squared less t squared, c the root of 4 less a
    // squared and t the height over z = 8, up to t = c, and 10 plus twice c
    // below z = 8, down to the drill's circle.
    let across = |x: f64| {
        let a = x - 18.0;
        let c = (4.0 - a * a).sqrt();
        let low = 10.0 - (radius * radius - (x - centre).powi(2)).max(0.0).sqrt();
        let quarter = |t: f64| 0.5 * (t * (c * c - t * t).max(0.0).sqrt() + c * c * (t / c).asin());
        let t0 = (low - 8.0).max(0.0);
        (8.0 - low).max(0.0) * 2.0f64.mul_add(c, 10.0)
            + 10.0 * (c - t0)
            + 2.0 * (quarter(c) - quarter(t0))
    };
    let expected = tanh_sinh(18.0, 20.0, 10, across);
    assert!(
        (common - expected).abs() < expected * 1e-9,
        "common {common} against {expected} integrated"
    );
}

/// A cube shaved round by a drum about its vertical centre line, drilled
/// obliquely with the drill's wall, and its seam, through the vertex where
/// the base, a side and the drum meet. The common is the length along each
/// ray inside the cube's three slabs and the drum, integrated over the
/// drill's disc.
#[test]
fn an_oblique_drill_seamed_through_a_shaved_cube_s_vertex_cuts() {
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(5.0, 5.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let drum = make_cylinder(&mut model, at, 6.0, 12.0, T).unwrap().shape;
    let part = ogeom::boolean::common(&mut model, &block, &drum, T)
        .unwrap()
        .shape;
    let radius = 0.644_061_888_054_237_5;
    let start = Point::new(
        -0.463_577_638_258_914_96,
        -0.993_330_859_774_557_6,
        -3.020_420_875_783_745_6,
    );
    let axis = Vector::new(
        0.731_040_046_129_3,
        0.633_769_617_465_885_6,
        0.252_817_172_938_105_24,
    );
    let across = Vector::new(0.0, 0.370_517_907_167_734_86, -0.928_825_322_904_173_3);
    let common = drill(
        &mut model,
        &part,
        start,
        (axis, across),
        radius,
        28.626_551_154_512_84,
    );
    let other = axis.cross(across);
    let expected = across_disc(radius, |a, b| {
        let p = start + across * a + other * b;
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        for (at, along) in [(p.x, axis.x), (p.y, axis.y), (p.z, axis.z)] {
            let (t0, t1) = (-at / along, (10.0 - at) / along);
            lo = lo.max(t0.min(t1));
            hi = hi.min(t0.max(t1));
        }
        let (qx, qy) = (p.x - 5.0, p.y - 5.0);
        let qa = axis.x * axis.x + axis.y * axis.y;
        let qb = 2.0 * (qx * axis.x + qy * axis.y);
        let qc = qx * qx + qy * qy - 36.0;
        let disc = qb * qb - 4.0 * qa * qc;
        if disc <= 0.0 {
            return 0.0;
        }
        lo = lo.max((-qb - disc.sqrt()) / (2.0 * qa));
        hi = hi.min((-qb + disc.sqrt()) / (2.0 * qa));
        (hi - lo).max(0.0)
    });
    assert!(
        (common - expected).abs() < expected * 1e-6,
        "common {common} against {expected} integrated"
    );
}

/// A block whose vertical edge is rounded, drilled obliquely with the
/// drill's wall through the vertex where the round's arc on the base ends,
/// crossing the arc again half a millimetre on, the arc a micron inside the
/// drill between. The base and the round each meet the drill in a curve
/// between the two crossings, three microns apart in the middle, and one
/// edge of the top face, whose plane the drill also meets, states a
/// tolerance of six and a half microns, so the drill's chart welds anything
/// that narrow to one curve. The base and the round keep the arc there
/// alike, and the common holds no more than the nick, within a micron of
/// the arc along half a millimetre of it.
#[test]
fn a_drill_nicking_a_round_s_arc_where_its_chart_welds_coarsely_cuts() {
    let mut model = Model::new();
    let at = Frame::new(
        Point::new(-150.0, -50.0, 0.0),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let block = make_box(&mut model, at, (150.0, 100.0, 100.0), T)
        .unwrap()
        .shape;
    let on = |model: &Model, edge: &Shape, test: &dyn Fn(Point) -> bool| {
        explore_unique(model, edge, ShapeType::Vertex)
            .unwrap()
            .iter()
            .all(|v| test(model.node(v).unwrap().data().as_vertex().unwrap().point))
    };
    let corner: Vec<Shape> = explore_unique(&model, &block, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            on(&model, e, &|p| {
                p.x.abs() < 1e-9 && (p.y + 50.0).abs() < 1e-9
            })
        })
        .collect();
    let part = ogeom::fillet::BlendRequest::new()
        .round(corner.iter().cloned(), 50.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let loose: Vec<Shape> = explore_unique(&model, &part, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            on(&model, e, &|p| {
                (p.x + 150.0).abs() < 1e-9 && (p.z - 100.0).abs() < 1e-9
            })
        })
        .collect();
    assert_eq!(loose.len(), 1);
    model
        .widen(&loose[0], Tolerance::new(6.55e-3).unwrap())
        .unwrap();
    let radius = 55.958_309_607_789_98;
    let axis = Vector::new(
        0.301_717_890_611_921_7,
        0.026_677_567_892_109_028,
        0.953_023_935_615_498_8,
    )
    .normalized(T)
    .unwrap();
    let side = axis.cross(
        axis.cross(Vector::new(1.0, 0.0, 0.0))
            .normalized(T)
            .unwrap(),
    );
    let length = 400.0;
    let start = Point::ORIGIN - side.normalized(T).unwrap() * radius - axis * (length / 2.0);
    let across = axis.cross(Vector::new(1.0, 0.0, 0.0));
    let common = drill(&mut model, &part, start, (axis, across), radius, length);
    assert!(common < 1e-5, "the nick holds {common}");
}

/// A torus of radii 10 and 3 drilled along its axis by drills whose wall
/// touches it inside the outer equator: the section is a figure eight with
/// its double point on the equator. At the vertex where the torus's two
/// seams cross and at a point of the equator seam alone, each with the
/// drill's own seam on the touching line. The common is the
/// torus's thickness along z, twice the root of 9 less the square of the
/// distance from the tube's centre circle, integrated over the drill's
/// disc.
#[test]
fn drills_touching_a_torus_inside_its_outer_equator_cut() {
    for (angle, seam) in [(0.0, 0.0), (0.7, 0.7)] {
        drill_inside_a_torus_s_outer_equator(4.353_623_591_855_474, angle, seam, 0.0);
    }
}

/// The same drills moved in from the touch by `1e-7` and `1e-6`, with the
/// drill's seam on the line where they touched, a radian round from the
/// vertex where the torus's seams cross; and drills of radius 1.5 moved in
/// by `1e-7` at 0.8 radians round and just past the torus's seam. The
/// section is two loops, above and below the equator, each turning sharply
/// across the drill's seam a thousandth or so from it; the faces split
/// there must still bound the common the ray integral gives.
#[test]
fn drills_just_inside_a_torus_s_outer_equator_cut() {
    for inward in [1e-7, 1e-6] {
        drill_inside_a_torus_s_outer_equator(4.353_623_591_855_474, 1.0, 1.0, inward);
    }
    for angle in [0.8, 6.3] {
        drill_inside_a_torus_s_outer_equator(1.5, angle, angle, 1e-7);
    }
}

/// A torus of radii 10 and 3 drilled along its axis by drills whose wall
/// passes through the vertex where its seams cross on the outer equator,
/// square to the equator there. Near the vertex the section hugs the seam's
/// meridian circle some twenty microns off it, and the edge there is the
/// circle, carrying the drill wall's pcurve of the true section. Every
/// pcurve of every edge of the cut and the common, lifted through its
/// surface, stays within the edge's tolerance of the edge's curve.
#[test]
fn a_torus_drilled_through_its_seams_vertex_states_where_its_pcurves_run() {
    use ogeom::geom::{Curve2d, Curve3d, Surface};
    use ogeom::topo::EdgeRepr;
    for (r, seam) in [
        (3.721_499_296_241_649_5, Vector::new(0.0, 1.0, 0.0)),
        (-4.243_598_220_801_017, Vector::new(-1.0, 0.0, 0.0)),
    ] {
        let mut model = Model::new();
        let part = ogeom::algo::make_torus(&mut model, Frame::WORLD, 10.0, 3.0, T)
            .unwrap()
            .shape;
        let frame = Frame::new(
            Point::new(13.0, r, -6.725_587_333_175_463),
            Direction::Z,
            Direction::new(seam, T).unwrap(),
            T,
        )
        .unwrap();
        let tool = make_cylinder(&mut model, frame, r.abs(), 13.451_174_666_350_926, T)
            .unwrap()
            .shape;
        for (name, made) in [
            ("cut", ogeom::boolean::cut(&mut model, &part, &tool, T)),
            (
                "common",
                ogeom::boolean::common(&mut model, &part, &tool, T),
            ),
        ] {
            let made = made.unwrap().shape;
            for edge in explore_unique(&model, &made, ShapeType::Edge).unwrap() {
                let data = model.node(&edge).unwrap().data().as_edge().unwrap();
                let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                    continue;
                };
                let curve = model.geometry().curve(*curve).unwrap();
                let stated = data.tolerance.get().max(T.confusion());
                for repr in &data.representations {
                    let (pcurve, prange, surface) = match repr {
                        EdgeRepr::PCurve {
                            curve,
                            range,
                            surface,
                            ..
                        } => (*curve, *range, *surface),
                        EdgeRepr::Seam {
                            forward,
                            range,
                            surface,
                            ..
                        } => (*forward, *range, *surface),
                        _ => continue,
                    };
                    let pcurve = model.geometry().pcurve(pcurve).unwrap();
                    let surface = model.geometry().surface(surface).unwrap();
                    for i in 0..=128 {
                        let s = f64::from(i) / 128.0;
                        let uv = pcurve
                            .point_at(prange.0 + (prange.1 - prange.0) * s, T)
                            .unwrap();
                        let lifted = surface.point_at(uv.x, uv.y, T).unwrap();
                        let paced = curve
                            .point_at(range.0 + (range.1 - range.0) * s, T)
                            .unwrap()
                            .distance(lifted);
                        let foot = ogeom::algo::project_on_curve(curve, lifted, 64, T).unwrap();
                        let (lo, hi) = (range.0.min(range.1), range.0.max(range.1));
                        let off = if foot.parameter >= lo && foot.parameter <= hi {
                            paced.min(foot.distance)
                        } else {
                            paced
                        };
                        assert!(
                            off <= stated,
                            "r {r}, {name}: a pcurve stands {off} off its edge's curve, \
                             which states {stated}"
                        );
                    }
                }
            }
        }
    }
}

/// A torus of radii 10 and 3 drilled along its axis by a drill of radius
/// 4.35 whose wall stands `inward` inside the outer equator at `angle`
/// round the axis, its seam toward `seam`. The common is the torus's
/// thickness along z, twice the root of 9 less the square of the distance
/// from the tube's centre circle, integrated over the drill's disc.
fn drill_inside_a_torus_s_outer_equator(radius: f64, angle: f64, seam: f64, inward: f64) {
    let reach = 13.0 - radius - inward;
    let mut model = Model::new();
    let part = ogeom::algo::make_torus(&mut model, Frame::WORLD, 10.0, 3.0, T)
        .unwrap()
        .shape;
    let (sin, cos) = f64::sin_cos(angle);
    let (centre_x, centre_y) = (reach * cos, reach * sin);
    let common = drill(
        &mut model,
        &part,
        Point::new(centre_x, centre_y, -6.725_587_333_175_463),
        (
            Vector::new(0.0, 0.0, 1.0),
            Vector::new(f64::cos(seam), f64::sin(seam), 0.0),
        ),
        radius,
        13.451_174_666_350_926,
    );
    let expected = across_disc(radius, |a, b| {
        let off = (centre_x + a).hypot(centre_y + b) - 10.0;
        let left = 9.0 - off * off;
        if left <= 0.0 { 0.0 } else { 2.0 * left.sqrt() }
    });
    assert!(
        (common - expected).abs() < expected * 1e-6,
        "at {angle}, seam {seam}, {inward} in: common {common} against {expected} integrated"
    );
}

/// A corpus part as a caller imports it: its periodic faces' rings
/// re-anchored on their seams.
fn corpus_part(name: &str) -> (Model, Shape) {
    let path = format!("{}/../../tests/corpus/{name}", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path).expect("the corpus file is committed");
    let mut import = ogeom::io::read_step(&text, T).unwrap();
    let solid = import.solids[0].clone();
    let (part, _) =
        ogeom::heal::reanchor_periodic_rings(import.document.model_mut(), &solid, T).unwrap();
    (import.document.model().clone(), part.shape)
}

/// A drill along y whose top line runs at the height of `nist_ftc_11`'s
/// bore rim and touches the rim's circle where the bore's wall meets the
/// torus above it (stress drill scenario, seed 11, drill 14). The face the
/// drill's wall leaves in the cut closes in its chart: cut, common and
/// drill less the part are valid and add up to the part and the drill.
#[test]
fn a_drill_whose_top_touches_a_bore_rim_cuts() {
    let (mut model, part) = corpus_part("nist_ftc_11_asme1_rb.stp");
    let r = 13.210_863_646_990_134;
    drill(
        &mut model,
        &part,
        Point::new(-16.0, -40.414_594_903_803_48, -r),
        (Vector::new(0.0, 1.0, 0.0), Vector::new(0.0, 0.0, -1.0)),
        r,
        80.829_189_807_606_97,
    );
}

/// Drills along `nist_ctc_03`'s faces where they run into its rounds
/// (stress drill scenario, `nist_ctc_03` drill 5 at seed 2 and drill 0 at
/// seed 3). The first, of radius 32 along y, has its top ruling in the
/// plate's top face where that face runs into the round of radius 11 at
/// its edge, the drill, the round and the face tangent at one point. The
/// second, of radius 87 along x, has its seam along the edge where a wall
/// meets the lip's ceiling above it, the drill inside the material on both
/// sides of that edge. Cut, common and drill less the part are valid and
/// add up to the part and the drill.
#[test]
fn drills_along_faces_that_run_into_rounds_cut() {
    let (model, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    for (start, (axis, across), radius, length) in [
        (
            Point::new(
                -8.889_999_999_999_999,
                -59.490_189_782_151_33,
                46.209_359_186_641_39,
            ),
            (Vector::new(0.0, 1.0, 0.0), Vector::new(0.0, 0.0, -1.0)),
            31.898_180_813_358_604,
            969.890_539_564_302_6,
        ),
        (
            Point::new(
                -309.051_276_925_560_4,
                512.865_081_835_070_6,
                76.199_999_999_999_99,
            ),
            (Vector::new(1.0, 0.0, 0.0), Vector::new(0.0, -1.0, 0.0)),
            87.410_001_835_070_63,
            600.322_553_851_120_8,
        ),
    ] {
        let mut model = model.clone();
        drill(&mut model, &part, start, (axis, across), radius, length);
    }
}

/// A drill of radius 83 along x through `nist_ctc_03`, its seam on top. An
/// edge of the cut states its tolerance at the gap its pcurve was measured
/// to stand off, and read again by `check` at the edge's start the same gap
/// came out ten ulps wider: the cut was called broken by rounding alone.
#[test]
fn a_gap_past_its_stated_tolerance_by_rounding_alone_is_within_it() {
    let path = format!(
        "{}/../../tests/corpus/nist_ctc_03_asme1_rc.stp",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(path).expect("the corpus file is committed");
    let mut import = ogeom::io::read_step(&text, T).unwrap();
    let solid = import.solids[0].clone();
    let (part, _) =
        ogeom::heal::reanchor_periodic_rings(import.document.model_mut(), &solid, T).unwrap();
    let mut model = import.document.model().clone();
    let frame = Frame::new(
        Point::new(-309.051_276_925_560_4, 59.989_72, -5.274_848_290_028_359),
        Direction::X,
        Direction::Z,
        T,
    )
    .unwrap();
    let drill = make_cylinder(
        &mut model,
        frame,
        83.382_388_290_028_36,
        618.102_553_851_120_8,
        T,
    )
    .unwrap()
    .shape;
    let cut = ogeom::boolean::cut(&mut model, &part.shape, &drill, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &cut, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
}

/// Drills of radius 2 along x whose top line runs along a 20 by 14 by 10
/// block's top face, raised through it or lowered under it by up to half a
/// micron, through the block and blind in it, the seam on the top line,
/// across, below and on either diagonal. Within the confusion distance the
/// drum and the face are the touching drill: the common is the disc times
/// the length inside, and a raised drill's blind end and the faces it
/// ends on meet the touching line where it ends. Past it the face cuts
/// the drum in two lines either side of the top, and the edges of the
/// block's end faces cross the drill's rims at a few hundredths of a degree
/// twice, as the lines end; the common is the disc less the cap above the
/// face. Every cut, common and drill less the block is valid and adds up
/// to the block and the drill (see [`drill`]).
#[test]
fn drills_a_hair_off_a_block_s_top_cut_as_their_closed_form() {
    let r = 2.0;
    for lift in [1e-8, -1e-8, 1e-7, -1e-7, 3e-7, 5e-7] {
        for seam in [
            Vector::new(0.0, 0.0, 1.0),
            Vector::new(0.0, 1.0, 0.0),
            Vector::new(0.0, 0.0, -1.0),
            Vector::new(0.0, 1.0, 1.0),
            Vector::new(0.0, 1.0, -1.0),
        ] {
            for (length, inside) in [(30.0, 20.0), (15.0, 10.0)] {
                let mut model = Model::new();
                let block = make_box(&mut model, Frame::WORLD, (20.0, 14.0, 10.0), T)
                    .unwrap()
                    .shape;
                let common = drill(
                    &mut model,
                    &block,
                    Point::new(-5.0, 7.0, 10.0 - r + lift),
                    (Vector::new(1.0, 0.0, 0.0), seam),
                    r,
                    length,
                );
                let disc = core::f64::consts::PI * r * r;
                let cap = if lift > T.confusion() {
                    cap_area(r, lift)
                } else {
                    0.0
                };
                let want = (disc - cap) * inside;
                // The result's faces stand within the confusion distance of
                // the exact ones, so its volume is the exact one to within
                // that distance times the drill's wall inside the block.
                let doubt = T.confusion() * core::f64::consts::TAU * r * inside;
                assert!(
                    (common - want).abs() <= doubt,
                    "lift {lift} seam {seam:?} length {length}: common {common} against {want}"
                );
            }
        }
    }
}

/// The area of the cap a chord at depth `h` cuts off a disc of radius `r`.
fn cap_area(r: f64, h: f64) -> f64 {
    r * r * ((r - h) / r).acos() - (r - h) * h.mul_add(-h, 2.0 * r * h).sqrt()
}

/// Drills of radius 32 along x through a 400 by 80 by 80 block, raised
/// through its top by 2e-7 to 1e-6, the seam on the top line, across,
/// below and on either diagonal. The face cuts the drum in two lines a few
/// microns either side of the top, and with the seam on the top line the
/// drum's face between the seam and either line is a strip a few microns
/// wide and 400 long: in the drum's chart a ten-thousandth of a radian
/// across and 400 along. Its trim keeps that width, every probe and ray
/// meets it, and every cut, common and drill less the block is valid and
/// adds up to the block and the drill (see [`drill`]); the common is the
/// disc less the cap above the face, times the block's length.
#[test]
fn long_drills_raised_a_hair_through_a_block_s_top_cut_as_their_closed_form() {
    let (r, inside) = (32.0, 400.0);
    for lift in [2e-7, 5e-7, 1e-6] {
        for seam in [
            Vector::new(0.0, 0.0, 1.0),
            Vector::new(0.0, 1.0, 0.0),
            Vector::new(0.0, 0.0, -1.0),
            Vector::new(0.0, 1.0, 1.0),
            Vector::new(0.0, 1.0, -1.0),
        ] {
            let mut model = Model::new();
            let block = make_box(&mut model, Frame::WORLD, (inside, 80.0, 80.0), T)
                .unwrap()
                .shape;
            let common = drill(
                &mut model,
                &block,
                Point::new(-10.0, 40.0, 80.0 - r + lift),
                (Vector::new(1.0, 0.0, 0.0), seam),
                r,
                inside + 20.0,
            );
            let want = (core::f64::consts::PI * r * r - cap_area(r, lift)) * inside;
            // The result's faces stand within the confusion distance of
            // the exact ones, so its volume is the exact one to within
            // that distance times the drill's wall inside the block.
            let doubt = T.confusion() * core::f64::consts::TAU * r * inside;
            assert!(
                (common - want).abs() <= doubt,
                "lift {lift} seam {seam:?}: common {common} against {want}"
            );
        }
    }
}

/// The drills of [`drills_a_hair_off_a_block_s_top_cut_as_their_closed_form`]
/// through the block, their seams on either diagonal, raised or lowered by
/// the confusion distance and a tenth of it. Each is moved onto the block's
/// top with its rims and caps, and the drill less the block is the
/// touching drill's: the disc times the length outside the block, to the
/// rounding of the exact volume integral, a thousand ulps of it. Rims left
/// where they stand would leave the drill lowered by the confusion distance
/// short by about the move times the length outside and the radius.
#[test]
fn a_drill_moved_onto_a_face_takes_its_rims_along() {
    let r = 2.0;
    for lift in [1e-8, -1e-8, 1e-7, -1e-7] {
        for seam in [Vector::new(0.0, 1.0, 1.0), Vector::new(0.0, 1.0, -1.0)] {
            let mut model = Model::new();
            let block = make_box(&mut model, Frame::WORLD, (20.0, 14.0, 10.0), T)
                .unwrap()
                .shape;
            let frame = Frame::new(
                Point::new(-5.0, 7.0, 10.0 - r + lift),
                Direction::X,
                Direction::new(seam, T).unwrap(),
                T,
            )
            .unwrap();
            let tool = make_cylinder(&mut model, frame, r, 30.0, T).unwrap().shape;
            let rest = ogeom::boolean::cut(&mut model, &tool, &block, T)
                .unwrap()
                .shape;
            assert!(check(&model, &rest, T).unwrap().is_valid());
            let got = volume(&model, &rest);
            let want = core::f64::consts::PI * r * r * 10.0;
            assert!(
                (got - want).abs() <= want * f64::EPSILON * 1e3,
                "lift {lift} seam {seam:?}: drill less the block {got} against {want}"
            );
        }
    }
}

/// The drill along y with its top line in `nist_ctc_03`'s plate top where
/// the face runs into the round of radius 11 at its edge (see
/// [`drills_along_faces_that_run_into_rounds_cut`]), lowered by a hundredth
/// of a micron, its seam on the bottom line. The drum touches the plate
/// along its top line to within the confusion distance, and its section
/// with the round ends where that line does, at the round's tangent edge,
/// as it does for the drill touching the plate exactly. Read on the drum
/// where it stands, the section crosses the drill's top line half a micron
/// past the line's end, and the kept pieces do not close.
#[test]
fn a_drill_a_hair_under_a_plate_top_running_into_a_round_cuts() {
    let (model, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    let mut model = model;
    plate_top_drill(&mut model, &part, Vector::new(0.0, 0.0, -1.0), -1e-8);
}

/// The plate-top drill of
/// [`a_drill_a_hair_under_a_plate_top_running_into_a_round_cuts`] with its
/// seam turned through eight directions in the xz plane and the drill
/// raised or lowered by a hundredth or a tenth of a micron. Every placement
/// is the touching drill to within the confusion distance: valid, adding
/// up to the part and the drill, and its common the touching drill's to
/// within the confusion distance times the drill's wall.
#[test]
#[ignore = "heavy"]
fn drills_a_hair_off_a_plate_top_running_into_a_round_cut_as_the_touching_one() {
    let (base, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    let wall = core::f64::consts::TAU * PLATE_DRILL.1 * PLATE_DRILL.2;
    for k in 0..8 {
        let a = core::f64::consts::FRAC_PI_4 * f64::from(k);
        let seam = Vector::new(a.sin(), 0.0, -a.cos());
        let touching = plate_top_drill(&mut base.clone(), &part, seam, 0.0);
        for dz in [1e-8, -1e-8, 1e-7, -1e-7] {
            let common = plate_top_drill(&mut base.clone(), &part, seam, dz);
            assert!(
                (common - touching).abs() <= T.confusion() * wall,
                "seam {k}/8 dz {dz}: common {common} against the touching drill's {touching}"
            );
        }
    }
}

/// The plate-top drill of
/// [`a_drill_a_hair_under_a_plate_top_running_into_a_round_cuts`] lowered
/// by 5e-7, five times the confusion distance and within the width a
/// section runs along an edge at. The drum stands apart from the plate top,
/// and its top line, in the plane of the wall the round ends on, runs along
/// the wall's top edge 5e-7 under it, past the edge's end at the round's
/// tangent line and on along the round's end arc until it crosses the arc
/// three microns on. That stretch is the wall's own boundary on two edges:
/// the line stops where it passes the vertex between them, each piece runs
/// along one edge, and the wall is not split in a sliver 5e-7 wide. Cut,
/// common and drill less the part are valid and add up to the part and the
/// drill.
#[test]
fn a_drill_lowered_under_a_plate_top_past_the_confusion_distance_cuts() {
    let (model, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    let mut model = model;
    plate_top_drill(&mut model, &part, Vector::new(0.0, 0.0, -1.0), -5e-7);
}

/// The drill of
/// [`a_drill_lowered_under_a_plate_top_past_the_confusion_distance_cuts`]
/// lowered by 2e-7, its seam on the bottom line. The top line dips 2e-7
/// under the top of the circle of each round's end arc, crossing it
/// 1.8e-3 either side of the arc's end vertex. On one wall the arc stands
/// off its face by enough that, met at the edge's widened reach, the dip
/// is no deeper than that reach and the line reads as touching the circle
/// along the valley, the touch taken at the arc's end: the line stopped
/// there, 1.8e-3 short of where the round's own section with the drum
/// meets it, and the kept pieces did not close. Cut, common and drill
/// less the part are valid and add up to the part and the drill.
#[test]
fn a_drill_lowered_two_tenths_of_a_micron_under_a_plate_top_cuts() {
    let (model, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    let mut model = model;
    plate_top_drill(&mut model, &part, Vector::new(0.0, 0.0, -1.0), -2e-7);
}

/// The drill of
/// [`a_drill_lowered_under_a_plate_top_past_the_confusion_distance_cuts`]
/// lowered by 1.5e-7 to 9e-7, its seam turned through
/// the eight directions of
/// [`drills_a_hair_off_a_plate_top_running_into_a_round_cut_as_the_touching_one`].
/// Every placement is valid and adds up to the part and the drill (see
/// [`drill`]); the commons of one depth agree across the seams to within
/// the confusion distance times the drill's wall; and each stands off the
/// touching drill's by no more than the depth times the drill's surface,
/// which bounds how far moving the drill can change the common.
#[test]
#[ignore = "heavy"]
fn drills_lowered_under_a_plate_top_past_the_confusion_distance_cut() {
    let (base, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    let (_, r, length) = PLATE_DRILL;
    let wall = core::f64::consts::TAU * r * length;
    let surface = core::f64::consts::TAU * r * r + wall;
    let touching = plate_top_drill(&mut base.clone(), &part, Vector::new(0.0, 0.0, -1.0), 0.0);
    for dz in [-1.5e-7, -2e-7, -2.5e-7, -5e-7, -7.5e-7, -9e-7] {
        let mut commons = Vec::new();
        for k in 0..8 {
            let a = core::f64::consts::FRAC_PI_4 * f64::from(k);
            let seam = Vector::new(a.sin(), 0.0, -a.cos());
            let common = plate_top_drill(&mut base.clone(), &part, seam, dz);
            assert!(
                (common - touching).abs() <= dz.abs() * surface,
                "seam {k}/8 dz {dz}: common {common} against the touching drill's {touching}"
            );
            commons.push(common);
        }
        let (least, most) = commons
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &c| {
                (lo.min(c), hi.max(c))
            });
        assert!(
            most - least <= T.confusion() * wall,
            "dz {dz}: commons spread from {least} to {most} across the seams"
        );
    }
}

/// The plate-top drill of
/// [`a_drill_a_hair_under_a_plate_top_running_into_a_round_cuts`] raised
/// through the plate top by 5e-7, its seam on the top line. The plate top
/// cuts the drum in two lines 5.6 microns either side of the top, and the
/// drum's face between the seam and the line on one side is a strip that
/// wide and 365 long, a ten-thousandth of a radian across in the drum's
/// chart. Its trim keeps that width: a ray through it is counted, the
/// plate top it lies on is read facing out of the drill less the part,
/// and cut, common and drill less the part are valid and add up to the
/// part and the drill.
#[test]
fn a_drill_raised_through_a_plate_top_seamed_on_its_top_line_cuts() {
    let (model, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    let mut model = model;
    plate_top_drill(&mut model, &part, Vector::new(0.0, 0.0, 1.0), 5e-7);
}

/// The drill of
/// [`a_drill_raised_through_a_plate_top_seamed_on_its_top_line_cuts`]
/// raised by 2e-7 to 1e-6, its seam turned through the eight directions of
/// [`drills_a_hair_off_a_plate_top_running_into_a_round_cut_as_the_touching_one`].
/// Every placement is valid and adds up to the part and the drill (see
/// [`drill`]); the commons of one height agree across the seams to within
/// the confusion distance times the drill's wall; and each stands off the
/// touching drill's by no more than the height times the drill's surface.
#[test]
#[ignore = "heavy"]
fn drills_raised_through_a_plate_top_cut_for_every_seam() {
    let (base, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    let (_, r, length) = PLATE_DRILL;
    let wall = core::f64::consts::TAU * r * length;
    let surface = core::f64::consts::TAU * r * r + wall;
    let touching = plate_top_drill(&mut base.clone(), &part, Vector::new(0.0, 0.0, -1.0), 0.0);
    for dz in [2e-7, 5e-7, 7.5e-7, 1e-6] {
        let mut commons = Vec::new();
        for k in 0..8 {
            let a = core::f64::consts::FRAC_PI_4 * f64::from(k);
            let seam = Vector::new(a.sin(), 0.0, -a.cos());
            let common = plate_top_drill(&mut base.clone(), &part, seam, dz);
            assert!(
                (common - touching).abs() <= dz * surface,
                "seam {k}/8 dz {dz}: common {common} against the touching drill's {touching}"
            );
            commons.push(common);
        }
        let (least, most) = commons
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &c| {
                (lo.min(c), hi.max(c))
            });
        assert!(
            most - least <= T.confusion() * wall,
            "dz {dz}: commons spread from {least} to {most} across the seams"
        );
    }
}

/// Stress drill seed 2, drill 5 on `nist_ctc_03`: start, radius and length.
const PLATE_DRILL: (Point, f64, f64) = (
    Point::new(
        -8.889_999_999_999_999,
        -59.490_189_782_151_33,
        46.209_359_186_641_39,
    ),
    31.898_180_813_358_604,
    969.890_539_564_302_6,
);

/// [`PLATE_DRILL`] along y, its frame's x along `seam`, moved `dz` along z,
/// through [`drill`]. Returns the common's volume.
fn plate_top_drill(model: &mut Model, part: &Shape, seam: Vector, dz: f64) -> f64 {
    let (start, radius, length) = PLATE_DRILL;
    drill(
        model,
        part,
        Point::new(start.x, start.y, start.z + dz),
        (Vector::new(0.0, 1.0, 0.0), seam),
        radius,
        length,
    )
}

/// The drill of [`drills_lowered_under_a_plate_top_past_the_confusion_distance_cut`]
/// lowered by 2e-6, past the width a section runs along an edge at, its
/// seam on the bottom line. The drum's top line lies in the walls at the
/// drill's axis 2e-6 under their top edges, and crosses each wall's side
/// edge 2e-6 under its corner. Read as the corner, the crossing left the
/// wall no corner for the strip between the line and the top edge, the
/// strip was never split off, and the kept pieces did not close. Cut,
/// common and drill less the part are valid and add up to the part and
/// the drill.
#[test]
fn a_drill_lowered_under_a_plate_top_past_the_hug_width_cuts() {
    let (model, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    let mut model = model;
    plate_top_drill(&mut model, &part, Vector::new(0.0, 0.0, -1.0), -2e-6);
}

/// The drill of [`a_drill_lowered_under_a_plate_top_past_the_hug_width_cuts`]
/// lowered by 1e-6 with its seam on the top line. The top line hugs the
/// walls' top edges, and the drum's section with the face across each
/// wall's side ends a micron under that face's corner, where it is read
/// as the corner. Its end in that face's chart stands beside the corner
/// by that micron, a hair past the face's node snap: welded only at the
/// snap the end dangled, was pruned, and the face was not split. Cut,
/// common and drill less the part are valid and add up to the part and
/// the drill.
#[test]
fn a_drill_seamed_on_its_top_line_lowered_a_micron_under_a_plate_top_cuts() {
    let (model, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    let mut model = model;
    plate_top_drill(&mut model, &part, Vector::new(0.0, 0.0, 1.0), -1e-6);
}

/// The drill of [`a_drill_lowered_under_a_plate_top_past_the_hug_width_cuts`]
/// lowered by 5e-6, its seam on the top line. The top line crosses the
/// circle of each round's end arc twice, 9e-3 either side of the arc's
/// end, and the round's cylinder meets the drum on both sides of the
/// round's tangent edge. Only one crossing of each pair is on the arc,
/// and only one branch on the round: the other crossing and the other
/// branch's crossing of the top line split the seam where nothing meets
/// it, and the wall's strip closed on the wrong vertex. Cut, common and
/// drill less the part are valid and add up to the part and the drill.
#[test]
fn a_drill_seamed_on_its_top_line_lowered_under_a_plate_top_cuts() {
    let (model, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    let mut model = model;
    plate_top_drill(&mut model, &part, Vector::new(0.0, 0.0, 1.0), -5e-6);
}

/// The drill of [`drills_lowered_under_a_plate_top_past_the_confusion_distance_cut`]
/// lowered by 1e-6 to 1e-5, from the width a section runs along an edge
/// at, its seam turned through the eight directions
/// of [`drills_a_hair_off_a_plate_top_running_into_a_round_cut_as_the_touching_one`].
/// Every placement is valid and adds up to the part and the drill (see
/// [`drill`]); the commons of one depth agree across the seams to within
/// the confusion distance times the drill's wall; and each stands off the
/// touching drill's by no more than the depth times the drill's surface.
#[test]
#[ignore = "heavy"]
fn drills_lowered_under_a_plate_top_past_the_hug_width_cut() {
    let (base, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    let (_, r, length) = PLATE_DRILL;
    let wall = core::f64::consts::TAU * r * length;
    let surface = core::f64::consts::TAU * r * r + wall;
    let touching = plate_top_drill(&mut base.clone(), &part, Vector::new(0.0, 0.0, -1.0), 0.0);
    for dz in [-1e-6, -2e-6, -5e-6, -1e-5] {
        let mut commons = Vec::new();
        for k in 0..8 {
            let a = core::f64::consts::FRAC_PI_4 * f64::from(k);
            let seam = Vector::new(a.sin(), 0.0, -a.cos());
            let common = plate_top_drill(&mut base.clone(), &part, seam, dz);
            assert!(
                (common - touching).abs() <= dz.abs() * surface,
                "seam {k}/8 dz {dz}: common {common} against the touching drill's {touching}"
            );
            commons.push(common);
        }
        let (least, most) = commons
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &c| {
                (lo.min(c), hi.max(c))
            });
        assert!(
            most - least <= T.confusion() * wall,
            "dz {dz}: commons spread from {least} to {most} across the seams"
        );
    }
}

/// The drill of [`drills_lowered_under_a_plate_top_past_the_confusion_distance_cut`]
/// lowered by 1e-5, its seam on the top line. The drum's top line runs
/// 1e-5 under the plate top's edge on the wall at the drill's axis. Its
/// crossing of the circle of the round's end arc 1.3e-2 past the arc's
/// end stopped it there, the stop was welded to the arc's end vertex,
/// and the sew joined the wall's edge and the drum's top line as one edge
/// read twice on the wall, 1.3e-2 apart. Cut, common and drill less the
/// part are valid and add up to the part and the drill.
#[test]
fn a_drill_seamed_on_its_top_line_lowered_ten_microns_under_a_plate_top_cuts() {
    let (model, part) = corpus_part("nist_ctc_03_asme1_rc.stp");
    let mut model = model;
    plate_top_drill(&mut model, &part, Vector::new(0.0, 0.0, 1.0), -1e-5);
}

/// An oblique drill whose wall passes within a nanometre of the shaved
/// cube's vertex where its base, its face on y = 10 and its drum meet, and
/// crosses the drum's vertical edge again six micrometres up, bulging six
/// micrometres into the drum between. The part, the 10 cube within the
/// drum of radius 6 about its axis, is the square's share of the disc
/// times the height: the disc less the four segments past the sides, which
/// stay apart since the corners stand 5 sqrt 2 out. Cut, common and drill
/// less the part are valid and add up, and the common is the part's length
/// along each axis ray integrated over the drill's disc: the ray's span in
/// the three slabs of the cube and in the drum, all convex.
#[test]
fn an_oblique_drill_grazing_a_shaved_cube_s_corner_vertex_cuts() {
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(5.0, 5.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let drum = make_cylinder(&mut model, at, 6.0, 12.0, T).unwrap().shape;
    let part = ogeom::boolean::common(&mut model, &block, &drum, T)
        .unwrap()
        .shape;
    let segment = 36.0 * (5.0_f64 / 6.0).acos() - 5.0 * 11.0_f64.sqrt();
    let by_hand = (36.0 * core::f64::consts::PI - 4.0 * segment) * 10.0;
    let whole = volume(&model, &part);
    assert!(
        (whole - by_hand).abs() < by_hand * 1e-6,
        "part {whole} against {by_hand} by hand"
    );
    let start = Point::new(
        2.368_364_068_834_995_6,
        -1.404_159_733_227_249_5,
        2.140_675_890_974_280_5,
    );
    let axis = Vector::new(
        0.018_007_073_945_657_696,
        0.982_675_407_899_081_9,
        -0.184_458_092_796_950_77,
    );
    let across = Vector::new(0.0, -0.184_488_005_774_601_12, -0.982_834_765_220_131_5);
    let (radius, length) = (0.893_819_882_346_964_6, 23.178_235_329_403_02);
    let common = drill(&mut model, &part, start, (axis, across), radius, length);
    let (z, x) = (axis / axis.magnitude(), across / across.magnitude());
    let y = z.cross(x);
    let expected = across_disc(radius, |a, b| {
        let q = start + x * a + y * b;
        let (mut lo, mut hi) = (0.0_f64, length);
        for (p, d) in [(q.x, z.x), (q.y, z.y), (q.z, z.z)] {
            if d.abs() < 1e-15 {
                if !(0.0..=10.0).contains(&p) {
                    return 0.0;
                }
                continue;
            }
            let (t0, t1) = ((0.0 - p) / d, (10.0 - p) / d);
            lo = lo.max(t0.min(t1));
            hi = hi.min(t0.max(t1));
        }
        // |(q - c) + t d| = 6 in the plane square to the drum's axis.
        let (px, py, dx, dy) = (q.x - 5.0, q.y - 5.0, z.x, z.y);
        let (qa, qb, qc) = (
            dx * dx + dy * dy,
            px * dx + py * dy,
            px * px + py * py - 36.0,
        );
        let disc = qb * qb - qa * qc;
        if disc <= 0.0 {
            return 0.0;
        }
        let root = disc.sqrt();
        lo = lo.max((-qb - root) / qa);
        hi = hi.min((-qb + root) / qa);
        (hi - lo).max(0.0)
    });
    assert!(
        (common - expected).abs() < expected * 1e-6,
        "common {common} against {expected} integrated"
    );
    // The wall crosses the corner's edge 6 microns from the corner: the cut
    // keeps that crossing as its own vertex, an edge apart from the corner
    // and clear of both vertices' tolerances.
    let frame = Frame::new(
        start,
        Direction::new(axis, T).unwrap(),
        Direction::new(across, T).unwrap(),
        T,
    )
    .unwrap();
    let tool = make_cylinder(&mut model, frame, radius, length, T)
        .unwrap()
        .shape;
    let cut = ogeom::boolean::cut(&mut model, &part, &tool, T)
        .unwrap()
        .shape;
    assert!(
        short_edges_clear(&model, &cut) > 0,
        "no edge between the corner and the crossing"
    );
}

/// How many edges of `shape` are shorter than a hundredth, asserting each
/// runs between two vertices further apart than either's tolerance.
fn short_edges_clear(model: &Model, shape: &Shape) -> usize {
    let mut short = 0;
    for edge in explore_unique(model, shape, ShapeType::Edge).unwrap() {
        let Some((v0, v1)) = edge_vertices(model, &edge).unwrap() else {
            continue;
        };
        let read = |v: &Shape| {
            let data = model.node(v).unwrap().data();
            let tolerance = data.tolerance().unwrap().get();
            (data.as_vertex().unwrap().point, tolerance)
        };
        let ((p0, t0), (p1, t1)) = (read(&v0), read(&v1));
        if p0.distance(p1) > 1e-2 {
            continue;
        }
        short += 1;
        assert!(
            v0 != v1 && p0.distance(p1) > t0.max(t1),
            "an edge {} long, its vertices {t0} and {t1}",
            p0.distance(p1)
        );
    }
    short
}

/// The oblique drill above, through a shaved cube whose grazed corner owns
/// a tolerance of 1 and of 2.5 thousandths: the corner is then a junction
/// of that reach, short of the 6 thousandths to the crossing. The cut
/// keeps the crossing apart all the same, on an edge clear of both
/// vertices' tolerances, and the results are valid and add up.
#[test]
fn an_oblique_drill_grazing_a_tolerant_corner_keeps_clear_of_its_reach() {
    for reach in [1e-3, 2.5e-3] {
        let mut model = Model::new();
        let block = make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
            .unwrap()
            .shape;
        let at = Frame::new(Point::new(5.0, 5.0, -1.0), Direction::Z, Direction::X, T).unwrap();
        let drum = make_cylinder(&mut model, at, 6.0, 12.0, T).unwrap().shape;
        let part = ogeom::boolean::common(&mut model, &block, &drum, T)
            .unwrap()
            .shape;
        let corner = Point::new(5.0 - 11.0_f64.sqrt(), 10.0, 0.0);
        let vertex = explore_unique(&model, &part, ShapeType::Vertex)
            .unwrap()
            .into_iter()
            .find(|v| {
                let at = model.node(v).unwrap().data().as_vertex().unwrap().point;
                at.distance(corner) < 1e-9
            })
            .expect("the grazed corner");
        model
            .widen(&vertex, Tolerance::new(reach).unwrap())
            .unwrap();
        let start = Point::new(
            2.368_364_068_834_995_6,
            -1.404_159_733_227_249_5,
            2.140_675_890_974_280_5,
        );
        let axis = Vector::new(
            0.018_007_073_945_657_696,
            0.982_675_407_899_081_9,
            -0.184_458_092_796_950_77,
        );
        let across = Vector::new(0.0, -0.184_488_005_774_601_12, -0.982_834_765_220_131_5);
        let (radius, length) = (0.893_819_882_346_964_6, 23.178_235_329_403_02);
        drill(&mut model, &part, start, (axis, across), radius, length);
        let frame = Frame::new(
            start,
            Direction::new(axis, T).unwrap(),
            Direction::new(across, T).unwrap(),
            T,
        )
        .unwrap();
        let tool = make_cylinder(&mut model, frame, radius, length, T)
            .unwrap()
            .shape;
        let cut = ogeom::boolean::cut(&mut model, &part, &tool, T)
            .unwrap()
            .shape;
        let short = short_edges_clear(&model, &cut);
        assert!(short > 0, "corner owning {reach}: no edge to the crossing");
    }
}

/// The oblique drill through the shaved cube's grazed corner with every
/// crossing kept apart taken as folded into its corner, then with every
/// run keeping one apart taken as refused, then with the fill refusing
/// once it has kept one: each time the cut runs
/// again with the crossing snapped onto the corner, and refuses as the
/// snap did before the crossing was kept apart. Unforced, nothing runs
/// again.
#[test]
fn a_crossing_taken_as_folded_snaps_onto_its_corner_again() {
    let build = |model: &mut Model| {
        let block = make_box(model, Frame::WORLD, (10.0, 10.0, 10.0), T)
            .unwrap()
            .shape;
        let at = Frame::new(Point::new(5.0, 5.0, -1.0), Direction::Z, Direction::X, T).unwrap();
        let drum = make_cylinder(model, at, 6.0, 12.0, T).unwrap().shape;
        let part = ogeom::boolean::common(model, &block, &drum, T)
            .unwrap()
            .shape;
        let frame = Frame::new(
            Point::new(
                2.368_364_068_834_995_6,
                -1.404_159_733_227_249_5,
                2.140_675_890_974_280_5,
            ),
            Direction::new(
                Vector::new(
                    0.018_007_073_945_657_696,
                    0.982_675_407_899_081_9,
                    -0.184_458_092_796_950_77,
                ),
                T,
            )
            .unwrap(),
            Direction::new(
                Vector::new(0.0, -0.184_488_005_774_601_12, -0.982_834_765_220_131_5),
                T,
            )
            .unwrap(),
            T,
        )
        .unwrap();
        let tool = make_cylinder(
            model,
            frame,
            0.893_819_882_346_964_6,
            23.178_235_329_403_02,
            T,
        )
        .unwrap()
        .shape;
        (part, tool)
    };
    let mut model = Model::new();
    let (part, tool) = build(&mut model);
    let (kept, work) =
        ogeom_bool::work::counted(|| ogeom::boolean::cut(&mut model, &part, &tool, T));
    kept.unwrap();
    assert_eq!(work.apart_reruns, 0, "kept apart, nothing folded");
    let mut model = Model::new();
    let (part, tool) = build(&mut model);
    let (snapped, work) = ogeom_bool::work::counted(|| {
        ogeom_bool::work::snapped(|| ogeom::boolean::cut(&mut model, &part, &tool, T))
    });
    // Each attempt the refused cut retries with runs again snapped.
    assert!(work.apart_reruns >= 1, "no rerun with the crossing snapped");
    let refused = snapped.expect_err("the snapped crossing leaves the shell open, as before");
    assert!(
        refused.to_string().contains("did not close into a shell"),
        "{refused}"
    );
    let mut model = Model::new();
    let (part, tool) = build(&mut model);
    let (snapped, work) = ogeom_bool::work::counted(|| {
        ogeom_bool::work::apart_refused(|| ogeom::boolean::cut(&mut model, &part, &tool, T))
    });
    assert!(work.apart_reruns >= 1, "no rerun after the refusal");
    let refused = snapped.expect_err("the snapped crossing leaves the shell open, as before");
    assert!(
        refused.to_string().contains("did not close into a shell"),
        "the snap's refusal, not the forced one: {refused}"
    );
    let mut model = Model::new();
    let (part, tool) = build(&mut model);
    let (snapped, work) = ogeom_bool::work::counted(|| {
        ogeom_bool::work::fill_refused(|| ogeom::boolean::cut(&mut model, &part, &tool, T))
    });
    assert!(work.apart_reruns >= 1, "no rerun after the fill refused");
    let refused = snapped.expect_err("the snapped crossing leaves the shell open, as before");
    assert!(
        refused.to_string().contains("did not close into a shell"),
        "the snap's refusal, not the fill's: {refused}"
    );
}

/// A drill along y whose wall is tangent to the plane x = 0 along the line
/// z = 0.425, through `nist_ftc_11` where that plane holds the seam of the
/// torus rounding the part's outer rim (stress drill scenario, seed 71,
/// drill 4). The drill's section with the torus runs along the seam from
/// where the line enters the torus's tube to where it leaves, and touches
/// the seam at both. With the drill's own seam turned either way, cut,
/// common and drill less the part are valid, add up to the part and the
/// drill within a millionth of a cubic millimetre, well under the lens
/// between the section and the seam, and the two commons agree as closely.
#[test]
fn a_drill_tangent_to_a_torus_s_seam_plane_cuts() {
    let (base, part) = corpus_part("nist_ftc_11_asme1_rb.stp");
    let (r, length) = (9.983_700_524_027_848, 137.952_125_331_443_8);
    let start = Point::new(-9.983_700_524_027_846, -97.537_530_427_640_32, 0.425);
    let bore = core::f64::consts::PI * r * r * length;
    let mut commons = Vec::new();
    for seam in [-1.0, 1.0] {
        let mut model = base.clone();
        let frame = Frame::new(
            start,
            Direction::Y,
            Direction::new(Vector::new(seam, 0.0, 0.0), T).unwrap(),
            T,
        )
        .unwrap();
        let tool = make_cylinder(&mut model, frame, r, length, T)
            .unwrap()
            .shape;
        let whole = volume(&model, &part);
        let mut volumes = Vec::new();
        for (name, made) in [
            ("cut", ogeom::boolean::cut(&mut model, &part, &tool, T)),
            (
                "common",
                ogeom::boolean::common(&mut model, &part, &tool, T),
            ),
            ("rest", ogeom::boolean::cut(&mut model, &tool, &part, T)),
        ] {
            let made = made.unwrap_or_else(|e| panic!("{name}, seam {seam}: {e}"));
            let diagnosis = check(&model, &made.shape, T).unwrap();
            assert!(diagnosis.is_valid(), "{name}, seam {seam}: {diagnosis}");
            volumes.push(volume(&model, &made.shape));
        }
        let (cut, common, rest) = (volumes[0], volumes[1], volumes[2]);
        assert!(
            (cut + common - whole).abs() < 1e-6,
            "seam {seam}: cut {cut} + common {common} against the part's {whole}"
        );
        assert!(
            (rest + common - bore).abs() < 1e-6,
            "seam {seam}: rest {rest} + common {common} against the drill's {bore}"
        );
        commons.push(common);
    }
    assert!(
        (commons[0] - commons[1]).abs() < 1e-6,
        "the commons with the seam turned each way: {commons:?}"
    );
}
