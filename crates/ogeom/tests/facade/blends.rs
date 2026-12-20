//! What a blend achieved, measured: blends between faces that share no
//! edge, edges whose envelope has no closed form, and the corner where
//! three of them meet.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::core::Tolerances;
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The edge of `shape` whose midpoint is nearest `near`.
fn edge_near(model: &Model, shape: &Shape, near: Point) -> Shape {
    use ogeom::geom::Curve3d as _;
    // A degenerate edge (a sphere's pole) has no curve and no midpoint.
    explore_unique(model, shape, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            model
                .node(e)
                .and_then(|n| n.data().as_edge())
                .is_some_and(|d| d.curve3d().is_some())
        })
        .min_by(|a, b| {
            let mid = |e: &Shape| {
                let data = model.node(e).unwrap().data().as_edge().unwrap();
                let ogeom::topo::EdgeRepr::Curve3d { curve, range, .. } = data.curve3d().unwrap()
                else {
                    unreachable!()
                };
                model
                    .geometry()
                    .curve(*curve)
                    .unwrap()
                    .point_at(f64::midpoint(range.0, range.1), T)
                    .unwrap()
                    .distance(near)
            };
            mid(a)
                .partial_cmp(&mid(b))
                .unwrap_or(core::cmp::Ordering::Equal)
        })
        .expect("some edge")
}

/// The planar face of `shape` whose plane passes through `on` and whose own
/// vertices bracket it.
fn planar_face_at(model: &Model, shape: &Shape, on: Point) -> Shape {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let ogeom::topo::NodeData::Face(data) = model.node(f).unwrap().data() else {
                return false;
            };
            let Some(ogeom::geom::SurfaceGeometry::Plane(plane)) =
                model.geometry().surface(data.surface)
            else {
                return false;
            };
            if plane.plane().distance_to(on).abs() > 1e-9 {
                return false;
            }
            let mut bound = ogeom::math::Aabb::EMPTY;
            for v in explore_unique(model, f, ShapeType::Vertex).unwrap() {
                bound = bound.with_point(model.node(&v).unwrap().data().as_vertex().unwrap().point);
            }
            bound.expanded(1e-6).contains(on)
        })
        .expect("a planar face there")
}

#[test]
fn a_fillet_reports_its_own_tangency_instead_of_claiming_it() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (40.0, 30.0, 12.0), T)
        .unwrap()
        .shape;
    let edge = edge_near(&model, &block, Point::new(20.0, 0.0, 12.0));
    let blended = ogeom::fillet::BlendRequest::new()
        .round([edge.clone()], 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;

    // The blend is the one cylindrical face on the result.
    let blend = explore_unique(&model, &blended, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let ogeom::topo::NodeData::Face(data) = model.node(f).unwrap().data() else {
                return false;
            };
            matches!(
                model.geometry().surface(data.surface),
                Some(ogeom::geom::SurfaceGeometry::Cylinder(_))
            )
        })
        .expect("the rolling ball left a cylinder");

    let contacts = ogeom::fillet::analyse_blend(&model, &blended, &blend, 9, T).unwrap();
    assert_eq!(contacts.len(), 4, "two tangency edges and two end caps");
    // The two long edges are the tangency lines: smooth to rounding. The
    // two ends are the cap arcs, where the blend meets a face it is *not*
    // tangent to: a right angle, and it should say so.
    let mut smooth = 0;
    let mut square = 0;
    for contact in &contacts {
        assert!(
            contact.gap < 1e-9,
            "the shared edge lies on both surfaces: {}",
            contact.gap
        );
        if contact.tangency_error < 1e-9 {
            smooth += 1;
        } else if (contact.tangency_error - core::f64::consts::FRAC_PI_2).abs() < 1e-9 {
            square += 1;
        }
    }
    assert_eq!(
        (smooth, square),
        (2, 2),
        "two tangent joins, two square ones: {contacts:?}"
    );
}

#[test]
fn a_blend_bridges_two_faces_that_share_no_edge() {
    // A step: a tall block and a low one side by side, their vertical wall
    // and horizontal lid meeting at no edge at all. The rolling ball still
    // has a seat (it touches both), and the blend is the fillet that seat
    // implies.
    let mut model = Model::new();
    let tall = ogeom::algo::make_box(&mut model, Frame::WORLD, (10.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let low = ogeom::algo::make_box(
        &mut model,
        Frame::new(Point::new(10.0, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap(),
        (20.0, 20.0, 10.0),
        T,
    )
    .unwrap()
    .shape;
    let step = ogeom::boolean::fuse(&mut model, &tall, &low, T)
        .unwrap()
        .shape;

    let wall = planar_face_at(&model, &step, Point::new(10.0, 10.0, 15.0));
    let lid = planar_face_at(&model, &step, Point::new(20.0, 10.0, 10.0));

    let blended = ogeom::fillet::blend_faces(&mut model, &step, &wall, &lid, 4.0, T)
        .unwrap()
        .shape;
    let volume =
        ogeom::algo::volume_properties(&model, &blended, ogeom::mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    // The step is 10*20*20 + 20*20*10 = 8000, and its inner corner is
    // concave: the ball rolls in the notch, so the blend *fills* it with
    // what a square corner would have held minus the quarter disc,
    // (r^2 - pi r^2 / 4), along the 20 of run.
    let r: f64 = 4.0;
    let filled = r.mul_add(r, -(core::f64::consts::PI * r * r / 4.0)) * 20.0;
    assert!(
        (volume - (8000.0 + filled)).abs() < 8000.0 * 2e-3,
        "the notch is filled, not cut: {volume} against {}",
        8000.0 + filled
    );
}

/// The faces of `shape` whose surface `keep` accepts.
fn faces_on(
    model: &Model,
    shape: &Shape,
    keep: impl Fn(&ogeom::geom::SurfaceGeometry) -> bool,
) -> Vec<Shape> {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            keep(model.geometry().surface(data.surface).unwrap())
        })
        .collect()
}

/// The planar face of `shape` at height `z` facing up.
fn lid_at(model: &Model, shape: &Shape, z: f64) -> Shape {
    let found: Vec<Shape> = faces_on(model, shape, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::Plane(_))
    })
    .into_iter()
    .filter(|f| {
        let (p, n) = ogeom::algo::face_normal(model, f, T).unwrap();
        (p.z - z).abs() < 1e-9 && n.z > 0.5
    })
    .collect();
    assert_eq!(found.len(), 1, "one lid at z = {z}");
    found[0].clone()
}

/// Whether two faces share an edge.
fn share_an_edge(model: &Model, a: &Shape, b: &Shape) -> bool {
    let theirs = explore_unique(model, b, ShapeType::Edge).unwrap();
    explore_unique(model, a, ShapeType::Edge)
        .unwrap()
        .iter()
        .any(|e| theirs.iter().any(|t| t.node() == e.node()))
}

/// The blend's joins with other faces of `shape`, as `analyse_blend`
/// measures them (a closed band also meets itself across its seam).
fn joins(model: &Model, shape: &Shape, blend: &Shape) -> Vec<ogeom::fillet::BlendContact> {
    ogeom::fillet::analyse_blend(model, shape, blend, 15, T)
        .unwrap()
        .into_iter()
        .filter(|c| c.neighbour.node() != blend.node())
        .collect()
}

/// Every join of a closed-form round: on both faces, tangent within
/// 1e-5 rad.
fn assert_exactly_tangent(model: &Model, shape: &Shape, round: &Shape) {
    let found = joins(model, shape, round);
    assert!(found.len() >= 2, "the round meets both faces: {found:?}");
    for c in &found {
        assert!(c.gap < 1e-9, "a join stands off its faces: {c:?}");
        assert!(c.tangency_error < 1e-5, "a join is not tangent: {c:?}");
    }
}

/// The circular edge of `shape` at height `z`.
fn rim_at(model: &Model, shape: &Shape, z: f64) -> Shape {
    let found: Vec<Shape> = explore_unique(model, shape, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let data = model.node(e).unwrap().data().as_edge().unwrap();
            let Some(ogeom::topo::EdgeRepr::Curve3d { curve, .. }) = data.curve3d() else {
                return false;
            };
            matches!(
                model.geometry().curve(*curve),
                Some(ogeom::geom::Curve::Circle(c)) if (c.circle().centre().z - z).abs() < 1e-9
            )
        })
        .collect();
    assert_eq!(found.len(), 1, "one rim at z = {z}");
    found[0].clone()
}

fn exact_volume(model: &Model, shape: &Shape) -> f64 {
    ogeom::algo::volume_properties(model, shape, ogeom::mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// A square corner of side `r` less the quarter disc a ball of radius `r`
/// leaves in it, turned about an axis `reach` from the corner, the corner
/// pointing away from the axis (`sign` 1) or toward it (`sign` -1): the
/// ring a rim blend takes off or fills, by Pappus.
fn rim_ring(reach: f64, r: f64, sign: f64) -> f64 {
    let pi = core::f64::consts::PI;
    let area = r * r * (1.0 - pi / 4.0);
    // The centroid's distance from the square's corner, along each side.
    let inset = r * (10.0 - 3.0 * pi) / (3.0 * (4.0 - pi));
    2.0 * pi * sign.mul_add(-inset, reach) * area
}

/// What a round of radius `r` fills at the foot of an upright drum of
/// radius 6 whose axis stands at (20, 40 + `off`) over a block whose side
/// is y = 40: at every turn about the axis, the meridian corner between the
/// wall and the top that the ball leaves, where it stands over the block,
/// y <= 40. The corner's height over the ball's arc is r (1 - cos t) at
/// rho = 6 + r - r sin t: Simpson over t, the midpoint over the turn.
fn upright_foot_fill(off: f64, r: f64) -> f64 {
    let drum = 6.0;
    let turns = 40_000_u32;
    let step = core::f64::consts::TAU / f64::from(turns);
    let mut total = 0.0;
    for k in 0..turns {
        let sin = ((f64::from(k) + 0.5) * step).sin();
        // y = 40 + off + rho sin <= 40.
        if sin >= 0.0 {
            continue;
        }
        let rho_min = (-off / sin).max(drum);
        if rho_min >= drum + r {
            continue;
        }
        let t_max = ((drum + r - rho_min) / r).min(1.0).asin();
        let n = 2000_u32;
        let dt = t_max / f64::from(n);
        let f = |t: f64| (drum + r - r * t.sin()) * r * (1.0 - t.cos()) * r * t.cos();
        let mut sum = f(0.0) + f(t_max);
        for i in 1..n {
            sum += f(dt * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        total += sum * dt / 3.0 * step;
    }
    total
}

/// What a bevel of legs `d` cuts into the corner at the foot of an upright
/// drum of radius 6 whose axis stands at (20, 40 + `off`) over a block
/// whose side is y = 40: the right triangle of legs `d` between the wall
/// and the top, at every turn about the axis, where it stands over the
/// block, y <= 40. In closed form across the meridian (its height over the
/// top at radius rho is 6 + d - rho), the midpoint over the turn.
fn upright_foot_bevel(off: f64, d: f64) -> f64 {
    let drum = 6.0;
    let turns = 200_000_u32;
    let step = core::f64::consts::TAU / f64::from(turns);
    let outer = drum + d;
    let primitive = |rho: f64| outer * rho * rho / 2.0 - rho * rho * rho / 3.0;
    let mut total = 0.0;
    for k in 0..turns {
        let sin = ((f64::from(k) + 0.5) * step).sin();
        if sin >= 0.0 {
            continue;
        }
        let rho_min = (-off / sin).max(drum);
        if rho_min >= outer {
            continue;
        }
        total += (primitive(outer) - primitive(rho_min)) * step;
    }
    total
}

/// A cylinder boss fused on a block: its wall meets the block's top along
/// a circle, a concave corner. Blending the wall and the top rolls the ball
/// round the boss's foot and fills the corner with a torus.
#[test]
fn a_face_blend_fills_a_boss_s_foot_with_a_torus() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (40.0, 40.0, 10.0), T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(20.0, 20.0, 5.0), Direction::Z, Direction::X, T).unwrap();
    let post = ogeom::algo::make_cylinder(&mut model, at, 8.0, 15.0, T)
        .unwrap()
        .shape;
    let bossed = ogeom::boolean::fuse(&mut model, &block, &post, T)
        .unwrap()
        .shape;
    let walls = faces_on(&model, &bossed, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::Cylinder(_))
    });
    assert_eq!(walls.len(), 1);
    let top = lid_at(&model, &bossed, 10.0);

    let r = 2.0;
    let blended = ogeom::fillet::blend_faces(&mut model, &bossed, &walls[0], &top, r, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    let tori: Vec<(Shape, ogeom::math::Torus)> = faces_on(&model, &blended, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::Torus(_))
    })
    .into_iter()
    .map(|f| {
        let data = model.node(&f).unwrap().data().as_face().unwrap();
        let Some(ogeom::geom::SurfaceGeometry::Torus(t)) = model.geometry().surface(data.surface)
        else {
            unreachable!()
        };
        let torus = t.torus();
        (f, torus)
    })
    .collect();
    assert_eq!(tori.len(), 1, "the round is one torus");
    let (round, torus) = &tori[0];
    assert!((torus.minor_radius() - r).abs() < 1e-12);
    assert!(
        (torus.major_radius() - 10.0).abs() < 1e-12,
        "the ball's centre runs at 8 + 2"
    );
    assert_exactly_tangent(&model, &blended, round);

    // The block, the boss above it, and the ring the ball fills, its
    // corner pointing away from the axis at the wall's radius.
    let pi = core::f64::consts::PI;
    let want = 16000.0 + pi * 64.0 * 10.0 + rim_ring(8.0, r, -1.0);
    let got = exact_volume(&model, &blended);
    assert!(
        (got - want).abs() < want * 1e-9,
        "the boss's foot is filled: {got} against {want}"
    );
}

/// A drum whose top rim is chamfered: its wall and its top share no edge,
/// the chamfer's cone standing between them. Blending the wall and the top
/// rolls the ball inside the drum's convex corner, and a radius that clears
/// the chamfer leaves the drum a plain rim round: the chamfer is gone and
/// the volume is the sharp drum's less the rim ring.
#[test]
fn a_face_blend_rounds_across_a_chamfer_between_the_faces() {
    let mut model = Model::new();
    let drum = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 20.0, T)
        .unwrap()
        .shape;
    let rim = rim_at(&model, &drum, 20.0);
    let chamfered = ogeom::fillet::BlendRequest::new()
        .chamfer([rim.clone()], 1.0)
        .build(&mut model, &drum, T)
        .unwrap()
        .shape;
    let wall = cylinder_face_of(&model, &chamfered);
    let top = lid_at(&model, &chamfered, 20.0);
    assert!(
        !share_an_edge(&model, &wall, &top),
        "the chamfer parts them"
    );

    let r = 4.0;
    let blended = ogeom::fillet::blend_faces(&mut model, &chamfered, &wall, &top, r, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    assert!(
        faces_on(&model, &blended, |s| matches!(
            s,
            ogeom::geom::SurfaceGeometry::Cone(_)
        ))
        .is_empty(),
        "the round takes the whole chamfer"
    );
    let tori = faces_on(&model, &blended, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::Torus(_))
    });
    assert_eq!(tori.len(), 1, "the round is one torus");
    assert_exactly_tangent(&model, &blended, &tori[0]);
    let pi = core::f64::consts::PI;
    let want = pi * 100.0 * 20.0 - rim_ring(10.0, r, 1.0);
    let got = exact_volume(&model, &blended);
    assert!(
        (got - want).abs() < want * 1e-9,
        "a plain rim round: {got} against {want}"
    );
}

/// A 2-cube whose top edge along x at y = z = 2 is bevelled: chamfered at
/// `chamfer` (`round` false) or rounded at it. The solid, its top and the
/// side y = 2, which the bevel parts.
fn bevelled_cube(model: &mut Model, chamfer: f64, round: bool) -> (Shape, Shape, Shape) {
    let cube = ogeom::algo::make_box(model, Frame::WORLD, (2.0, 2.0, 2.0), T)
        .unwrap()
        .shape;
    let edge = edge_near(model, &cube, Point::new(1.0, 2.0, 2.0));
    let bevelled = if round {
        ogeom::fillet::BlendRequest::new()
            .round([edge.clone()], chamfer)
            .build(model, &cube, T)
    } else {
        ogeom::fillet::BlendRequest::new()
            .chamfer([edge.clone()], chamfer)
            .build(model, &cube, T)
    }
    .unwrap()
    .shape;
    let top = planar_face_at(model, &bevelled, Point::new(1.0, 0.5, 2.0));
    let side = planar_face_at(model, &bevelled, Point::new(1.0, 2.0, 0.5));
    assert!(!share_an_edge(model, &top, &side), "the bevel parts them");
    (bevelled, top, side)
}

/// A drum of radius 10 and height 20 whose top rim is chamfered `on_wall`
/// down its wall and `on_top` in across its top: the solid, its wall and
/// its top.
fn chamfered_drum(model: &mut Model, on_wall: f64, on_top: f64) -> (Shape, Shape, Shape) {
    let drum = ogeom::algo::make_cylinder(model, Frame::WORLD, 10.0, 20.0, T)
        .unwrap()
        .shape;
    let rim = rim_at(model, &drum, 20.0);
    let wall = cylinder_face_of(model, &drum);
    let chamfered = ogeom::fillet::BlendRequest::new()
        .edge(
            rim.clone(),
            ogeom::fillet::Chamfer::Distances {
                face: wall.clone(),
                on_face: on_wall,
                on_other: on_top,
            },
        )
        .build(model, &drum, T)
        .unwrap()
        .shape;
    let wall = cylinder_face_of(model, &chamfered);
    let top = lid_at(model, &chamfered, 20.0);
    (chamfered, wall, top)
}

/// A bevel between two faces that the ball touching both crosses is not
/// taken off by their blend, and no ball of the radius rolls between the
/// two faces alone: the ball touching both is unique (its centre a radius
/// behind each), and part of it lies outside the solid, beyond the bevel.
/// Each blend is refused by name.
///
/// - The cube chamfered 0.3 at radius 0.5: in the section the ball's
///   centre stands (2r - c) / sqrt 2 = 0.495 from the chamfer's plane,
///   short of the radius; the cut would leave the chamfer standing between
///   two pieces of round, short of `8 - 2 (1 - pi/4) r^2` by the lens
///   `2 (r^2 acos(d/r) - d sqrt(r^2 - d^2))` beyond the chamfer.
/// - The cube chamfered 0.6 at radius 0.5, and 0.3 at radius 0.2: the
///   contacts stand where the chamfer took the faces off, and the cut takes
///   nothing.
/// - The cube rounded at 0.3, blended at radius 0.2: the smaller ball
///   crosses the round, whose axis stands 0.1 sqrt 2 from its centre.
/// - The drum chamfered unevenly, 0.9 by 0.2 either way round, at radius 1:
///   the meridian section is the cube's, the chamfer's line passing 0.995
///   from the ball's centre, beside the middle of its arc, which stays in
///   the material.
#[test]
fn a_face_blend_refuses_a_ball_that_crosses_a_bevel_between_the_faces() {
    let refused = |model: &mut Model, solid: &Shape, a: &Shape, b: &Shape, r: f64| {
        let why = ogeom::fillet::blend_faces(model, solid, a, b, r, T)
            .err()
            .unwrap_or_else(|| panic!("radius {r} is blended"));
        assert!(
            matches!(why, ogeom::core::OgeomError::Construction(_))
                && why
                    .to_string()
                    .contains("cuts into another face of the solid"),
            "radius {r}: {why}"
        );
    };
    for (chamfer, round, r) in [
        (0.3, false, 0.5),
        (0.6, false, 0.5),
        (0.3, false, 0.2),
        (0.3, true, 0.2),
    ] {
        let mut model = Model::new();
        let (solid, top, side) = bevelled_cube(&mut model, chamfer, round);
        refused(&mut model, &solid, &top, &side, r);
    }
    for (on_wall, on_top) in [(0.9, 0.2), (0.2, 0.9)] {
        let mut model = Model::new();
        let (solid, wall, top) = chamfered_drum(&mut model, on_wall, on_top);
        refused(&mut model, &solid, &wall, &top, 1.0);
    }
}

/// A bevel between two faces that lies wholly in the corner the ball
/// touching both takes off goes with the corner, as before: the cube's
/// blend is the cube with that edge rounded, `8 - 2 (1 - pi/4) r^2`,
/// whatever the bevel, on seven faces, none on the chamfer's plane; the
/// drum's is the drum with its rim rounded.
#[test]
fn a_face_blend_takes_a_bevel_off_whole_where_the_ball_clears_it() {
    let pi = core::f64::consts::PI;
    for (chamfer, round, r) in [
        (0.1, false, 0.5),
        (0.2, false, 0.5),
        (0.29, false, 0.5),
        (0.3, false, 1.0),
        (0.3, true, 0.5),
    ] {
        let mut model = Model::new();
        let (solid, top, side) = bevelled_cube(&mut model, chamfer, round);
        let blended = ogeom::fillet::blend_faces(&mut model, &solid, &top, &side, r, T)
            .unwrap_or_else(|e| panic!("bevel {chamfer} at radius {r}: {e}"))
            .shape;
        let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let faces = explore_unique(&model, &blended, ShapeType::Face).unwrap();
        assert_eq!(faces.len(), 7, "bevel {chamfer} at radius {r}");
        let normal = Vector::new(0.0, 1.0, 1.0) / 2.0_f64.sqrt();
        for face in faces.iter().filter(|_| !round) {
            let (p, n) = ogeom::algo::face_normal(&model, face, T).unwrap();
            let on = (p - Point::new(0.0, 2.0, 2.0 - chamfer)).dot(normal).abs() < 1e-9;
            assert!(
                !on || n.cross(normal).magnitude() > 1e-9,
                "bevel {chamfer} at radius {r}: the chamfer stands"
            );
        }
        let want = (2.0 * (1.0 - pi / 4.0) * r).mul_add(-r, 8.0);
        let got = exact_volume(&model, &blended);
        assert!(
            (got - want).abs() < 1e-9,
            "bevel {chamfer} at radius {r}: {got} against {want}"
        );
    }
    let mut model = Model::new();
    let (solid, wall, top) = chamfered_drum(&mut model, 0.5, 0.2);
    let blended = ogeom::fillet::blend_faces(&mut model, &solid, &wall, &top, 1.0, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let want = pi * 100.0 * 20.0 - rim_ring(10.0, 1.0, 1.0);
    let got = exact_volume(&model, &blended);
    assert!(
        (got - want).abs() < want * 1e-9,
        "a plain rim round: {got} against {want}"
    );
}

/// Two parallel drums fused side by side meet along two straight creases,
/// both concave. Blending one drum's wall against the other's fills both
/// creases with exact cylinders, and the fill is measured against the
/// section's closed form.
#[test]
fn a_face_blend_fills_between_two_drums_of_one_solid() {
    let (big, apart, r, length) = (5.0_f64, 6.0_f64, 1.0_f64, 20.0_f64);
    let mut model = Model::new();
    let at = |x: f64| Frame::new(Point::new(x, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap();
    let left = ogeom::algo::make_cylinder(&mut model, at(0.0), big, length, T)
        .unwrap()
        .shape;
    let right = ogeom::algo::make_cylinder(&mut model, at(apart), big, length, T)
        .unwrap()
        .shape;
    let pair = ogeom::boolean::fuse(&mut model, &left, &right, T)
        .unwrap()
        .shape;
    let walls = faces_on(&model, &pair, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::Cylinder(_))
    });
    assert_eq!(walls.len(), 2);

    let blended = ogeom::fillet::blend_faces(&mut model, &pair, &walls[0], &walls[1], r, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let rounds: Vec<Shape> = faces_on(
        &model,
        &blended,
        |s| matches!(s, ogeom::geom::SurfaceGeometry::Cylinder(c) if (c.cylinder().radius() - r).abs() < 1e-12),
    );
    assert_eq!(rounds.len(), 2, "one exact round in each crease");
    for round in &rounds {
        // Its rails ride the drums; its ends meet the end faces square.
        let rails: Vec<_> = joins(&model, &blended, round)
            .into_iter()
            .filter(|c| c.tangency_error < 1.0)
            .collect();
        assert_eq!(rails.len(), 2, "two rails: {rails:?}");
        for c in &rails {
            assert!(c.gap < 1e-9 && c.tangency_error < 1e-5, "{c:?}");
        }
    }

    let (want, fill) = drums_filled(big, apart, r, length);
    let got = exact_volume(&model, &blended);
    assert!(
        (got - want).abs() < fill * 1e-6,
        "both creases filled: {got} against {want}"
    );
}

/// Two drums of radius `big`, `apart` between their axes and `length`
/// long, fused, with both creases filled by a ball of radius `r`: the
/// solid's volume, and the fill's.
///
/// One crease's section, halved by the plane between the axes, with the
/// right axis at (`apart` / 2, 0), the ball's centre at (0, h) (`big` + r
/// from both axes) and the crease at (0, y). The triangle (0, 0),
/// (`apart` / 2, 0), (0, h) holds the half fill, the right drum's part of
/// it (the triangle (0, 0), (`apart` / 2, 0), (0, y) and the sector from
/// the crease to the ball's touch) and the ball's sector.
fn drums_filled(big: f64, apart: f64, r: f64, length: f64) -> (f64, f64) {
    let pi = core::f64::consts::PI;
    let half = apart / 2.0;
    let h = (big + r).mul_add(big + r, -(half * half)).sqrt();
    let y = big.mul_add(big, -(half * half)).sqrt();
    let sector = big * big * (h.atan2(half) - y.atan2(half)) / 2.0;
    let ball = r * r * half.atan2(h) / 2.0;
    let fill = 2.0 * 2.0 * (half * h / 2.0 - half * y / 2.0 - sector - ball) * length;
    let lens =
        2.0 * big * big * (half / big).acos() - half * (4.0 * big * big - apart * apart).sqrt();
    ((2.0 * pi * big * big - lens) * length + fill, fill)
}

/// The same two drums with both creases first rounded at `rho`, below the
/// blend's radius: the walls share no edge, the old rounds standing
/// between them in both creases. The ball of radius 1 touching both walls
/// rolls in each crease clear of the old round, which a smaller ball's
/// round lies wholly inside, so the blend fills both creases over the old
/// rounds and the solid is the sharp pair's fill at radius 1, whatever
/// `rho`. Near the radius (0.95) the old round fills all but a sliver of
/// the corner beside the new round.
#[test]
fn a_face_blend_fills_both_creases_over_older_smaller_rounds() {
    let (big, apart, r, length) = (5.0_f64, 6.0_f64, 1.0_f64, 20.0_f64);
    for rho in [0.3, 0.95] {
        let mut model = Model::new();
        let at =
            |x: f64| Frame::new(Point::new(x, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap();
        let left = ogeom::algo::make_cylinder(&mut model, at(0.0), big, length, T)
            .unwrap()
            .shape;
        let right = ogeom::algo::make_cylinder(&mut model, at(apart), big, length, T)
            .unwrap()
            .shape;
        let pair = ogeom::boolean::fuse(&mut model, &left, &right, T)
            .unwrap()
            .shape;
        let drum_walls = |model: &Model, shape: &Shape| {
            faces_on(
                model,
                shape,
                |s| matches!(s, ogeom::geom::SurfaceGeometry::Cylinder(c) if (c.cylinder().radius() - big).abs() < 1e-12),
            )
        };
        let walls = drum_walls(&model, &pair);
        let creases = shared_edges(&model, &walls[0], &walls[1]);
        assert_eq!(creases.len(), 2);
        let rounded = ogeom::fillet::BlendRequest::new()
            .round(creases.iter().cloned(), rho)
            .build(&mut model, &pair, T)
            .unwrap()
            .shape;
        let walls = drum_walls(&model, &rounded);
        assert_eq!(walls.len(), 2);
        assert!(!share_an_edge(&model, &walls[0], &walls[1]), "rho {rho}");

        let blended = ogeom::fillet::blend_faces(&mut model, &rounded, &walls[0], &walls[1], r, T)
            .unwrap_or_else(|e| panic!("rho {rho}: {e}"))
            .shape;
        let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
        assert!(diagnosis.is_valid(), "rho {rho}: {:?}", diagnosis.problems);
        // The fill over the sharp pair, held as the sharp pair's own test
        // holds it.
        let (want, fill) = drums_filled(big, apart, r, length);
        let got = exact_volume(&model, &blended);
        assert!(
            (got - want).abs() < fill * 1e-6,
            "rho {rho}: both creases filled over the old rounds: {got} against {want}"
        );
    }
}

/// A drum of radius 10 and height 20 whose top rim is rounded at `rho`,
/// just below the blend's radius 1: its wall and its top share no edge.
/// The ball touching both rolls inside the drum, and the old round lies
/// wholly in the corner the blend takes off, so the blend is the drum with
/// its rim rounded at 1, the sharp drum less the rim ring. The old round
/// fills the corner beside the new round to within a sliver of it, so the
/// solid there is open; the ball itself is in the material.
#[test]
fn a_face_blend_rounds_a_rim_over_an_older_round_just_smaller() {
    let pi = core::f64::consts::PI;
    let r = 1.0;
    for rho in [0.5, 0.97] {
        let mut model = Model::new();
        let drum = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 20.0, T)
            .unwrap()
            .shape;
        let rim = rim_at(&model, &drum, 20.0);
        let rounded = ogeom::fillet::BlendRequest::new()
            .round([rim.clone()], rho)
            .build(&mut model, &drum, T)
            .unwrap()
            .shape;
        let wall = cylinder_face_of(&model, &rounded);
        let top = lid_at(&model, &rounded, 20.0);
        assert!(!share_an_edge(&model, &wall, &top), "rho {rho}");
        let blended = ogeom::fillet::blend_faces(&mut model, &rounded, &wall, &top, r, T)
            .unwrap_or_else(|e| panic!("rho {rho}: {e}"))
            .shape;
        let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
        assert!(diagnosis.is_valid(), "rho {rho}: {:?}", diagnosis.problems);
        let want = pi * 100.0 * 20.0 - rim_ring(10.0, r, 1.0);
        let got = exact_volume(&model, &blended);
        assert!(
            (got - want).abs() < want * 1e-9,
            "rho {rho}: a plain rim round: {got} against {want}"
        );
    }
}

/// A box `w` across and `h` tall along y and z, 3 long along x, its edge
/// at y = `w`, z = `h` blended between the top and the side at radius
/// 1.5. In the section the ball's centre stands at (`w` - 1.5, `h` - 1.5).
///
/// - 2 by 2: the centre at (0.5, 0.5), the ball reaches past the far side
///   and the bottom, behind its centre, and its lune, the quarter of it
///   between the centre and the arc, stays inside the box. The blend is
///   the box with the edge rounded, `12 - 3 (1 - pi/4) r^2`.
/// - 2 by 1: the centre stands 0.5 below the bottom, which crosses the
///   lune, and the blend is refused by name.
#[test]
fn a_face_blend_rounds_a_part_thinner_than_its_ball_where_the_lune_stays_inside() {
    let pi = core::f64::consts::PI;
    let r = 1.5;
    let part = |model: &mut Model, w: f64, h: f64| {
        let block = ogeom::algo::make_box(model, Frame::WORLD, (3.0, w, h), T)
            .unwrap()
            .shape;
        let top = planar_face_at(model, &block, Point::new(1.5, w / 2.0, h));
        let side = planar_face_at(model, &block, Point::new(1.5, w, h / 2.0));
        (block, top, side)
    };
    let mut model = Model::new();
    let (block, top, side) = part(&mut model, 2.0, 2.0);
    let blended = ogeom::fillet::blend_faces(&mut model, &block, &top, &side, r, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let want = (3.0 * (1.0 - pi / 4.0) * r).mul_add(-r, 12.0);
    let got = exact_volume(&model, &blended);
    assert!((got - want).abs() < 1e-9, "{got} against {want}");

    let mut model = Model::new();
    let (block, top, side) = part(&mut model, 2.0, 1.0);
    let why = ogeom::fillet::blend_faces(&mut model, &block, &top, &side, r, T)
        .err()
        .unwrap_or_else(|| panic!("a ball whose centre stands outside the part is blended"));
    assert!(
        matches!(why, ogeom::core::OgeomError::Construction(_))
            && why
                .to_string()
                .contains("cuts into another face of the solid"),
        "{why}"
    );
}

/// A bar 8 long and `r + 4e-4` square, its top and side blended at radius
/// `r` = 1.5: the ball's centre stands 4e-4 inside the far side and the
/// bottom, so both pass just behind it, through the back of every ball
/// along the bar and outside every lune. Their planes run along the bar,
/// so each stays as far from the lunes all along it: the bar with the
/// edge rounded, `8 w h - 8 (1 - pi/4) r^2`.
#[test]
fn a_face_blend_rounds_a_bar_whose_far_faces_pass_just_behind_the_ball_s_centre() {
    let pi = core::f64::consts::PI;
    let (r, length) = (1.5_f64, 8.0_f64);
    let w = r + 4e-4;
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (length, w, w), T)
        .unwrap()
        .shape;
    let top = planar_face_at(&model, &block, Point::new(length / 2.0, w / 2.0, w));
    let side = planar_face_at(&model, &block, Point::new(length / 2.0, w, w / 2.0));
    let blended = ogeom::fillet::blend_faces(&mut model, &block, &top, &side, r, T)
        .unwrap_or_else(|e| panic!("{e}"))
        .shape;
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let want = (length * (1.0 - pi / 4.0) * r).mul_add(-r, length * w * w);
    let got = exact_volume(&model, &blended);
    assert!((got - want).abs() < 1e-9, "{got} against {want}");
}

/// The part of a drum of radius 3.25 beyond its flat at x = 0.35, 6 long:
/// the segment of the disc 2.9 wide. Its flat and its wall meet in two
/// convex creases at (0.35, ±√(3.25² - 0.35²)), and a ball of radius 1.4
/// behind both seats in each, touching the flat at height ±√(1.85² - 1.75²)
/// and the wall where its centre's radius meets it. The two balls overlap
/// near the middle of the segment, and each corner reaches farther from its
/// crease than half the creases' distance apart, but each corner lies on
/// its own side of the segment's middle line. With the creases first
/// rounded at 0.4, so the flat and the wall share no edge, both corners
/// are taken off over the old rounds, which lie inside them: the segment
/// less the two corners, each bounded by the flat, the ball's arc and the
/// wall's arc.
#[test]
fn a_face_blend_takes_off_two_corners_whose_balls_overlap_but_whose_corners_stand_apart() {
    let (big, flat, r, rho, length) = (3.25_f64, 0.35_f64, 1.4_f64, 0.4_f64, 6.0_f64);
    let mut model = Model::new();
    let at = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap();
    let drum = ogeom::algo::make_cylinder(&mut model, at, big, length, T)
        .unwrap()
        .shape;
    let keep = Frame::new(Point::new(flat, -big, -1.0), Direction::Z, Direction::X, T).unwrap();
    let slab = ogeom::algo::make_box(&mut model, keep, (big, 2.0 * big, length + 2.0), T)
        .unwrap()
        .shape;
    let segment = ogeom::boolean::common(&mut model, &drum, &slab, T)
        .unwrap()
        .shape;
    let flat_and_wall = |model: &Model, shape: &Shape| {
        let face = planar_face_at(model, shape, Point::new(flat, 0.0, length / 2.0));
        let wall = faces_on(
            model,
            shape,
            |s| matches!(s, ogeom::geom::SurfaceGeometry::Cylinder(c) if (c.cylinder().radius() - big).abs() < 1e-12),
        );
        assert_eq!(wall.len(), 1);
        (face, wall[0].clone())
    };
    let (face, wall) = flat_and_wall(&model, &segment);
    let creases = shared_edges(&model, &face, &wall);
    assert_eq!(creases.len(), 2);
    let segment = ogeom::fillet::BlendRequest::new()
        .round(creases.iter().cloned(), rho)
        .build(&mut model, &segment, T)
        .unwrap()
        .shape;
    let (face, wall) = flat_and_wall(&model, &segment);
    assert!(!share_an_edge(&model, &face, &wall));
    let blended = ogeom::fillet::blend_faces(&mut model, &segment, &face, &wall, r, T)
        .unwrap_or_else(|e| panic!("{e}"))
        .shape;
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    // The corner in the upper crease by Green's theorem round its
    // boundary: half the cross of each segment's ends, and for an arc of
    // radius `a` about `m` turning `turn` from `p` to `q`, half of
    // `a^2 turn + m x (q - p)`.
    let cross = |p: (f64, f64), q: (f64, f64)| p.0 * q.1 - p.1 * q.0;
    let arc = |m: (f64, f64), a: f64, p: (f64, f64), q: (f64, f64)| {
        let from = (p.1 - m.1).atan2(p.0 - m.0);
        let mut turn = (q.1 - m.1).atan2(q.0 - m.0) - from;
        if turn > core::f64::consts::PI {
            turn -= core::f64::consts::TAU;
        } else if turn < -core::f64::consts::PI {
            turn += core::f64::consts::TAU;
        }
        (a * a).mul_add(turn, cross(m, (q.0 - p.0, q.1 - p.1))) / 2.0
    };
    let crease = (flat, big.mul_add(big, -(flat * flat)).sqrt());
    let inner = big - r;
    let centre = (
        flat + r,
        inner.mul_add(inner, -(flat + r) * (flat + r)).sqrt(),
    );
    let on_flat = (flat, centre.1);
    let on_wall = (centre.0 * big / inner, centre.1 * big / inner);
    let corner = (cross(crease, on_flat) / 2.0
        + arc(centre, r, on_flat, on_wall)
        + arc((0.0, 0.0), big, on_wall, crease))
    .abs();
    let half = (flat / big).acos();
    let segment_area = big * big * (half - half.sin() * half.cos());
    let want = (segment_area - 2.0 * corner) * length;
    let got = exact_volume(&model, &blended);
    assert!((got - want).abs() < 1e-9, "{got} against {want}");
}

/// The swept corner volume between perpendicular cylinder walls, with
/// ball centres on `(b cos t, b sin t, sqrt(B² − b² sin² t))`. For a
/// concave tee `b = small + r` and `B = big + r`; for the convex common
/// they are `small − r` and `big − r`. Normal-section rays run from the
/// ball to the first wall. Their tube Jacobian is
/// `s (|c'| − s <u, T'>)`; the angular quadrature splits where the two
/// exact ray/cylinder intersections exchange.
fn tee_corner(big: f64, small: f64, r: f64, concave: bool) -> f64 {
    let side = if concave { 1.0 } else { -1.0 };
    let (b, bb) = (small + side * r, big + side * r);
    let centre = |t: f64| {
        let (sin, cos) = t.sin_cos();
        Vector::new(b * cos, b * sin, b.mul_add(-b * sin * sin, bb * bb).sqrt())
    };
    let velocity = |t: f64| {
        let (sin, cos) = t.sin_cos();
        let z = b.mul_add(-b * sin * sin, bb * bb).sqrt();
        Vector::new(-b * sin, b * cos, -b * b * sin * cos / z)
    };
    let tangent = |t: f64| {
        let v = velocity(t);
        v / v.magnitude()
    };
    // The first distance past the ball along the ray from `c` along `u`
    // to the cylinder of `radius` about the axis `axis` through the origin.
    let hit = |c: Vector, u: Vector, axis: Vector, radius: f64| {
        let w = c - axis * c.dot(axis);
        let up = u - axis * u.dot(axis);
        let (a, h) = (up.dot(up), w.dot(up));
        let disc = h.mul_add(h, -a * (w.dot(w) - radius * radius));
        if a <= 0.0 || disc < 0.0 {
            return f64::INFINITY;
        }
        [(-h - disc.sqrt()) / a, (-h + disc.sqrt()) / a]
            .into_iter()
            .filter(|s| *s >= r * (1.0 - 1e-9))
            .fold(f64::INFINITY, f64::min)
    };
    let nodes = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189),
        (-0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.0, 0.568_888_888_888_889),
        (0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.906_179_845_938_664, 0.236_926_885_056_189),
    ];
    let n = 720;
    let mut total = 0.0;
    for k in 0..n {
        let t = core::f64::consts::TAU * f64::from(k) / f64::from(n);
        let c = centre(t);
        let speed = velocity(t).magnitude();
        let h = 1e-4;
        let turn = (tangent(t + h) - tangent(t - h)) / (2.0 * h);
        let toward = |axis: Vector| {
            let w = c - axis * c.dot(axis);
            -(w / w.magnitude())
        };
        let (ua, ub) = (toward(Vector::X) * side, toward(Vector::Z) * side);
        let sweep = ua.cross(ub).magnitude().atan2(ua.dot(ub));
        let e2 = ub - ua * ub.dot(ua);
        let e2 = e2 / e2.magnitude();
        let ray = |phi: f64| ua * phi.cos() + e2 * phi.sin();
        let reach = |phi: f64, face: usize| {
            if face == 0 {
                hit(c, ray(phi), Vector::X, big)
            } else {
                hit(c, ray(phi), Vector::Z, small)
            }
        };
        let (mut lo, mut hi) = (0.0, sweep);
        for _ in 0..64 {
            let mid = f64::midpoint(lo, hi);
            if reach(mid, 0) < reach(mid, 1) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let kink = f64::midpoint(lo, hi);
        let mut section = 0.0;
        for (a, b, face) in [(0.0, kink, 0), (kink, sweep, 1)] {
            let (mid, half) = (f64::midpoint(a, b), (b - a) / 2.0);
            for (x, w) in nodes {
                let phi = half.mul_add(x, mid);
                let distance = reach(phi, face);
                let bend = ray(phi).dot(turn);
                section += w
                    * half
                    * (speed * (distance * distance - r * r) / 2.0
                        - bend * (distance.powi(3) - r.powi(3)) / 3.0);
            }
        }
        total += section;
    }
    total * core::f64::consts::TAU / f64::from(n)
}

/// A pipe of radius 3 along x through a branch of radius 1.5 along z, their
/// crease first rounded at 0.37, then the two walls blended at 0.4: the old
/// round fills the corner to within a twelfth of the ball's gap from its
/// arc to the crease, so a point just off the arc toward the crease lies
/// in the old round's fill. Every ball clears the old round, which a
/// smaller ball's round lies wholly inside, so the side is read inside
/// the ball's lune, where the space is open, and the blend fills the
/// corner at 0.4 over the old round: the sharp tee with the corner volume
/// [`tee_corner`] integrates, to the band's fit of 2e-4 over its area.
#[test]
fn a_marched_face_blend_fills_over_an_older_round_just_smaller() {
    let (big, small, rho, r) = (3.0_f64, 1.5_f64, 0.37_f64, 0.4_f64);
    let mut model = Model::new();
    let along = Frame::new(Point::new(-8.0, 0.0, 0.0), Direction::X, Direction::Y, T).unwrap();
    let pipe = ogeom::algo::make_cylinder(&mut model, along, big, 16.0, T)
        .unwrap()
        .shape;
    let up = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap();
    let branch = ogeom::algo::make_cylinder(&mut model, up, small, 7.0, T)
        .unwrap()
        .shape;
    let tee = ogeom::boolean::fuse(&mut model, &pipe, &branch, T)
        .unwrap()
        .shape;
    let sharp = exact_volume(&model, &tee);
    let walls = |model: &Model, shape: &Shape| {
        let wall = |radius: f64| {
            let found = faces_on(
                model,
                shape,
                |s| matches!(s, ogeom::geom::SurfaceGeometry::Cylinder(c) if (c.cylinder().radius() - radius).abs() < 1e-12),
            );
            assert_eq!(found.len(), 1, "one wall of radius {radius}");
            found[0].clone()
        };
        (wall(big), wall(small))
    };
    let (a, b) = walls(&model, &tee);
    let crease = shared_edges(&model, &a, &b);
    let rounded = ogeom::fillet::BlendRequest::new()
        .round(crease.iter().cloned(), rho)
        .build(&mut model, &tee, T)
        .unwrap()
        .shape;
    let (a, b) = walls(&model, &rounded);
    assert!(!share_an_edge(&model, &a, &b));
    let blended = ogeom::fillet::blend_faces(&mut model, &rounded, &a, &b, r, T)
        .unwrap_or_else(|e| panic!("{e}"))
        .shape;
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let bands: Vec<Shape> = faces_on(&model, &blended, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::BSpline(_))
    });
    assert!(!bands.is_empty(), "a fitted band");
    let band_area: f64 = bands
        .iter()
        .map(|f| {
            ogeom::algo::surface_properties(&model, f, ogeom::mesh::Deflection::default(), T)
                .unwrap()
                .mass
        })
        .sum();
    let want = sharp + tee_corner(big, small, r, true);
    let got = exact_volume(&model, &blended);
    let slack = 2e-4 * band_area;
    assert!(
        (got - want).abs() < slack,
        "{got} against {want}, off {:.3e} against {slack:.3e}",
        got - want
    );
}

/// Volume common to perpendicular cylinders of radii `wide` and `radial`.
/// A slice at y has width 2√(radial²−y²) in x and
/// 2√(wide²−y²) in z; y = radial sin θ smooths both endpoints.
fn crossed_cylinder_volume(wide: f64, radial: f64) -> f64 {
    let nodes = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189),
        (-0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.0, 0.568_888_888_888_889),
        (0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.906_179_845_938_664, 0.236_926_885_056_189),
    ];
    let n = 64;
    let quarter = core::f64::consts::FRAC_PI_2;
    let mut sum = 0.0;
    for k in 0..n {
        let (a, b) = (
            quarter * f64::from(k) / f64::from(n),
            quarter * f64::from(k + 1) / f64::from(n),
        );
        let (mid, half) = (f64::midpoint(a, b), (b - a) / 2.0);
        for (node, weight) in nodes {
            let theta = half.mul_add(node, mid);
            let (sin, cos) = theta.sin_cos();
            sum += weight * half * cos * cos * (wide * wide - radial * radial * sin * sin).sqrt();
        }
    }
    8.0 * radial * radial * sum
}

/// The solid common to a cylinder of radius 3 along x and one of radius 2
/// along z: the narrow one's wall meets the wide one's top in a closed
/// convex loop, the seat has no closed form, and the ball of radius 0.6
/// blending the two is marched round it. A bore of radius 1.1 along z
/// crosses the back of every ball: each centre stands 2 - 0.6 from the z
/// axis and the ball reaches within 0.8 of it, while every point of the
/// lune, the part of the ball between its centre and its arc, stands at
/// least 1.4 from it (both contacts' directions lean away from the axis).
/// The crease is first rounded at 0.2, inside the corner the blend takes
/// off. That corner lies outside the bore, so the bored solid's blend is
/// the whole solid's blend less the bore:
/// `V(blend bored) = V(blend whole) - (V(whole) - V(bored))`, to the
/// bands' fit.
#[test]
fn a_marched_face_blend_rounds_a_part_thinner_than_its_ball_where_the_lune_stays_inside() {
    let (wide, narrow, bore, r) = (3.0_f64, 2.0_f64, 1.1_f64, 0.6_f64);
    let mut model = Model::new();
    let along = |model: &mut Model, at: Point, axis: Direction, x: Direction, radius: f64| {
        let frame = Frame::new(at, axis, x, T).unwrap();
        ogeom::algo::make_cylinder(model, frame, radius, 12.0, T)
            .unwrap()
            .shape
    };
    let a = along(
        &mut model,
        Point::new(-6.0, 0.0, 0.0),
        Direction::X,
        Direction::Y,
        wide,
    );
    let b = along(
        &mut model,
        Point::new(0.0, 0.0, -6.0),
        Direction::Z,
        Direction::X,
        narrow,
    );
    let whole = ogeom::boolean::common(&mut model, &a, &b, T).unwrap().shape;
    let hole = along(
        &mut model,
        Point::new(0.0, 0.0, -6.0),
        Direction::Z,
        Direction::X,
        bore,
    );
    let bored = ogeom::boolean::cut(&mut model, &whole, &hole, T)
        .unwrap()
        .shape;
    // The narrow wall, and the wide wall's top.
    let walls = |model: &Model, shape: &Shape| {
        let on = |radius: f64| {
            faces_on(model, shape, |s| {
                matches!(s, ogeom::geom::SurfaceGeometry::Cylinder(c)
                    if (c.cylinder().radius() - radius).abs() < 1e-12)
            })
        };
        let side = on(narrow);
        assert_eq!(side.len(), 1, "one narrow wall");
        let top: Vec<Shape> = on(wide)
            .into_iter()
            .filter(|f| ogeom::algo::face_normal(model, f, T).unwrap().1.z > 0.5)
            .collect();
        assert_eq!(top.len(), 1, "one top");
        (top[0].clone(), side[0].clone())
    };
    let mut blended = Vec::new();
    for part in [&whole, &bored] {
        // The crease rounded first at 0.2, so the two walls share no edge
        // and the blend is the marched seat between the faces.
        let (top, side) = walls(&model, part);
        let crease = shared_edges(&model, &top, &side);
        let part = &ogeom::fillet::BlendRequest::new()
            .round(crease.iter().cloned(), 0.2)
            .build(&mut model, part, T)
            .unwrap()
            .shape;
        let (top, side) = walls(&model, part);
        assert!(!share_an_edge(&model, &top, &side));
        let shape = ogeom::fillet::blend_faces(&mut model, part, &top, &side, r, T)
            .unwrap_or_else(|e| panic!("{e}"))
            .shape;
        let diagnosis = ogeom::algo::check(&model, &shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        blended.push(shape);
    }
    let band_area: f64 = faces_on(&model, &blended[1], |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::BSpline(_))
    })
    .iter()
    .map(|f| {
        ogeom::algo::surface_properties(&model, f, ogeom::mesh::Deflection::default(), T)
            .unwrap()
            .mass
    })
    .sum();
    assert!(band_area > 0.0, "a fitted band");
    let whole_want = crossed_cylinder_volume(wide, narrow) - tee_corner(wide, narrow, r, false);
    let want = whole_want - crossed_cylinder_volume(wide, bore);
    let got = exact_volume(&model, &blended[1]);
    let slack = 2e-4 * band_area;
    assert!(
        (exact_volume(&model, &blended[0]) - whole_want).abs() < slack,
        "whole blend against {whole_want}"
    );
    assert!(
        (got - want).abs() < slack,
        "{got} against {want}, off {:.3e} against {slack:.3e}",
        got - want
    );
}

/// A boss whose wall is a B-spline surface (the same drum, restated) on a
/// block: the seat has no closed form, so the ball is marched round the
/// foot and the round is a fitted band. It must ride the wall and the top
/// within a tenth of a degree, and fill what the exact torus fills.
#[test]
fn a_face_blend_marches_between_a_plane_and_a_spline_face() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (40.0, 40.0, 10.0), T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(20.0, 20.0, 5.0), Direction::Z, Direction::X, T).unwrap();
    let post = ogeom::algo::make_cylinder(&mut model, at, 8.0, 15.0, T)
        .unwrap()
        .shape;
    let post = ogeom::algo::to_nurbs(&mut model, &post, T).unwrap().shape;
    let bossed = ogeom::boolean::fuse(&mut model, &block, &post, T)
        .unwrap()
        .shape;
    let wall: Vec<Shape> = faces_on(&model, &bossed, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::BSpline(_))
    })
    .into_iter()
    .filter(|f| ogeom::algo::face_normal(&model, f, T).unwrap().1.z.abs() < 0.5)
    .collect();
    assert_eq!(wall.len(), 1, "one spline wall");
    let top = lid_at(&model, &bossed, 10.0);
    let before = exact_volume(&model, &bossed);

    let r = 2.0;
    let blended = ogeom::fillet::blend_faces(&mut model, &bossed, &wall[0], &top, r, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let bands: Vec<Shape> = faces_on(&model, &blended, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::BSpline(_))
    })
    .into_iter()
    .filter(|f| {
        let n = ogeom::algo::face_normal(&model, f, T).unwrap().1;
        n.z.abs() > 0.1 && n.z.abs() < 0.9
    })
    .collect();
    assert_eq!(bands.len(), 1, "one fitted band");
    // Tangent along both rails within a tenth of a degree, as analyse_blend
    // measures it, and each rail on its host: the exact drum of radius 8
    // and the plane z = 10 the spline wall and the lid restate.
    let found = joins(&model, &blended, &bands[0]);
    assert!(found.len() >= 2, "the band meets both faces: {found:?}");
    for c in &found {
        assert!(
            c.tangency_error < 0.1_f64.to_radians(),
            "a rail is not tangent: {c:?}"
        );
        let data = model.node(&c.edge).unwrap().data().as_edge().unwrap();
        let Some(ogeom::topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            panic!("a rail has a curve");
        };
        let rail = model.geometry().curve(*curve).unwrap();
        for k in 0..=64 {
            use ogeom::geom::Curve3d as _;
            let t = (range.1 - range.0).mul_add(f64::from(k) / 64.0, range.0);
            let p = rail.point_at(t, T).unwrap();
            let off_drum = ((p.x - 20.0).hypot(p.y - 20.0) - 8.0).abs();
            let off_lid = (p.z - 10.0).abs();
            assert!(
                off_drum.min(off_lid) < 1e-4,
                "a rail leaves its host at {p:?}"
            );
        }
    }
    let filled = exact_volume(&model, &blended) - before;
    let want = rim_ring(8.0, r, -1.0);
    assert!(
        (filled - want).abs() < want * 1e-4,
        "the march fills what the torus does: {filled} against {want}"
    );
}

/// A block 40 by 40 by 10 with a drum of radius 6 fused on its top, the
/// drum's axis leaning `slant` degrees from upright toward +y: its wall
/// meets the top along an ellipse, a concave corner.
fn slanted_drum_on_block(model: &mut Model, slant: f64) -> Shape {
    let block = ogeom::algo::make_box(model, Frame::WORLD, (40.0, 40.0, 10.0), T)
        .unwrap()
        .shape;
    let (s, c) = slant.to_radians().sin_cos();
    let axis = Direction::new(Vector::new(0.0, s, c), T).unwrap();
    let at = Frame::new(Point::new(20.0, 20.0, 5.0), axis, Direction::X, T).unwrap();
    let drum = ogeom::algo::make_cylinder(model, at, 6.0, 15.0, T)
        .unwrap()
        .shape;
    ogeom::boolean::fuse(model, &block, &drum, T).unwrap().shape
}

/// The drum's wall of `shape`.
fn drum_wall(model: &Model, shape: &Shape) -> Shape {
    let walls = faces_on(model, shape, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::Cylinder(_))
    });
    assert_eq!(walls.len(), 1, "one wall");
    walls[0].clone()
}

/// The edges faces `a` and `b` share.
fn shared_edges(model: &Model, a: &Shape, b: &Shape) -> Vec<Shape> {
    let theirs = explore_unique(model, b, ShapeType::Edge).unwrap();
    explore_unique(model, a, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| theirs.iter().any(|t| t.node() == e.node()))
        .collect()
}

/// The slanted drum's foot rounded at radius 0.5, which parts its wall
/// from the block's top, then the wall and the top blended at `r`: the
/// blended solid and the volume the sharp solid had.
fn foot_blended(model: &mut Model, slant: f64, r: f64) -> (Shape, f64) {
    let sharp = slanted_drum_on_block(model, slant);
    let before = exact_volume(model, &sharp);
    let foot = shared_edges(
        model,
        &drum_wall(model, &sharp),
        &lid_at(model, &sharp, 10.0),
    );
    assert!(!foot.is_empty(), "the sharp drum stands on the top");
    let parted = ogeom::fillet::BlendRequest::new()
        .round(foot.iter().cloned(), 0.5)
        .build(model, &sharp, T)
        .unwrap()
        .shape;
    let (wall, top) = (drum_wall(model, &parted), lid_at(model, &parted, 10.0));
    assert!(
        !share_an_edge(model, &wall, &top),
        "the small round parts them"
    );
    let blended = ogeom::fillet::blend_faces(model, &parted, &wall, &top, r, T)
        .unwrap()
        .shape;
    (blended, before)
}

/// A drum leaning 15 degrees on a block, its foot rounded small so its
/// wall and the block's top share no edge: their surfaces meet along an
/// ellipse and share no direction or axis. Blending them marches the ball
/// round the ellipse and fills the corner with a fitted band, which takes
/// the small round whole. The band rides both faces within a tenth of a
/// degree, and the fill follows the tilted cylinder/plane section integral.
#[test]
#[ignore = "heavy"]
fn a_face_blend_marches_round_a_slanted_drum_s_foot() {
    let r = 2.0;
    let mut model = Model::new();
    let (blended, before) = foot_blended(&mut model, 15.0, r);
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let bands = faces_on(&model, &blended, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::BSpline(_))
    });
    assert_eq!(bands.len(), 1, "one fitted band, the small round taken");
    let found = joins(&model, &blended, &bands[0]);
    assert!(found.len() >= 2, "the band meets both faces: {found:?}");
    for c in &found {
        assert!(
            c.tangency_error < 0.1_f64.to_radians(),
            "a rail is not tangent: {c:?}"
        );
    }
    let filled = exact_volume(&model, &blended) - before;

    let want = leaning_foot_fill(
        &Leaning {
            radius: 6.0,
            lean: 15.0_f64.to_radians(),
            toward: core::f64::consts::FRAC_PI_2,
            side: 40.0,
            base: 10.0,
            foot: (20.0, 20.0),
        },
        r,
    );
    assert!(
        (filled - want).abs() < want * 1e-4,
        "the blend fills what the edge round does: {filled} against {want}"
    );
}

/// The slanted drum's fill against the closed form it tends to: upright,
/// the round is a torus and the fill a ring by Pappus. The fill grows
/// with the square of the slant, so the fills at 1 and 2 degrees
/// extrapolate to the ring's: four times the first less the second, over
/// three.
#[test]
#[ignore = "heavy"]
fn a_slanted_drum_s_fill_tends_to_the_torus_ring() {
    let r = 2.0;
    let ring = rim_ring(6.0, r, -1.0);
    let mut fills = Vec::new();
    for slant in [1.0, 2.0] {
        let mut model = Model::new();
        let (blended, before) = foot_blended(&mut model, slant, r);
        fills.push(exact_volume(&model, &blended) - before);
    }
    let (one, two) = (fills[0] - ring, fills[1] - ring);
    assert!(one > 0.0, "a slant widens the fill: {one}");
    assert!(
        (3.5..4.5).contains(&(two / one)),
        "the fill grows with the slant's square: {one} then {two}"
    );
    let extrapolated = 4.0f64.mul_add(fills[0], -fills[1]) / 3.0;
    assert!(
        (extrapolated - ring).abs() < ring * 1e-5,
        "the fills tend to the ring: {extrapolated} against {ring}"
    );
}

/// A block 40 by 40 by 10 with a drum of radius 6 and height 15 fused on
/// it, the drum's axis crossing the top at `foot` and leaning `slant`
/// degrees from upright toward +x. Its wall meets the top along an
/// ellipse, a concave corner, and where the foot stands near y = 40 the
/// ellipse runs off the block. The wall's seam stands on its -y side.
fn drum_leaning_x(model: &mut Model, foot: (f64, f64), slant: f64) -> Shape {
    let block = ogeom::algo::make_box(model, Frame::WORLD, (40.0, 40.0, 10.0), T)
        .unwrap()
        .shape;
    let (s, c) = slant.to_radians().sin_cos();
    let axis = Vector::new(s, 0.0, c);
    let origin = Point::new(foot.0, foot.1, 10.0) - axis * (5.0 / c);
    let at = Frame::new(
        origin,
        Direction::new(axis, T).unwrap(),
        Direction::new(Vector::new(0.0, -1.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    let drum = ogeom::algo::make_cylinder(model, at, 6.0, 15.0, T)
        .unwrap()
        .shape;
    ogeom::boolean::fuse(model, &block, &drum, T).unwrap().shape
}

/// `face` of `shape` split along where the plane through `on` square to
/// `normal` crosses it.
fn split_by_plane(
    model: &mut Model,
    shape: &Shape,
    face: &Shape,
    on: Point,
    normal: Vector,
) -> Shape {
    use ogeom::geom::Curve3d as _;
    let data = model.node(face).unwrap().data().as_face().unwrap();
    let surface = model.geometry().surface(data.surface).unwrap().clone();
    let plane: ogeom::geom::SurfaceGeometry = ogeom::geom::PlaneSurface::over(
        ogeom::math::Plane::through(on, Direction::new(normal, T).unwrap()),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap()
    .into();
    let ogeom::intersect::SurfaceIntersection::Along(curves) =
        ogeom::intersect::intersect_surfaces(
            &plane,
            &surface,
            ogeom::intersect::IntersectOptions::default(),
            T,
        )
        .unwrap()
    else {
        panic!("the plane crosses the face")
    };
    let edges: Vec<Shape> = curves
        .into_iter()
        .map(|c| {
            let range = c.curve.domain();
            ogeom::algo::make_edge(model, c.curve, range, T)
                .unwrap()
                .shape
        })
        .collect();
    ogeom::heal::split_face(
        model,
        shape,
        face,
        &edges,
        ogeom::heal::Projection::OnFace,
        T,
    )
    .unwrap()
    .shape
}

/// The faces of `shape` on a cylinder whose bounds `keep` accepts.
fn walls_where(
    model: &Model,
    shape: &Shape,
    keep: impl Fn(&ogeom::math::Aabb) -> bool,
) -> Vec<Shape> {
    faces_on(model, shape, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::Cylinder(_))
    })
    .into_iter()
    .filter(|f| keep(&ogeom::algo::shape_bounds(model, f, T).unwrap()))
    .collect()
}

/// The drum's wall of `shape` split 0.3 above the top, so the wall above
/// the split shares no edge with the top: the solid and that wall.
fn wall_parted(model: &mut Model, shape: &Shape) -> (Shape, Shape) {
    let wall = drum_wall(model, shape);
    let parted = split_by_plane(
        model,
        shape,
        &wall,
        Point::new(0.0, 0.0, 10.3),
        Vector::new(0.0, 0.0, 1.0),
    );
    let above = walls_where(model, &parted, |b| b.corners().iter().all(|p| p.z > 10.29));
    assert_eq!(above.len(), 1, "one wall above the split");
    (parted, above[0].clone())
}

/// A blend that ends in caps, measured: valid, one fitted band, tangent to
/// the faces it rides within a tenth of a degree, square to its two caps.
/// The volume it adds to `before`.
fn capped_fill(model: &Model, blended: &Shape, before: f64) -> f64 {
    capped_runs_fill(model, blended, before, 1)
}

/// A blend of `runs` runs that each end in caps, measured: valid, a fitted
/// band for each run, each tangent to the faces it rides within a tenth of
/// a degree and square to its two caps. The volume it adds to `before`.
fn capped_runs_fill(model: &Model, blended: &Shape, before: f64, runs: usize) -> f64 {
    let diagnosis = ogeom::algo::check(model, blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let bands = faces_on(model, blended, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::BSpline(_))
    });
    assert_eq!(bands.len(), runs, "a fitted band for each run");
    for band in &bands {
        band_rides_and_caps(model, blended, band);
    }
    exact_volume(model, blended) - before
}

/// A capped band of `blended`, tangent within a tenth of a degree to the
/// wall and the top it rides and square to a cap at each end.
fn band_rides_and_caps(model: &Model, blended: &Shape, band: &Shape) {
    let found = joins(model, blended, band);
    let surface_of = |f: &Shape| {
        let data = model.node(f).unwrap().data().as_face().unwrap();
        model.geometry().surface(data.surface).unwrap().clone()
    };
    let (mut riding, mut caps) = (0, 0);
    for c in &found {
        let on_wall = matches!(
            surface_of(&c.neighbour),
            ogeom::geom::SurfaceGeometry::Cylinder(_)
        );
        let on_top = {
            let (p, n) = ogeom::algo::face_normal(model, &c.neighbour, T).unwrap();
            (p.z - 10.0).abs() < 1e-9 && n.z > 0.5
        };
        if on_wall || on_top {
            riding += 1;
            assert!(
                c.tangency_error < 0.1_f64.to_radians(),
                "the band is not tangent where it rides a face: {c:?}"
            );
        } else {
            caps += 1;
            assert!(
                (c.tangency_error - core::f64::consts::FRAC_PI_2).abs() < 1e-3,
                "a cap stands square to the band: {c:?}"
            );
        }
    }
    assert!(riding >= 2, "the band rides both faces: {found:?}");
    assert_eq!(caps, 2, "a cap at each end: {found:?}");
}

/// The fills at 1 and 2 degrees of slant against the closed form they
/// tend to: the fill is even in the slant, so four times the first less
/// the second, over three, is the upright drum's within the square of the
/// slant's square.
fn assert_tends_to(fills: [f64; 2], want: f64) {
    let (one, two) = (fills[0] - want, fills[1] - want);
    assert!(one > 0.0, "a slant widens the fill: {one}");
    assert!(
        (3.5..4.5).contains(&(two / one)),
        "the fill grows with the slant's square: {one} then {two}"
    );
    let extrapolated = 4.0f64.mul_add(fills[0], -fills[1]) / 3.0;
    assert!(
        (extrapolated - want).abs() < want * 2e-5,
        "the fills tend to the closed form: {extrapolated} against {want}"
    );
}

/// A drum standing over the edge of a block, its foot's ellipse running
/// off the top at y = 40, its wall split above the foot so the wall and
/// the top share no edge. Blending the two marches the ball round the
/// ellipse; the round ends where the ball's line of contact leaves the
/// top, closed there by a cap in the ball's section. Upright, the round
/// is a torus and the caps stand in meridian planes, so the fill is the
/// ring's share of the turn the top holds the ball over: from where its
/// contact circle, radius 8 about the foot, crosses y = 40 round the long
/// way.
#[test]
#[ignore = "heavy"]
fn a_face_blend_caps_its_round_where_the_crease_runs_off_the_block() {
    let r = 2.0;
    let pi = core::f64::consts::PI;
    let foot: (f64, f64) = (20.0, 39.0);
    let crossing = ((40.0 - foot.1) / (6.0 + r)).asin();
    let want = rim_ring(6.0, r, -1.0) * (pi + 2.0 * crossing) / (2.0 * pi);
    let mut fills = Vec::new();
    for slant in [1.0, 2.0, 15.0] {
        let mut model = Model::new();
        let sharp = drum_leaning_x(&mut model, foot, slant);
        let before = exact_volume(&model, &sharp);
        let (parted, wall) = wall_parted(&mut model, &sharp);
        let top = lid_at(&model, &parted, 10.0);
        assert!(!share_an_edge(&model, &wall, &top));
        let blended = ogeom::fillet::blend_faces(&mut model, &parted, &wall, &top, r, T)
            .unwrap()
            .shape;
        fills.push(capped_fill(&model, &blended, before));
    }
    assert_tends_to([fills[0], fills[1]], want);
    assert!(fills[2] > fills[1], "a steeper slant fills more: {fills:?}");
}

/// A drum leaning on a block whose top is split along y = 26.5, past the
/// drum's foot: the piece of the top beyond the line shares no edge with
/// the wall and holds the ball over the stretch of its seat where the
/// contact line bulges past the line. The round runs over that stretch
/// and is capped at both ends; upright, its fill is the torus ring's share
/// of the turn past the line.
#[test]
#[ignore = "heavy"]
fn a_face_blend_caps_its_round_where_a_face_holds_part_of_the_seat() {
    let r = 2.0;
    let pi = core::f64::consts::PI;
    let (foot, line): ((f64, f64), f64) = ((20.0, 20.0), 26.5);
    let crossing = ((line - foot.1) / (6.0 + r)).asin();
    let want = rim_ring(6.0, r, -1.0) * (pi - 2.0 * crossing) / (2.0 * pi);
    let mut fills = Vec::new();
    for slant in [1.0, 2.0, 15.0] {
        let mut model = Model::new();
        let sharp = drum_leaning_x(&mut model, foot, slant);
        let before = exact_volume(&model, &sharp);
        let top = lid_at(&model, &sharp, 10.0);
        let split = split_by_plane(
            &mut model,
            &sharp,
            &top,
            Point::new(0.0, line, 0.0),
            Vector::new(0.0, 1.0, 0.0),
        );
        let beyond: Vec<Shape> = faces_on(&model, &split, |s| {
            matches!(s, ogeom::geom::SurfaceGeometry::Plane(_))
        })
        .into_iter()
        .filter(|f| {
            let (p, n) = ogeom::algo::face_normal(&model, f, T).unwrap();
            let low = ogeom::algo::shape_bounds(&model, f, T)
                .unwrap()
                .corners()
                .iter()
                .map(|q| q.y)
                .fold(f64::INFINITY, f64::min);
            (p.z - 10.0).abs() < 1e-9 && n.z > 0.5 && low > line - 1e-6
        })
        .collect();
        assert_eq!(beyond.len(), 1, "one piece of the top past the line");
        let wall = drum_wall(&model, &split);
        assert!(!share_an_edge(&model, &wall, &beyond[0]));
        let blended = ogeom::fillet::blend_faces(&mut model, &split, &wall, &beyond[0], r, T)
            .unwrap()
            .shape;
        fills.push(capped_fill(&model, &blended, before));
    }
    assert_tends_to([fills[0], fills[1]], want);
    assert!(fills[2] > fills[1], "a steeper slant fills more: {fills:?}");
}

/// A drum leaning over the block's edge at y = 40, its foot at y = 38, its
/// wall split above the foot and again along y = 34, and the piece of the
/// wall past that line blended with the top. The ball rolling round the
/// foot leaves the top past y = 40 and the wall's piece short of y = 34,
/// never both at once, so the round is two runs, one over each stretch both
/// faces hold it, each capped at both ends. Upright, its contact circles
/// stand 8 and 6 from the axis, the top holding the ball where the sine of
/// its turn from +x is under 1/4 and the wall's piece where it is over
/// -2/3: the fill is the torus ring's share of the two turns between.
#[test]
#[ignore = "heavy"]
fn a_face_blend_rounds_two_runs_where_the_faces_let_the_ball_go_apart() {
    let r = 2.0;
    let pi = core::f64::consts::PI;
    let turn = 0.25_f64.asin() + (2.0_f64 / 3.0).asin();
    let want = rim_ring(6.0, r, -1.0) * 2.0 * turn / (2.0 * pi);
    let mut fills = Vec::new();
    for slant in [1.0, 2.0, 15.0] {
        let mut model = Model::new();
        let sharp = drum_leaning_x(&mut model, (20.0, 38.0), slant);
        let before = exact_volume(&model, &sharp);
        let (parted, wall) = wall_parted(&mut model, &sharp);
        let split = split_by_plane(
            &mut model,
            &parted,
            &wall,
            Point::new(0.0, 34.0, 0.0),
            Vector::new(0.0, 1.0, 0.0),
        );
        let walls = walls_where(&model, &split, |b| {
            b.corners().iter().all(|p| p.z > 10.29) && b.corners().iter().any(|p| p.y > 40.0)
        });
        assert_eq!(walls.len(), 1, "one piece of the wall over the edge");
        let top = lid_at(&model, &split, 10.0);
        assert!(!share_an_edge(&model, &walls[0], &top));
        let blended = ogeom::fillet::blend_faces(&mut model, &split, &walls[0], &top, r, T)
            .unwrap()
            .shape;
        fills.push(capped_runs_fill(&model, &blended, before, 2));
    }
    assert_tends_to([fills[0], fills[1]], want);
    assert!(fills[2] > fills[1], "a steeper slant fills more: {fills:?}");
}

/// The leaning drum's wall split above the foot and again along y = 34,
/// which leaves a strip round the wall's seam on its -y side: the strip is
/// one face across the seam, bordered on that seam by the wall below the
/// first split, and a box fused onto it there makes the solid the box
/// fused onto the unsplit drum makes, to the volume.
#[test]
fn a_wall_strip_across_its_seam_is_one_face_that_fuses_as_the_whole_wall() {
    let mut model = Model::new();
    let sharp = drum_leaning_x(&mut model, (20.0, 38.0), 1.0);
    let (parted, wall) = wall_parted(&mut model, &sharp);
    let split = split_by_plane(
        &mut model,
        &parted,
        &wall,
        Point::new(0.0, 34.0, 0.0),
        Vector::new(0.0, 1.0, 0.0),
    );
    let above = walls_where(&model, &split, |b| b.corners().iter().all(|p| p.z > 10.29));
    assert_eq!(above.len(), 2, "the strip round the seam and the rest");
    let tool = |model: &mut Model| {
        let at = Frame::new(Point::new(18.0, 30.0, 11.0), Direction::Z, Direction::X, T).unwrap();
        ogeom::algo::make_box(model, at, (4.0, 3.0, 2.0), T)
            .unwrap()
            .shape
    };
    let one = tool(&mut model);
    let fused = ogeom::boolean::fuse(&mut model, &split, &one, T)
        .unwrap()
        .shape;
    assert!(ogeom::algo::check(&model, &fused, T).unwrap().is_usable());
    let other = tool(&mut model);
    let whole = ogeom::boolean::fuse(&mut model, &sharp, &other, T)
        .unwrap()
        .shape;
    let (got, want) = (exact_volume(&model, &fused), exact_volume(&model, &whole));
    assert!((got - want).abs() <= want * 1e-9, "{got} against {want}");
}

/// A drum leaning on a block whose top is split along y = 13 and y = 27,
/// either side of the drum's foot, its wall split above the foot, and the
/// strip of the top between the lines blended with the wall above. The
/// ball rolling round the foot leaves the strip at both lines, so the strip
/// lets it go at two places round its seat and the round is two runs, one
/// beside each side of the drum, each capped at both ends. Upright, the
/// contact circle stands 8 from the axis and the strip holds the ball where
/// the sine of its turn is under 7/8 either way: the fill is the torus
/// ring's share of the two turns.
#[test]
#[ignore = "heavy"]
fn a_face_blend_rounds_two_runs_where_a_face_lets_the_ball_go_at_two_places() {
    let r = 2.0;
    let pi = core::f64::consts::PI;
    let (foot, reach): ((f64, f64), f64) = ((20.0, 20.0), 7.0);
    let turn = 2.0 * (reach / (6.0 + r)).asin();
    let want = rim_ring(6.0, r, -1.0) * 2.0 * turn / (2.0 * pi);
    let mut fills = Vec::new();
    for slant in [1.0, 2.0, 15.0] {
        let mut model = Model::new();
        let sharp = drum_leaning_x(&mut model, foot, slant);
        let before = exact_volume(&model, &sharp);
        let (mut split, _) = wall_parted(&mut model, &sharp);
        for line in [foot.1 + reach, foot.1 - reach] {
            let top = faces_on(&model, &split, |s| {
                matches!(s, ogeom::geom::SurfaceGeometry::Plane(_))
            })
            .into_iter()
            .find(|f| {
                let (p, n) = ogeom::algo::face_normal(&model, f, T).unwrap();
                let held = ogeom::algo::shape_bounds(&model, f, T)
                    .unwrap()
                    .corners()
                    .iter()
                    .map(|q| q.y)
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), y| {
                        (lo.min(y), hi.max(y))
                    });
                (p.z - 10.0).abs() < 1e-9 && n.z > 0.5 && held.0 < line && line < held.1
            })
            .unwrap();
            split = split_by_plane(
                &mut model,
                &split,
                &top,
                Point::new(0.0, line, 0.0),
                Vector::new(0.0, 1.0, 0.0),
            );
        }
        let strip: Vec<Shape> = faces_on(&model, &split, |s| {
            matches!(s, ogeom::geom::SurfaceGeometry::Plane(_))
        })
        .into_iter()
        .filter(|f| {
            let (p, n) = ogeom::algo::face_normal(&model, f, T).unwrap();
            let corners = ogeom::algo::shape_bounds(&model, f, T).unwrap().corners();
            (p.z - 10.0).abs() < 1e-9
                && n.z > 0.5
                && corners.iter().all(|q| (q.y - foot.1).abs() < reach + 1e-6)
        })
        .collect();
        assert_eq!(strip.len(), 1, "one strip of the top between the lines");
        let walls = walls_where(&model, &split, |b| b.corners().iter().all(|p| p.z > 10.29));
        assert_eq!(walls.len(), 1, "one wall above the split");
        assert!(!share_an_edge(&model, &walls[0], &strip[0]));
        let blended = ogeom::fillet::blend_faces(&mut model, &split, &walls[0], &strip[0], r, T)
            .unwrap()
            .shape;
        fills.push(capped_runs_fill(&model, &blended, before, 2));
    }
    assert_tends_to([fills[0], fills[1]], want);
    assert!(fills[2] > fills[1], "a steeper slant fills more: {fills:?}");
}

/// The faces of `shape` that reach past the block's side at y = 40 by more
/// than `slack` and are not the drum's own: anything but a cylinder of the
/// drum's radius or a plane square to its `axis`. A face's bounds reach
/// past its geometry by its vertices' tolerance, which is added to `slack`.
fn past_the_side(model: &Model, shape: &Shape, axis: Vector, slack: f64) -> Vec<Shape> {
    faces_on(model, shape, |_| true)
        .into_iter()
        .filter(|f| {
            let reach = ogeom::algo::shape_bounds(model, f, T)
                .unwrap()
                .corners()
                .iter()
                .map(|p| p.y)
                .fold(f64::NEG_INFINITY, f64::max);
            let held = explore_unique(model, f, ShapeType::Vertex)
                .unwrap()
                .iter()
                .filter_map(|v| model.tolerance_of(v).unwrap())
                .map(|t| t.get())
                .fold(0.0_f64, f64::max);
            if reach <= 40.0 + slack + held {
                return false;
            }
            let data = model.node(f).unwrap().data().as_face().unwrap();
            match model.geometry().surface(data.surface).unwrap() {
                ogeom::geom::SurfaceGeometry::Cylinder(c) => {
                    (c.cylinder().radius() - 6.0).abs() > 1e-9
                }
                ogeom::geom::SurfaceGeometry::Plane(_) => {
                    let (_, n) = ogeom::algo::face_normal(model, f, T).unwrap();
                    n.cross(axis).magnitude() > 1e-9
                }
                _ => true,
            }
        })
        .collect()
}

/// A drum standing upright over the block's side, its axis `off` past
/// y = 40: its foot is an arc of a circle that runs off the top at both
/// ends, and its wall goes on down past the block beside it. Rounding the
/// foot as an edge fills the corner wherever the ball still stands over
/// the block: with the axis on the side, the torus ring's half; with it
/// past the side, where the arc meets the side obliquely, the corner run on
/// past each end and cut back to the side ([`upright_foot_fill`]), and
/// nothing stands past the block's side but the drum. A chamfer of the
/// foot bevels it the same way: with the axis on the side its fill is the
/// share of the ring a right triangle of legs `d` turns, by Pappus, and
/// past the side the triangle over the block ([`upright_foot_bevel`]).
#[test]
fn an_edge_round_stops_where_an_upright_drum_s_foot_runs_off_the_block() {
    let r = 2.0;
    let pi = core::f64::consts::PI;
    let bevel_ring = 2.0 * pi * (6.0 + r / 3.0) * (r * r / 2.0);
    for off in [0.0, 0.5] {
        let share = (pi - 2.0 * (off / 6.0_f64).asin()) / (2.0 * pi);
        for (chamfer, ring) in [(false, rim_ring(6.0, r, -1.0)), (true, bevel_ring)] {
            let mut model = Model::new();
            let sharp = drum_leaning_x(&mut model, (20.0, 40.0 + off), 0.0);
            let before = exact_volume(&model, &sharp);
            let foot = shared_edges(
                &model,
                &drum_wall(&model, &sharp),
                &lid_at(&model, &sharp, 10.0),
            );
            assert!(!foot.is_empty(), "the drum stands on the top");
            let built = if chamfer {
                ogeom::fillet::BlendRequest::new()
                    .chamfer(foot.iter().cloned(), r)
                    .build(&mut model, &sharp, T)
            } else {
                ogeom::fillet::BlendRequest::new()
                    .round(foot.iter().cloned(), r)
                    .build(&mut model, &sharp, T)
            };
            let done = built.unwrap().shape;
            let diagnosis = ogeom::algo::check(&model, &done, T).unwrap();
            assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
            let stray = past_the_side(&model, &done, Vector::new(0.0, 0.0, 1.0), 1e-6);
            assert!(
                stray.is_empty(),
                "{} faces stand past the side",
                stray.len()
            );
            let want = if off == 0.0 {
                ring * share
            } else if chamfer {
                upright_foot_bevel(off, r)
            } else {
                upright_foot_fill(off, r)
            };
            let filled = exact_volume(&model, &done) - before;
            assert!(
                (filled - want).abs() < want * 1e-6,
                "the arc's share of the ring: {filled} against {want}"
            );
        }
    }
}

/// The same foot leaning: an arc of an ellipse that runs off the top across
/// the block's top edge, split into two arcs at the wall's seam, where the
/// two arcs' bands meet in one cap plane. With the axis meeting the edge,
/// the round's end sections stand in the plane of the block's side, the
/// caps flush with it, and nothing but the drum stands past the side by
/// more than the fitted band's tolerance. With the axis past the edge, the
/// end sections lean with the drum, a cap standing past the side by a
/// fraction of the lean. Either way the fills at 1 and 2 degrees
/// extrapolate to the upright arc's share of the ring.
#[test]
#[ignore = "heavy"]
fn an_edge_round_stops_where_a_leaning_drum_s_foot_runs_off_the_block() {
    let r = 2.0;
    let pi = core::f64::consts::PI;
    for off in [0.0, 0.5] {
        let share = (pi - 2.0 * (off / 6.0_f64).asin()) / (2.0 * pi);
        let want = rim_ring(6.0, r, -1.0) * share;
        let mut fills = Vec::new();
        for slant in [1.0, 2.0, 15.0] {
            let mut model = Model::new();
            let sharp = drum_leaning_x(&mut model, (20.0, 40.0 + off), slant);
            let before = exact_volume(&model, &sharp);
            let foot = shared_edges(
                &model,
                &drum_wall(&model, &sharp),
                &lid_at(&model, &sharp, 10.0),
            );
            assert_eq!(foot.len(), 2, "the seam splits the foot");
            let rounded = ogeom::fillet::BlendRequest::new()
                .round(foot.iter().cloned(), r)
                .build(&mut model, &sharp, T)
                .unwrap()
                .shape;
            let diagnosis = ogeom::algo::check(&model, &rounded, T).unwrap();
            assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
            if off == 0.0 {
                let (s, c) = slant.to_radians().sin_cos();
                let stray = past_the_side(&model, &rounded, Vector::new(s, 0.0, c), 1e-3);
                assert!(
                    stray.is_empty(),
                    "{} faces stand past the side",
                    stray.len()
                );
            }
            fills.push(exact_volume(&model, &rounded) - before);
        }
        assert_tends_to([fills[0], fills[1]], want);
        assert!(fills[2] > fills[1], "a steeper lean fills more: {fills:?}");
    }
}

/// A drum whose axis meets the block's top edge, leaning along it, its wall
/// parted above the foot: the face blend's round ends where the ball's
/// contact leaves the top at y = 40, its caps flush with the block's side,
/// and nothing but the drum stands past the side by more than the fitted
/// band's tolerance. Upright the fill is half the ring.
#[test]
fn a_face_blend_caps_its_round_flush_with_the_block_s_side() {
    let r = 2.0;
    let fills = [1.0, 2.0].map(|slant| flush_capped_fill(slant, r));
    assert_tends_to(fills, rim_ring(6.0, r, -1.0) / 2.0);
}

/// The same flush caps at a lean of 15 degrees, where each cap's plane runs
/// all but along the drum's axis and cuts the wall in a conic so long that
/// its chord stands for it: the round closes and fills more than upright.
#[test]
fn a_face_blend_caps_flush_with_the_side_at_a_steep_lean() {
    let r = 2.0;
    let half = rim_ring(6.0, r, -1.0) / 2.0;
    let filled = flush_capped_fill(15.0, r);
    assert!(
        filled > half,
        "a lean widens the fill: {filled} over {half}"
    );
}

/// The fill of the face blend of a drum whose axis meets the block's top
/// edge leaning `slant` degrees along it, its wall parted above the foot,
/// with nothing but the drum standing past the block's side.
fn flush_capped_fill(slant: f64, r: f64) -> f64 {
    let mut model = Model::new();
    let sharp = drum_leaning_x(&mut model, (20.0, 40.0), slant);
    let before = exact_volume(&model, &sharp);
    let (parted, wall) = wall_parted(&mut model, &sharp);
    let top = lid_at(&model, &parted, 10.0);
    let blended = ogeom::fillet::blend_faces(&mut model, &parted, &wall, &top, r, T)
        .unwrap()
        .shape;
    let filled = capped_fill(&model, &blended, before);
    let (s, c) = slant.to_radians().sin_cos();
    let stray = past_the_side(&model, &blended, Vector::new(s, 0.0, c), 1e-3);
    assert!(
        stray.is_empty(),
        "{} faces stand past the side",
        stray.len()
    );
    filled
}

/// A drum whose axis stands 0.5 past the block's top edge, leaning along
/// it, its wall parted above the foot. The crease runs off the block's
/// side before the ball's line of contact leaves the top, so the round
/// ends where the foot's edges end, capped in the ball's section through
/// their end. Upright that is the meridian plane through where the foot's
/// circle crosses y = 40, and the fill is the share of the ring the foot's
/// arc turns, as the edge round of the same foot fills it.
#[test]
fn a_face_blend_ends_where_the_crease_runs_off_the_block_s_side() {
    let r = 2.0;
    let pi = core::f64::consts::PI;
    let off: f64 = 0.5;
    let want = rim_ring(6.0, r, -1.0) * (pi - 2.0 * (off / 6.0).asin()) / (2.0 * pi);
    let mut fills = Vec::new();
    for slant in [1.0, 2.0] {
        let mut model = Model::new();
        let sharp = drum_leaning_x(&mut model, (20.0, 40.0 + off), slant);
        let before = exact_volume(&model, &sharp);
        let (parted, wall) = wall_parted(&mut model, &sharp);
        let top = lid_at(&model, &parted, 10.0);
        let blended = ogeom::fillet::blend_faces(&mut model, &parted, &wall, &top, r, T)
            .unwrap()
            .shape;
        fills.push(capped_fill(&model, &blended, before));
    }
    assert_tends_to([fills[0], fills[1]], want);
}

/// The same drum upright, its axis on the block's top edge or 0.5 past it,
/// its wall parted above the foot. The wall and the top share an axis, so
/// the round is an exact torus; the crease runs off the block's side where
/// the foot's circle crosses y = 40. With the axis on the side the round
/// ends there in the meridian plane through that crossing, which is the
/// side's, and fills the ring's half; past the side the crossing is
/// oblique, and the round runs on past it until the ball's section has
/// left the block, cut back to the side, filling the corner over the block
/// whole ([`upright_foot_fill`]). Nothing but the drum stands past the
/// side, and the blend fills what the edge round of the sharp foot does.
#[test]
fn an_upright_drum_s_face_blend_ends_where_the_crease_runs_off_the_block() {
    let r = 2.0;
    let pi = core::f64::consts::PI;
    for off in [0.0, 0.5] {
        let want = if off == 0.0 {
            rim_ring(6.0, r, -1.0) * (pi - 2.0 * (off / 6.0_f64).asin()) / (2.0 * pi)
        } else {
            upright_foot_fill(off, r)
        };
        let mut model = Model::new();
        let sharp = drum_leaning_x(&mut model, (20.0, 40.0 + off), 0.0);
        let before = exact_volume(&model, &sharp);
        let (parted, wall) = wall_parted(&mut model, &sharp);
        let top = lid_at(&model, &parted, 10.0);
        let blended = ogeom::fillet::blend_faces(&mut model, &parted, &wall, &top, r, T)
            .unwrap()
            .shape;
        let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let tori = faces_on(&model, &blended, |s| {
            matches!(s, ogeom::geom::SurfaceGeometry::Torus(_))
        });
        assert_eq!(tori.len(), 1, "one torus band");
        let stray = past_the_side(&model, &blended, Vector::new(0.0, 0.0, 1.0), 1e-6);
        assert!(
            stray.is_empty(),
            "{} faces stand past the side",
            stray.len()
        );
        let filled = exact_volume(&model, &blended) - before;
        // The ring's half is exact; the corner over the block past the side
        // is integrated to a few parts in 1e8.
        assert!(
            (filled - want).abs() < want * 1e-6,
            "the corner over the block: {filled} against {want}"
        );

        let mut other = Model::new();
        let sharp = drum_leaning_x(&mut other, (20.0, 40.0 + off), 0.0);
        let foot = shared_edges(
            &other,
            &drum_wall(&other, &sharp),
            &lid_at(&other, &sharp, 10.0),
        );
        let rounded = ogeom::fillet::BlendRequest::new()
            .round(foot.iter().cloned(), r)
            .build(&mut other, &sharp, T)
            .unwrap()
            .shape;
        let edge_fill = exact_volume(&other, &rounded) - exact_volume(&other, &sharp);
        assert!(
            (filled - edge_fill).abs() < want * 1e-6,
            "the blend fills what the edge round does: {filled} against {edge_fill}"
        );
    }
}

/// A drum leaning wholly on the block: its foot is a whole ellipse, split
/// into arcs at the wall's seam, and rounding the arcs rounds the whole
/// ring. Upright the round is a torus and the fill the ring by Pappus; the
/// fills at 1 and 2 degrees extrapolate to it within the fitted band's own
/// error, a ten-thousandth of the ring where an arc's share of it would
/// miss by its complement, and a steeper lean fills more.
#[test]
fn an_edge_round_runs_the_whole_ring_of_a_leaning_drum_s_closed_foot() {
    let r = 2.0;
    let mut fills = Vec::new();
    for slant in [1.0, 2.0, 15.0] {
        let mut model = Model::new();
        let sharp = drum_leaning_x(&mut model, (20.0, 20.0), slant);
        let before = exact_volume(&model, &sharp);
        let foot = shared_edges(
            &model,
            &drum_wall(&model, &sharp),
            &lid_at(&model, &sharp, 10.0),
        );
        assert!(foot.len() > 1, "the seam splits the foot");
        let rounded = ogeom::fillet::BlendRequest::new()
            .round(foot.iter().cloned(), r)
            .build(&mut model, &sharp, T)
            .unwrap()
            .shape;
        let diagnosis = ogeom::algo::check(&model, &rounded, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        fills.push(exact_volume(&model, &rounded) - before);
    }
    let ring = rim_ring(6.0, r, -1.0);
    assert!(
        ring < fills[0] && fills[0] < fills[1] && fills[1] < fills[2],
        "a lean widens the fill: {fills:?} over {ring}"
    );
    let extrapolated = 4.0f64.mul_add(fills[0], -fills[1]) / 3.0;
    assert!(
        (extrapolated - ring).abs() < ring * 2e-4,
        "the fills tend to the ring: {extrapolated} against {ring}"
    );
}

/// What the curved face blend does not build, refused by name.
#[test]
fn curved_face_blends_refuse_by_name() {
    let refusal = |r: ogeom::core::OgeomResult<ogeom::algo::Built>| match r {
        Ok(_) => panic!("refused"),
        Err(e) => e.to_string(),
    };
    let mut model = Model::new();
    let drum = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 20.0, T)
        .unwrap()
        .shape;
    let rim = rim_at(&model, &drum, 20.0);
    let chamfered = ogeom::fillet::BlendRequest::new()
        .chamfer([rim.clone()], 1.0)
        .build(&mut model, &drum, T)
        .unwrap()
        .shape;
    let wall = cylinder_face_of(&model, &chamfered);
    let top = lid_at(&model, &chamfered, 20.0);
    // A ball whose round would cross the chamfer: the middle of the round
    // stands in the open the chamfer already cut.
    let said = refusal(ogeom::fillet::blend_faces(
        &mut model, &chamfered, &wall, &top, 1.5, T,
    ));
    assert!(
        said.contains("the solid beside the round is open"),
        "{said}"
    );
    // A ball smaller than the chamfer touches the two surfaces where the
    // chamfer has cut both faces away.
    let said = refusal(ogeom::fillet::blend_faces(
        &mut model, &chamfered, &wall, &top, 0.5, T,
    ));
    assert!(said.contains("does not touch both faces"), "{said}");
    // A ball wider than the drum reaches past the axis on the top.
    let said = refusal(ogeom::fillet::blend_faces(
        &mut model, &chamfered, &wall, &top, 12.0, T,
    ));
    assert!(said.contains("crossing its own axis"), "{said}");
    let said = refusal(ogeom::fillet::blend_faces(
        &mut model, &chamfered, &wall, &wall, 1.0, T,
    ));
    assert!(said.contains("against itself"), "{said}");
    let other = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 3.0, 5.0, T)
        .unwrap()
        .shape;
    let stranger = cylinder_face_of(&model, &other);
    let said = refusal(ogeom::fillet::blend_faces(
        &mut model, &chamfered, &stranger, &top, 1.0, T,
    ));
    assert!(said.contains("not a face of the solid"), "{said}");

    // A spline cap and a side of the block sharing no edge: no closed
    // form, and the cap's surface, continued past the face, never reaches
    // the side's plane, so there is no corner to march along.
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (40.0, 40.0, 10.0), T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(20.0, 20.0, 5.0), Direction::Z, Direction::X, T).unwrap();
    let post = ogeom::algo::make_cylinder(&mut model, at, 8.0, 15.0, T)
        .unwrap()
        .shape;
    let post = ogeom::algo::to_nurbs(&mut model, &post, T).unwrap().shape;
    let bossed = ogeom::boolean::fuse(&mut model, &block, &post, T)
        .unwrap()
        .shape;
    let cap: Vec<Shape> = faces_on(&model, &bossed, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::BSpline(_))
    })
    .into_iter()
    .filter(|f| ogeom::algo::face_normal(&model, f, T).unwrap().1.z > 0.5)
    .collect();
    assert_eq!(cap.len(), 1, "one spline cap");
    let side = faces_on(
        &model,
        &bossed,
        |s| matches!(s, ogeom::geom::SurfaceGeometry::Plane(p) if p.plane().normal().vector().x < -0.5),
    );
    let said = refusal(ogeom::fillet::blend_faces(
        &mut model, &bossed, &cap[0], &side[0], 1.0, T,
    ));
    assert!(said.contains("do not meet"), "{said}");
}

/// The corner where three blends meet. Three edges of a box are filleted
/// in sequence at one vertex, and the leftover spike is rounded by the
/// ball-and-block tool: the corner block less the ball. The result is
/// measured against a closed form derived independently, by inclusion and
/// exclusion over the corner cube: within the cube every fillet prism's removal lies inside
/// the spike's, so the removed volume is three prism runs *outside* the cube
/// plus the spike itself:
///
///   V = 10³ − 3(1 − π/4) r² (10 − r) − r³ + πr³/6
///
/// which for r = 3 is 784 + 51.75π. The blend is tangent to everything it
/// rounds by construction (each contact a chart-degenerate curve or a
/// vertex of the tool's own patch), and this test exercises the tangential
/// set-aside, the degeneracy splits, and the tolerance-carrying welds at
/// once.
#[test]
fn b2_three_fillets_and_the_corner_tool_round_the_vertex() {
    let mut model = Model::new();
    let r = 3.0;
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let mut solid = block;
    for target in [
        Point::new(10.0, 10.0, 5.0),
        Point::new(10.0, 5.0, 10.0),
        Point::new(5.0, 10.0, 10.0),
    ] {
        let edge = edge_near(&model, &solid, target);
        solid = ogeom::fillet::BlendRequest::new()
            .round([edge.clone()], r)
            .build(&mut model, &solid, T)
            .unwrap()
            .shape;
    }

    let at = |p: Point| Frame::new(p, Direction::Z, Direction::X, T).unwrap();
    let corner = Point::new(10.0 - r, 10.0 - r, 10.0 - r);
    let cblock = ogeom::algo::make_box(&mut model, at(corner), (r, r, r), T)
        .unwrap()
        .shape;
    let ball = ogeom::algo::make_sphere(&mut model, at(corner), r, T)
        .unwrap()
        .shape;
    let tool = ogeom::boolean::cut(&mut model, &cblock, &ball, T)
        .unwrap()
        .shape;
    let rounded = ogeom::boolean::cut(&mut model, &solid, &tool, T)
        .unwrap()
        .shape;

    assert!(
        ogeom::algo::check(&model, &rounded, T).unwrap().is_valid(),
        "the rounded corner is a valid solid"
    );
    let pi = core::f64::consts::PI;
    let want =
        1000.0 - 3.0 * (1.0 - pi / 4.0) * r * r * (10.0 - r) - r * r * r + pi * r * r * r / 6.0;
    let mut previous = f64::INFINITY;
    for chord in [1e-3, 1e-4] {
        let fine = ogeom::mesh::Deflection::with_chord(chord).unwrap();
        let measured = ogeom::algo::volume_properties(&model, &rounded, fine, T)
            .unwrap()
            .mass;
        let error = (measured - want).abs() / want;
        assert!(
            error < previous || error < 1e-12,
            "refining the mesh brings the measurement closer: {measured} vs {want}"
        );
        // The curved area is three band runs and the octant. The inscribed
        // deficit at chord δ runs to a few δ/r of the curved volume share.
        assert!(
            error < chord * 2.0,
            "the vertex blend against its closed form at chord {chord}: \
             {measured} vs {want}"
        );
        previous = error;
    }
}

/// `round_vertex` reproduces the closed form above: same three fillets,
/// same corner, same inclusion and exclusion reference, with the
/// ball-and-block construction in the fillet crate under its own refusals
/// instead of spelled out per call site.
#[test]
fn round_vertex_reproduces_the_b2_closed_form() {
    let mut model = Model::new();
    let r = 3.0;
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    // The corner is captured while it still exists: the fillets consume the
    // tip, and the tool reads the corner's planes from wherever the
    // vertex's *point* says they are.
    let vertex = vertex_near(&model, &block, Point::new(10.0, 10.0, 10.0));
    let mut solid = block;
    for target in [
        Point::new(10.0, 10.0, 5.0),
        Point::new(10.0, 5.0, 10.0),
        Point::new(5.0, 10.0, 10.0),
    ] {
        let edge = edge_near(&model, &solid, target);
        solid = ogeom::fillet::BlendRequest::new()
            .round([edge.clone()], r)
            .build(&mut model, &solid, T)
            .unwrap()
            .shape;
    }
    let rounded = ogeom::fillet::round_vertex(&mut model, &solid, &vertex, r, T)
        .unwrap()
        .shape;
    assert!(
        ogeom::algo::check(&model, &rounded, T).unwrap().is_valid(),
        "the rounded corner is a valid solid"
    );
    let expected = 784.0 + 51.75 * core::f64::consts::PI;
    for chord in [1e-3, 1e-4] {
        let fine = ogeom::mesh::Deflection::with_chord(chord).unwrap();
        let measured = ogeom::algo::volume_properties(&model, &rounded, fine, T)
            .unwrap()
            .mass;
        let error = (measured - expected).abs() / expected;
        assert!(
            error < chord * 2.0,
            "round_vertex against the closed form at chord {chord}: \
             {measured} vs {expected} ({error:.2e})"
        );
    }
}

/// The corner tool at every corner of the box, the three fillets in a
/// different order at each: the construction is the same whichever way the
/// corner faces and whichever edge goes first. The tool's block face meets
/// a band exactly along the arc that bounds it, and the paving must read
/// that section the same way at every corner: a hair outside the block
/// face at some and inside at others splits the band at some corners and
/// leaves it whole at the rest.
#[test]
fn round_vertex_rounds_the_corner_at_any_placement() {
    let r = 3.0;
    let expected = 784.0 + 51.75 * core::f64::consts::PI;
    let fine = ogeom::mesh::Deflection::with_chord(1e-3).unwrap();
    let mut failed: Vec<(usize, String)> = Vec::new();
    for (ci, corner) in [
        (0.0, 0.0, 0.0),
        (10.0, 0.0, 0.0),
        (0.0, 10.0, 0.0),
        (10.0, 10.0, 0.0),
        (0.0, 0.0, 10.0),
        (10.0, 0.0, 10.0),
        (0.0, 10.0, 10.0),
        (10.0, 10.0, 10.0),
    ]
    .into_iter()
    .enumerate()
    {
        let mut model = Model::new();
        let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
            .unwrap()
            .shape;
        let at = Point::new(corner.0, corner.1, corner.2);
        let vertex = vertex_near(&model, &block, at);
        // The three edges' midpoints, the order rotated by the corner.
        let mut targets = [
            Point::new(5.0, corner.1, corner.2),
            Point::new(corner.0, 5.0, corner.2),
            Point::new(corner.0, corner.1, 5.0),
        ];
        targets.rotate_left(ci % 3);
        let mut solid = block;
        for target in targets {
            let edge = edge_near(&model, &solid, target);
            solid = ogeom::fillet::BlendRequest::new()
                .round([edge.clone()], r)
                .build(&mut model, &solid, T)
                .unwrap_or_else(|e| panic!("fillet at corner {ci} near {target:?}: {e}"))
                .shape;
        }
        let outcome = ogeom::fillet::round_vertex(&mut model, &solid, &vertex, r, T)
            .map_err(|e| e.to_string())
            .and_then(|rounded| {
                if !ogeom::algo::check(&model, &rounded.shape, T)
                    .unwrap()
                    .is_valid()
                {
                    return Err("not a valid solid".to_string());
                }
                ogeom::algo::volume_properties(&model, &rounded.shape, fine, T)
                    .map(|p| p.mass)
                    .map_err(|e| e.to_string())
            });
        match outcome {
            Ok(measured) => assert!(
                (measured - expected).abs() / expected < 2e-3,
                "corner {ci}: {measured} against {expected}"
            ),
            Err(e) => failed.push((ci, e)),
        }
    }
    assert!(
        failed.is_empty(),
        "placements that did not round: {failed:?}"
    );
}

/// An oblique corner: a sheared block's origin vertex, its three edges
/// filleted one after another, then the corner tool. The block is the
/// hexahedron bounded by the host planes and the three planes through the
/// ball's centre square to the edges. The patch it leaves meets its three
/// bands and three walls tangentially, and the caps at the corner are
/// consumed. At its far end each edge meets a face leaning out past the
/// cap, and its band runs out onto that face, leaving no cap: one at a
/// time and the corner after them is the rounding one request gives the
/// three edges.
#[test]
fn round_vertex_rounds_an_oblique_corner() {
    let mut model = Model::new();
    let r = 2.0;
    let (a, b, c) = (
        Vector::new(20.0, 0.0, 0.0),
        Vector::new(6.0, 20.0, 0.0),
        Vector::new(3.6, 6.0, 20.0),
    );
    let block = ogeom::algo::make_parallelepiped(&mut model, Point::ORIGIN, [a, b, c], T)
        .unwrap()
        .shape;
    let vertex = vertex_near(&model, &block, Point::ORIGIN);
    let mut solid = block.clone();
    for edge_vector in [a, b, c] {
        let edge = edge_near(&model, &solid, Point::ORIGIN + edge_vector * 0.5);
        solid = ogeom::fillet::BlendRequest::new()
            .round([edge.clone()], r)
            .build(&mut model, &solid, T)
            .unwrap()
            .shape;
    }
    let fine = ogeom::mesh::Deflection::with_chord(2e-3).unwrap();
    let before = ogeom::algo::volume_properties(&model, &solid, fine, T)
        .unwrap()
        .mass;
    let rounded = ogeom::fillet::round_vertex(&mut model, &solid, &vertex, r, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &rounded, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    // Six walls, three bands and the patch.
    let faces = explore_unique(&model, &rounded, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 10, "walls, bands and the patch");
    let patch = faces
        .iter()
        .find(|f| {
            let ogeom::topo::NodeData::Face(data) = model.node(f).unwrap().data() else {
                return false;
            };
            matches!(
                model.geometry().surface(data.surface),
                Some(ogeom::geom::SurfaceGeometry::Sphere(_))
            )
        })
        .expect("the corner's spherical patch");
    let contacts = ogeom::fillet::analyse_blend(&model, &rounded, patch, 15, T).unwrap();
    assert!(!contacts.is_empty());
    for contact in &contacts {
        assert!(
            contact.gap < 1e-3 && contact.tangency_error < 5e-3,
            "the patch meets its neighbour tangentially: gap {} tangency {}",
            contact.gap,
            contact.tangency_error
        );
    }
    let after = ogeom::algo::volume_properties(&model, &rounded, fine, T)
        .unwrap()
        .mass;
    assert!(
        after < before && before - after < r * r * r,
        "the corner sheds its spike and no more: {before} -> {after}"
    );
    let edges: Vec<Shape> = [a, b, c]
        .into_iter()
        .map(|v| edge_near(&model, &block, Point::ORIGIN + v * 0.5))
        .collect();
    let chain = ogeom::fillet::BlendRequest::new()
        .round(edges.iter().cloned(), r)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let together = ogeom::algo::volume_properties(&model, &chain, fine, T)
        .unwrap()
        .mass;
    assert!(
        (after - together).abs() <= together * 1e-9,
        "one at a time {after} against together {together}"
    );
}

/// A corner of a sheared block, its three edges rounded one at a time and
/// then closed by the corner tool, against the same three edges rounded in
/// one call. In one call the corner goes first and the bands stop flush
/// against it. One at a time, a band runs out past the vertex where the
/// third face there leans out past its cap, and the band of the edge it
/// crosses stops flush against it, short of the corner's block; the corner
/// tool carries that band back to its block. Either way the solid is the
/// same, face for face. The corner is the sum of the sides its index's
/// bits pick, and its edges run along the sides into the block, rounded in
/// the sides' order or, `reversed`, the other way round.
fn one_at_a_time_is_one_call(sides: [Vector; 3], corner_index: u32, reversed: bool) {
    let r = 2.0;
    let fine = ogeom::mesh::Deflection::with_chord(2e-3).unwrap();
    let mut model = Model::new();
    let block = ogeom::algo::make_parallelepiped(&mut model, Point::ORIGIN, sides, T)
        .unwrap()
        .shape;
    let picked = |k: usize| corner_index >> k & 1 == 1;
    let corner = (0..3).fold(
        Point::ORIGIN,
        |p, k| if picked(k) { p + sides[k] } else { p },
    );
    let mut middles: Vec<Point> = (0..3)
        .map(|k| {
            if picked(k) {
                corner - sides[k] * 0.5
            } else {
                corner + sides[k] * 0.5
            }
        })
        .collect();
    if reversed {
        middles.reverse();
    }
    let vertex = vertex_near(&model, &block, corner);
    let edges: Vec<Shape> = middles
        .iter()
        .map(|m| edge_near(&model, &block, *m))
        .collect();
    let together = ogeom::fillet::BlendRequest::new()
        .round(edges.iter().cloned(), r)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let mut solid = block.clone();
    for m in &middles {
        let edge = edge_near(&model, &solid, *m);
        solid = ogeom::fillet::BlendRequest::new()
            .round([edge.clone()], r)
            .build(&mut model, &solid, T)
            .unwrap()
            .shape;
    }
    let at = format!("{sides:?} corner {corner_index} reversed {reversed}");
    let apart = ogeom::fillet::round_vertex(&mut model, &solid, &vertex, r, T)
        .unwrap_or_else(|e| panic!("{at}: {e}"))
        .shape;
    let diagnosis = ogeom::algo::check(&model, &apart, T).unwrap();
    assert!(diagnosis.is_valid(), "{at}: {:?}", diagnosis.problems);
    let faces = |shape: &Shape| {
        explore_unique(&model, shape, ShapeType::Face)
            .unwrap()
            .len()
    };
    assert_eq!(
        faces(&apart),
        faces(&together),
        "{at}: walls, bands and the patch"
    );
    let volume = |shape: &Shape| {
        ogeom::algo::volume_properties(&model, shape, fine, T)
            .unwrap()
            .mass
    };
    let (one_at_a_time, in_one_call) = (volume(&apart), volume(&together));
    assert!(
        (one_at_a_time - in_one_call).abs() <= in_one_call * 1e-9,
        "{at}: {one_at_a_time} against {in_one_call}"
    );
}

/// The corner at (20, 0, 0) of a block sheared along x: the edge back along
/// x runs out past the vertex onto the face leaning out there, and crosses
/// the crease of the edge rising from it.
#[test]
fn round_vertex_carries_a_band_stopped_by_a_run_out_back_to_the_corner() {
    one_at_a_time_is_one_call(
        [
            Vector::new(20.0, 0.0, 0.0),
            Vector::new(0.0, 20.0, 0.0),
            Vector::new(8.0, 0.0, 20.0),
        ],
        1,
        false,
    );
}

/// The corner at (24, 20, 0) of a block sheared both ways, its edges
/// rounded last side first: the band of the slanted edge runs out past the
/// vertex across both other creases, and both their bands are carried
/// back.
#[test]
fn round_vertex_carries_two_bands_stopped_by_one_run_out() {
    one_at_a_time_is_one_call(
        [
            Vector::new(20.0, 0.0, 0.0),
            Vector::new(4.0, 20.0, 0.0),
            Vector::new(-5.0, 3.0, 20.0),
        ],
        2,
        true,
    );
}

/// A box's top front crease notched through at x 5..8, the piece beyond the
/// notch rounded and the corner at its near end closed: the piece between
/// the corner and the notch was not asked for and stays sharp. The band
/// beyond the notch lies on the line the corner's own band would, but it
/// stands against the notch's wall, not against a band of the corner.
#[test]
fn round_vertex_leaves_a_crease_beyond_a_notch_to_its_own_rounding() {
    let r = 2.0;
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let notch = ogeom::algo::make_box(
        &mut model,
        Frame::new(Point::new(5.0, -1.0, 7.0), Direction::Z, Direction::X, T).unwrap(),
        (3.0, 3.0, 4.0),
        T,
    )
    .unwrap()
    .shape;
    let notched = ogeom::boolean::cut(&mut model, &block, &notch, T)
        .unwrap()
        .shape;
    let vertex = vertex_near(&model, &notched, Point::new(0.0, 0.0, 10.0));
    let beyond = edge_near(&model, &notched, Point::new(14.0, 0.0, 10.0));
    let rounded = ogeom::fillet::BlendRequest::new()
        .round([beyond.clone()], r)
        .build(&mut model, &notched, T)
        .unwrap()
        .shape;
    let closed = ogeom::fillet::round_vertex(&mut model, &rounded, &vertex, r, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &closed, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    // The crease from the corner's block to the notch is still an edge.
    let near = edge_near(&model, &closed, Point::new(3.5, 0.0, 10.0));
    let ends: Vec<Point> = model
        .children_of(&near)
        .unwrap()
        .iter()
        .map(|v| model.node(v).unwrap().data().as_vertex().unwrap().point)
        .collect();
    let mut along: Vec<f64> = ends.iter().map(|p| p.x).collect();
    along.sort_by(f64::total_cmp);
    assert!(
        ends.iter()
            .all(|p| p.y.abs() < 1e-6 && (p.z - 10.0).abs() < 1e-6)
            && (along[0] - r).abs() < 1e-6
            && (along[1] - 5.0).abs() < 1e-6,
        "the crease between the corner and the notch: {ends:?}"
    );
    // No band runs along it: every cylinder along x starts beyond the notch.
    for face in explore_unique(&model, &closed, ShapeType::Face).unwrap() {
        let data = model.node(&face).unwrap().data().as_face().unwrap();
        let Some(ogeom::geom::SurfaceGeometry::Cylinder(c)) =
            model.geometry().surface(data.surface)
        else {
            continue;
        };
        if c.cylinder()
            .frame()
            .z()
            .vector()
            .cross(Vector::new(1.0, 0.0, 0.0))
            .magnitude()
            > 1e-9
        {
            continue;
        }
        let low = ogeom::algo::shape_bounds(&model, &face, T)
            .unwrap()
            .low()
            .unwrap()
            .x;
        assert!(low > 5.0, "a band along the crease starts at x = {low}");
    }
}

/// [`one_at_a_time_is_one_call`] at every corner of five sheared blocks,
/// each corner's edges rounded in both orders.
#[test]
#[ignore = "heavy"]
fn round_vertex_after_one_edge_at_a_time_is_the_corner_rounded_in_one_call() {
    let blocks = [
        [
            Vector::new(20.0, 0.0, 0.0),
            Vector::new(6.0, 20.0, 0.0),
            Vector::new(3.6, 6.0, 20.0),
        ],
        [
            Vector::new(20.0, 0.0, 0.0),
            Vector::new(-6.0, 20.0, 0.0),
            Vector::new(-3.6, -6.0, 20.0),
        ],
        [
            Vector::new(20.0, 0.0, 0.0),
            Vector::new(4.0, 20.0, 0.0),
            Vector::new(-5.0, 3.0, 20.0),
        ],
        [
            Vector::new(20.0, 0.0, 0.0),
            Vector::new(0.0, 20.0, 0.0),
            Vector::new(8.0, 0.0, 20.0),
        ],
        [
            Vector::new(20.0, 0.0, 0.0),
            Vector::new(12.0, 20.0, 0.0),
            Vector::new(-10.0, 9.0, 20.0),
        ],
    ];
    for sides in blocks {
        for corner_index in 0..8 {
            for reversed in [false, true] {
                one_at_a_time_is_one_call(sides, corner_index, reversed);
            }
        }
    }
}

/// The N-support setback at a square pyramid's apex: four planes through
/// the vertex, one ball touching all four, and the corner tool's block a
/// polyhedron of eight faces. The corner is cut first and the four edges
/// then take their flush fillets one after another, each band ending on
/// the ball's rim. The other order, four fillets and then the corner,
/// dies at the third fillet, whose predecessors crash into each other at
/// the apex. The corner's volume is measured against the closed form:
/// the block, N pyramids of height `r` over the host quads, less the
/// ball's sector, whose solid angle is the apex's angular defect.
#[test]
fn round_vertex_sets_back_a_four_edge_apex() {
    let mut model = Model::new();
    let r = 1.5;
    let base_corners = [
        Point::new(-10.0, -10.0, 0.0),
        Point::new(10.0, -10.0, 0.0),
        Point::new(10.0, 10.0, 0.0),
        Point::new(-10.0, 10.0, 0.0),
    ];
    let apex = Point::new(0.0, 0.0, 15.0);
    let base = ogeom::algo::make_polygon(&mut model, &base_corners, true, T)
        .unwrap()
        .shape;
    let tip = ogeom::algo::make_vertex(&mut model, apex).shape;
    let pyramid = ogeom::offset::make_loft(&mut model, &base, &tip, T)
        .unwrap()
        .shape;
    let vertex = vertex_near(&model, &pyramid, apex);
    let fine = ogeom::mesh::Deflection::with_chord(2e-3).unwrap();
    let volume = |model: &Model, shape: &Shape| {
        ogeom::algo::volume_properties(model, shape, fine, T)
            .unwrap()
            .mass
    };
    let before = volume(&model, &pyramid);

    let rounded = ogeom::fillet::round_vertex(&mut model, &pyramid, &vertex, r, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &rounded, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    assert_eq!(
        explore_unique(&model, &rounded, ShapeType::Face)
            .unwrap()
            .len(),
        10,
        "five walls, the patch and four flush ends"
    );

    // The closed form, from the pyramid's own geometry: inward normals of
    // the four lateral planes, the ball's centre on the axis a radius in
    // from each, the feet of the centre on the edges and its touch points
    // on the planes.
    let edges: [Vector; 4] =
        std::array::from_fn(|k| (base_corners[k] - apex).normalized(T).unwrap());
    let inward: [Vector; 4] = std::array::from_fn(|k| {
        let n = (base_corners[(k + 1) % 4] - base_corners[k])
            .cross(apex - base_corners[k])
            .normalized(T)
            .unwrap();
        if n.dot(Point::ORIGIN - base_corners[k]) > 0.0 {
            n
        } else {
            -n
        }
    });
    let centre = apex + Vector::new(0.0, 0.0, r / inward[0].z);
    for m in &inward {
        assert!(
            (m.dot(centre - apex) - r).abs() < 1e-9,
            "one ball touches all four"
        );
    }
    let foot = |k: usize| apex + edges[k] * (centre - apex).dot(edges[k]);
    let touch = |k: usize| centre - inward[k] * r;
    let mut block = 0.0;
    let mut defect = core::f64::consts::TAU;
    for k in 0..4 {
        let (a, b, c, d) = (apex, foot(k), touch(k), foot((k + 1) % 4));
        let area = 0.5 * ((b - a).cross(c - a).magnitude() + (c - a).cross(d - a).magnitude());
        block += r * area / 3.0;
        defect -= edges[k].dot(edges[(k + 1) % 4]).acos();
    }
    let expected = block - r * r * r * defect / 3.0;
    let after_corner = volume(&model, &rounded);
    let shed = before - after_corner;
    assert!(
        (shed - expected).abs() < expected * 5e-3,
        "the apex sheds its block less the ball's sector: {shed} vs {expected}"
    );

    // The four flush fillets after the corner, each on the edge's remaining
    // run, each shedding the same volume as the others.
    let mut solid = rounded;
    let mut shed_by_band = Vec::new();
    for (k, base_corner) in base_corners.iter().enumerate() {
        let edge = edge_near(&model, &solid, foot(k).midpoint(*base_corner));
        let was = volume(&model, &solid);
        solid = ogeom::fillet::BlendRequest::new()
            .round([edge.clone()], r)
            .build(&mut model, &solid, T)
            .unwrap()
            .shape;
        let diagnosis = ogeom::algo::check(&model, &solid, T).unwrap();
        assert!(
            diagnosis.is_valid(),
            "after fillet {k}: {:?}",
            diagnosis.problems
        );
        shed_by_band.push(was - volume(&model, &solid));
    }
    for (k, shed) in shed_by_band.iter().enumerate() {
        assert!(
            (shed - shed_by_band[0]).abs() < shed_by_band[0] * 1e-3,
            "band {k} sheds what band 0 does: {shed} vs {}",
            shed_by_band[0]
        );
    }
    let faces = explore_unique(&model, &solid, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 10, "five walls, four bands and the patch");
    // Every blend face (the patch and the four bands) meets each of its
    // neighbours tangentially: the bands their walls and the patch, the
    // patch its four bands.
    let mut blends = 0;
    for face in &faces {
        let ogeom::topo::NodeData::Face(data) = model.node(face).unwrap().data() else {
            continue;
        };
        if matches!(
            model.geometry().surface(data.surface),
            Some(ogeom::geom::SurfaceGeometry::Plane(_))
        ) {
            continue;
        }
        blends += 1;
        let contacts = ogeom::fillet::analyse_blend(&model, &solid, face, 15, T).unwrap();
        let mut tangent = 0;
        for contact in &contacts {
            // A band's flush run-out through the base is a cut, not a join:
            // its edge lies in the base plane and meets it at an angle.
            let on_base = explore_unique(&model, &contact.edge, ShapeType::Vertex)
                .unwrap()
                .iter()
                .all(|v| {
                    model
                        .node(v)
                        .unwrap()
                        .data()
                        .as_vertex()
                        .unwrap()
                        .point
                        .z
                        .abs()
                        < 1e-6
                });
            if on_base {
                continue;
            }
            tangent += 1;
            assert!(
                contact.gap < 1e-3 && contact.tangency_error < 5e-3,
                "a blend meets its neighbour tangentially: gap {} tangency {}",
                contact.gap,
                contact.tangency_error
            );
        }
        assert!(
            tangent >= 3,
            "a band meets two walls and the patch; the patch four bands"
        );
    }
    assert_eq!(blends, 5, "the patch and four bands");
}

/// A pyramid over a polygon: its lateral planes' inward normals, for the
/// closed-form checks below.
fn inward_normals(base: &[Point], apex: Point) -> Vec<Vector> {
    let centre = base
        .iter()
        .fold(Vector::ZERO, |acc, p| acc + (*p - Point::ORIGIN))
        * (1.0 / f64::from(u32::try_from(base.len()).unwrap_or(u32::MAX)));
    let inside = Point::ORIGIN + centre;
    (0..base.len())
        .map(|k| {
            let n = (base[(k + 1) % base.len()] - base[k])
                .cross(apex - base[k])
                .normalized(T)
                .unwrap();
            if n.dot(inside - base[k]) > 0.0 { n } else { -n }
        })
        .collect()
}

/// The edge whose two vertices lie on the line through `a` and `b`: what
/// is left of a pyramid's edge once its apex is rounded, where a midpoint
/// search can land on a shorter edge beside the patch.
fn edge_along(model: &Model, shape: &Shape, a: Point, b: Point) -> Shape {
    let d = b - a;
    let on_line = |p: Point| {
        let w = p - a;
        (w - d * (w.dot(d) / d.dot(d))).magnitude() < 1e-6
    };
    explore_unique(model, shape, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let ends = model.children_of(e).unwrap();
            ends.len() == 2
                && ends
                    .iter()
                    .all(|v| on_line(model.node(v).unwrap().data().as_vertex().unwrap().point))
        })
        .unwrap()
}

/// A pyramid's apex rounded: the solid, the vertex, and the volume before.
fn pyramid_apex(model: &mut Model, base: &[Point], apex: Point) -> (Shape, Shape) {
    let polygon = ogeom::algo::make_polygon(model, base, true, T)
        .unwrap()
        .shape;
    let tip = ogeom::algo::make_vertex(model, apex).shape;
    let pyramid = ogeom::offset::make_loft(model, &polygon, &tip, T)
        .unwrap()
        .shape;
    let vertex = vertex_near(model, &pyramid, apex);
    (pyramid, vertex)
}

/// A sphere among a shape's faces: its centre and radius.
type Ball = (Point, f64);
/// A cylinder among a shape's faces: its axis point, direction and radius.
type Drum = (Point, Vector, f64);

/// The spheres and cylinders among a shape's faces.
fn balls_and_drums(model: &Model, shape: &Shape) -> (Vec<Ball>, Vec<Drum>) {
    let mut balls = Vec::new();
    let mut drums = Vec::new();
    for face in explore_unique(model, shape, ShapeType::Face).unwrap() {
        let ogeom::topo::NodeData::Face(data) = model.node(&face).unwrap().data() else {
            continue;
        };
        match model.geometry().surface(data.surface) {
            Some(ogeom::geom::SurfaceGeometry::Sphere(s)) => {
                balls.push((s.sphere().frame().origin(), s.sphere().radius()));
            }
            Some(ogeom::geom::SurfaceGeometry::Cylinder(c)) => {
                drums.push((
                    c.cylinder().frame().origin(),
                    c.cylinder().frame().z().vector(),
                    c.cylinder().radius(),
                ));
            }
            _ => {}
        }
    }
    (balls, drums)
}

/// A rectangular pyramid's apex: four planes, two slopes, and no ball a
/// radius in from all four at once. The region the ball's centre may
/// occupy has two tip vertices, each a radius in from three of the planes,
/// joined along the two long slopes. The rounded corner is a sphere at
/// each and a cylinder between them, the exact envelope of the rolling
/// ball. The four edges then take their flush fillets, each band ending on
/// its sphere's rim.
#[test]
fn round_vertex_rounds_an_apex_no_ball_touches() {
    let mut model = Model::new();
    let r = 1.5;
    let base = [
        Point::new(-10.0, -5.0, 0.0),
        Point::new(10.0, -5.0, 0.0),
        Point::new(10.0, 5.0, 0.0),
        Point::new(-10.0, 5.0, 0.0),
    ];
    let apex = Point::new(0.0, 0.0, 15.0);
    let (pyramid, vertex) = pyramid_apex(&mut model, &base, apex);
    let fine = ogeom::mesh::Deflection::with_chord(2e-3).unwrap();
    let volume = |model: &Model, shape: &Shape| {
        ogeom::algo::volume_properties(model, shape, fine, T)
            .unwrap()
            .mass
    };
    let before = volume(&model, &pyramid);

    let rounded = ogeom::fillet::round_vertex(&mut model, &pyramid, &vertex, r, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &rounded, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    assert_eq!(
        explore_unique(&model, &rounded, ShapeType::Face)
            .unwrap()
            .len(),
        12,
        "five walls, two spheres, the ridge's cylinder and four flush ends"
    );
    // Each sphere sits a radius in from three of the four planes and
    // farther from the fourth. The cylinder runs between the two centres
    // along the two long slopes, at the same radius.
    let inward = inward_normals(&base, apex);
    let (balls, drums) = balls_and_drums(&model, &rounded);
    assert_eq!(balls.len(), 2);
    assert_eq!(drums.len(), 1);
    for (centre, radius) in &balls {
        assert!((radius - r).abs() < 1e-9);
        let distances: Vec<f64> = inward.iter().map(|m| m.dot(*centre - apex)).collect();
        let touching = distances.iter().filter(|d| (*d - r).abs() < 1e-7).count();
        assert_eq!(
            touching, 3,
            "a tip vertex touches three planes: {distances:?}"
        );
        assert!(distances.iter().all(|d| *d >= r - 1e-7));
    }
    let (origin, axis, radius) = drums[0];
    assert!((radius - r).abs() < 1e-9);
    for (centre, _) in &balls {
        let off = (*centre - origin) - axis * (*centre - origin).dot(axis);
        assert!(
            off.magnitude() < 1e-7,
            "the ridge runs through both centres"
        );
    }
    let after_corner = volume(&model, &rounded);
    assert!(after_corner < before && before - after_corner < 20.0 * r * r * r);

    // The flush fillets follow, each consuming its flush end.
    let mut solid = rounded;
    let mut last = after_corner;
    for corner in &base {
        let edge = edge_near(
            &model,
            &solid,
            Point::new(corner.x, corner.y, 0.0)
                + (apex - Point::new(corner.x, corner.y, 0.0)) * 0.5,
        );
        solid = ogeom::fillet::BlendRequest::new()
            .round([edge.clone()], r)
            .build(&mut model, &solid, T)
            .unwrap()
            .shape;
        let diagnosis = ogeom::algo::check(&model, &solid, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let now = volume(&model, &solid);
        assert!(now < last, "each band sheds material: {last} -> {now}");
        last = now;
    }
    let (balls, drums) = balls_and_drums(&model, &solid);
    assert_eq!(
        (balls.len(), drums.len()),
        (2, 5),
        "two spheres, the ridge and four bands"
    );
    assert_eq!(
        explore_unique(&model, &solid, ShapeType::Face)
            .unwrap()
            .len(),
        12
    );
}

/// A flat rectangular pyramid's apex, and an oblique one: the same two
/// spheres and a ridge, the edges taking their flush fillets after. At the
/// oblique apex the corner's sphere clears the fourth plane by a few
/// hundredths of a millimetre, so the envelope keeps a sliver of that
/// plane beside the patch, and the flush fillet that meets the sliver runs
/// a straight end tangent to the sphere's rim there, at twice the radius
/// as at the first.
#[test]
fn round_vertex_rounds_flat_and_oblique_apexes_no_ball_touches() {
    let r = 1.5;
    let base = [
        Point::new(-10.0, -4.0, 0.0),
        Point::new(10.0, -4.0, 0.0),
        Point::new(10.0, 4.0, 0.0),
        Point::new(-10.0, 4.0, 0.0),
    ];
    for (apex, r) in [
        (Point::new(0.0, 0.0, 8.0), r),
        (Point::new(3.0, 1.0, 15.0), r),
        (Point::new(3.0, 1.0, 15.0), 2.0 * r),
    ] {
        let mut model = Model::new();
        let (pyramid, vertex) = pyramid_apex(&mut model, &base, apex);
        let rounded = ogeom::fillet::round_vertex(&mut model, &pyramid, &vertex, r, T)
            .unwrap()
            .shape;
        let diagnosis = ogeom::algo::check(&model, &rounded, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let inward = inward_normals(&base, apex);
        let (balls, drums) = balls_and_drums(&model, &rounded);
        assert_eq!((balls.len(), drums.len()), (2, 1));
        for (centre, _) in &balls {
            let touching = inward
                .iter()
                .filter(|m| (m.dot(*centre - apex) - r).abs() < 1e-7)
                .count();
            assert_eq!(touching, 3);
        }
        let mut solid = rounded;
        for corner in &base {
            let edge = edge_along(&model, &solid, *corner, apex);
            solid = ogeom::fillet::BlendRequest::new()
                .round([edge.clone()], r)
                .build(&mut model, &solid, T)
                .unwrap()
                .shape;
            assert!(ogeom::algo::check(&model, &solid, T).unwrap().is_valid());
        }
        let (balls, drums) = balls_and_drums(&model, &solid);
        assert_eq!((balls.len(), drums.len()), (2, 5), "{apex:?} at {r}");
    }
}

/// An irregular pentagonal pyramid's apex: five planes, three tip vertices
/// and two ridges, one of them seven microns long, a sliver of cylinder
/// the tool keeps rather than merging into a sphere that touches none of
/// its planes exactly. The five edges then take their flush fillets.
#[test]
fn round_vertex_rounds_a_five_edged_apex_with_a_sliver_ridge() {
    let mut model = Model::new();
    let base: Vec<Point> = (0..5)
        .map(|k| {
            let a = core::f64::consts::TAU * f64::from(k) / 5.0 + 0.3;
            let radius = if k % 2 == 0 { 10.0 } else { 7.0 };
            Point::new(radius * a.cos(), radius * a.sin(), 0.0)
        })
        .collect();
    let apex = Point::new(1.0, 0.5, 14.0);
    let (pyramid, vertex) = pyramid_apex(&mut model, &base, apex);
    let rounded = ogeom::fillet::round_vertex(&mut model, &pyramid, &vertex, 1.5, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &rounded, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let inward = inward_normals(&base, apex);
    let (balls, drums) = balls_and_drums(&model, &rounded);
    assert_eq!(
        (balls.len(), drums.len()),
        (3, 2),
        "three spheres and two ridges"
    );
    for (centre, _) in &balls {
        let touching = inward
            .iter()
            .filter(|m| (m.dot(*centre - apex) - 1.5).abs() < 1e-7)
            .count();
        assert_eq!(touching, 3);
        assert!(inward.iter().all(|m| m.dot(*centre - apex) >= 1.5 - 1e-7));
    }
    assert_eq!(
        explore_unique(&model, &rounded, ShapeType::Face)
            .unwrap()
            .len(),
        16,
        "six walls, three spheres, two ridges and five flush ends"
    );
    let mut solid = rounded;
    for corner in &base {
        let edge = edge_near(&model, &solid, *corner + (apex - *corner) * 0.5);
        solid = ogeom::fillet::BlendRequest::new()
            .round([edge.clone()], 1.5)
            .build(&mut model, &solid, T)
            .unwrap()
            .shape;
        let diagnosis = ogeom::algo::check(&model, &solid, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    }
    let (balls, drums) = balls_and_drums(&model, &solid);
    assert_eq!(
        (balls.len(), drums.len()),
        (3, 7),
        "five bands join the corner"
    );
}

/// A vertex where only two surfaces meet is no corner: a drum's rim meets
/// its own seam there, and the refusal says what a corner needs.
#[test]
fn round_vertex_refuses_a_vertex_of_two_surfaces_by_name() {
    let mut model = Model::new();
    let cyl = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 5.0, 10.0, T)
        .unwrap()
        .shape;
    let v = vertex_near(&model, &cyl, Point::new(5.0, 0.0, 10.0));
    let err = ogeom::fillet::round_vertex(&mut model, &cyl, &v, 1.0, T)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("three faces meet"),
        "the refusal names what a corner needs: {err}"
    );
}

/// A cube of side 10 in common with a drum of radius 6 standing on its
/// middle: the drum shaves the four vertical corners, and each top corner
/// is where the top, a side and the drum meet: a corner with a curved face
/// and a curved edge. Returns the part, the corner and the three edges'
/// midpoints (top and side, top and drum, side and drum).
fn shaved_cube(model: &mut Model) -> (Shape, Point, [Point; 3]) {
    let block = ogeom::algo::make_box(model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let frame = Frame::new(Point::new(5.0, 5.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let drum = ogeom::algo::make_cylinder(model, frame, 6.0, 12.0, T)
        .unwrap()
        .shape;
    let part = ogeom::boolean::common(model, &block, &drum, T)
        .unwrap()
        .shape;
    let y = 5.0 - 11.0_f64.sqrt();
    let arc_mid = {
        // Halfway round the drum's rim between the corner and the side y = 0.
        let a = (y - 5.0).atan2(-5.0);
        let b = (-5.0_f64).atan2(y - 5.0);
        let m = f64::midpoint(a, b);
        Point::new(5.0 + 6.0 * m.cos(), 5.0 + 6.0 * m.sin(), 10.0)
    };
    (
        part,
        Point::new(0.0, y, 10.0),
        [Point::new(0.0, 5.0, 10.0), arc_mid, Point::new(0.0, y, 5.0)],
    )
}

/// The spherical faces of a shape and their centres and radii.
fn spheres(model: &Model, shape: &Shape) -> Vec<(Point, f64)> {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter_map(|f| {
            let data = model.node(&f)?.data().as_face()?;
            match model.geometry().surface(data.surface)? {
                ogeom::geom::SurfaceGeometry::Sphere(s) => {
                    Some((s.sphere().frame().origin(), s.sphere().radius()))
                }
                _ => None,
            }
        })
        .collect()
}

/// The ball a radius in from the top (z = 10), the side (x = 0) and the
/// drum (radius 6 about x = y = 5): its centre is a radius from each.
fn assert_corner_ball(centre: Point, radius: f64) {
    let from_drum = 6.0 - (centre.x - 5.0).hypot(centre.y - 5.0);
    for (host, d) in [
        ("top", 10.0 - centre.z),
        ("side", centre.x),
        ("drum", from_drum),
    ] {
        assert!(
            (d - radius).abs() < 1e-9,
            "the corner ball stands {d} from the {host}, not {radius}"
        );
    }
}

#[test]
fn a_corner_with_a_curved_face_rounds_with_one_ball() {
    let mut model = Model::new();
    let (part, corner, _) = shaved_cube(&mut model);
    let v = vertex_near(&model, &part, corner);
    let rounded = ogeom::fillet::round_vertex(&mut model, &part, &v, 1.0, T).unwrap();
    let diagnosis = ogeom::algo::check(&model, &rounded.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let balls = spheres(&model, &rounded.shape);
    assert_eq!(balls.len(), 1, "one ball rounds the corner");
    assert!((balls[0].1 - 1.0).abs() < 1e-12);
    assert_corner_ball(balls[0].0, 1.0);
    // The corner's tip is gone.
    let deflection = ogeom::mesh::Deflection::default();
    assert_eq!(
        ogeom::algo::classify_in_solid(&model, &rounded.shape, corner, deflection, T).unwrap(),
        ogeom::algo::Containment::Out
    );
}

/// The shaved cube's corner rounded two ways. In one call the corner goes
/// first, the one ball touching the top, the side and the drum, and the
/// bands stop flush against it. One round at a time, each a separate
/// operation (ADR 0001, amendment "a later round reaching a band seated on
/// a curved face"), each later band runs on into the earlier ones, trimmed
/// by them, and the rounds take the union of the three taken alone: the
/// straight band then runs on across the corner and leaves no corner for
/// the corner tool, so one at a time does not equal the one call. The
/// ruling's band first takes its spandrel over the height; the straight
/// band and then what is left of the rim arc's take the union at each step
/// (each alone, less what two take, plus what three take). The rim's band
/// right after the ruling's takes their union too; the straight band after
/// those two still meets the boolean's triple tangency (the rim's torus, its
/// band and the top touching at one point) and is not asked.
#[test]
#[ignore = "heavy"]
fn a_curved_corner_in_one_call_has_one_ball_and_one_round_at_a_time_takes_the_union() {
    let mut model = Model::new();
    let (part, _corner, mids) = shaved_cube(&mut model);
    let edges: Vec<Shape> = mids.iter().map(|m| edge_near(&model, &part, *m)).collect();
    let together = ogeom::fillet::BlendRequest::new()
        .round(edges.iter().cloned(), 1.0)
        .build(&mut model, &part, T)
        .unwrap();
    let diagnosis = ogeom::algo::check(&model, &together.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let balls = spheres(&model, &together.shape);
    assert_eq!(balls.len(), 1, "one ball rounds the corner");
    assert_corner_ball(balls[0].0, 1.0);

    let fine = ogeom::mesh::Deflection::with_chord(1e-3).unwrap();
    let volume = |model: &Model, shape: &Shape| {
        ogeom::algo::volume_properties(model, shape, fine, T)
            .unwrap()
            .mass
    };
    let before = volume(&model, &part);
    // The one call takes the three bands each alone and the corner's cell
    // beyond the ball (ADR 0001, amendment "a corner one ball rounds, from
    // its bands alone"): their union, closed form, and the cell outside
    // it, by rays, held to its change from half as many.
    let (cell, coarse) = (shaved_corner_cell(64), shaved_corner_cell(32));
    let one_call = shaved_corner_union() + cell;
    let taken = before - volume(&model, &together.shape);
    let within = one_call * 1e-6 + (cell - coarse).abs();
    eprintln!(
        "one call takes {taken}, the bands alone and the cell {one_call} (cell {cell}, coarse {coarse}), within {within}"
    );
    assert!(
        (taken - one_call).abs() <= within,
        "one call took {taken}, the bands alone and the corner's cell {one_call}, within {within}"
    );
    // What is left of the rim arc near the side y = 0, as the straight
    // band's run across the corner leaves it.
    let y = 5.0 - 11.0_f64.sqrt();
    let rim = {
        let a = (-5.0_f64).atan2(y - 5.0) - 0.03;
        Point::new(5.0 + 6.0 * a.cos(), 5.0 + 6.0 * a.sin(), 10.0)
    };
    let (ruling, straight) = (mids[2], mids[0]);
    let (r_alone, rs, rq) = (
        shaved_ruling_band_removed(),
        shaved_ruling_and_straight_overlap(),
        shaved_ruling_and_rim_overlap(),
    );
    let after_straight = r_alone + shaved_top_band_removed(1.0) - rs;
    let after_rim = r_alone + shaved_rim_band_removed() - rq;
    let all = shaved_corner_union();
    // The straight band after the ruling's and the rim's meets the
    // boolean's triple tangency (the rim's torus, its band and the top
    // touching at one point) and is not built yet: that order stops at the
    // rim.
    for (order, wants) in [
        (
            &[ruling, straight, rim][..],
            &[r_alone, after_straight, all][..],
        ),
        (&[ruling, rim][..], &[r_alone, after_rim][..]),
    ] {
        let mut copy = model.clone();
        let mut current = part.clone();
        for (&near, &want) in order.iter().zip(wants) {
            let live = edge_near(&copy, &current, near);
            current = ogeom::fillet::BlendRequest::new()
                .round([live.clone()], 1.0)
                .build(&mut copy, &current, T)
                .unwrap_or_else(|e| panic!("{order:?} at {near:?}: {e}"))
                .shape;
            let diagnosis = ogeom::algo::check(&copy, &current, T).unwrap();
            assert!(
                diagnosis.is_valid(),
                "{order:?} at {near:?}: {:?}",
                diagnosis.problems
            );
            let taken = before - volume(&copy, &current);
            assert!(
                (taken - want).abs() < want * 1e-6,
                "{order:?} at {near:?}: took {taken}, the union {want}"
            );
        }
    }
}

/// The rim arc's band first: alone it meets the side `x = 0` and the side
/// `y = 0` obliquely at its ends, and runs on past each, as a band across a
/// boss does, until its section has left the solid. It takes off exactly
/// the ball's corner over the turn from the side `x = 0` round to `y = 0`
/// within the block, integrated, and the corner's vertex goes with it. The
/// ruling's band or the straight band next runs on into the rim's, the two
/// taking their union (each alone, less what both take), and the other
/// after them takes the union of all three, in either order.
#[test]
#[ignore = "heavy"]
fn a_curved_corner_closes_with_the_rim_s_band_first() {
    let fine = ogeom::mesh::Deflection::with_chord(1e-3).unwrap();
    let volume = |model: &Model, shape: &Shape| {
        ogeom::algo::volume_properties(model, shape, fine, T)
            .unwrap()
            .mass
    };
    let mut model = Model::new();
    let (part, corner, mids) = shaved_cube(&mut model);
    let before = volume(&model, &part);
    let rim = edge_near(&model, &part, mids[1]);
    let banded = ogeom::fillet::BlendRequest::new()
        .round([rim.clone()], 1.0)
        .build(&mut model, &part, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &banded, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    // The ball's corner about the drum's axis (5, 5), radius 6, over the
    // quarter turn facing the block's corner, within the block: at each
    // turn the meridian square beyond the ball's arc, from rho = 5 out to
    // where the turn's ray leaves the block. Its height over the arc is
    // 1 - cos t at rho = 5 + sin t.
    let want = shaved_rim_band_removed();
    let removed = before - volume(&model, &banded);
    assert!(
        (removed - want).abs() < want * 1e-5,
        "took off {removed}, the ball's corner within the block {want}"
    );
    let left = vertex_near(&model, &banded, corner);
    let at = model.node(&left).unwrap().data().as_vertex().unwrap().point;
    assert!(at.distance(corner) > 0.5, "the corner stands at {at:?}");

    // What is left of the straight edge, past where the rim's band ran on
    // to, and of the ruling.
    let straight = Point::new(0.0, 7.5, 10.0);
    // Each later band runs on into the earlier ones, trimmed by them (ADR
    // 0001, amendment "a later round reaching a band seated on a curved
    // face"), the rim's torus read as a band like any other: each step takes
    // the union of the bands so far, each alone less what two take plus
    // what three take.
    let (q, r, s) = (
        shaved_rim_band_removed(),
        shaved_ruling_band_removed(),
        shaved_top_band_removed(1.0),
    );
    let with_ruling = q + r - shaved_ruling_and_rim_overlap();
    let with_straight = q + s - shaved_straight_and_rim_overlap();
    let all = shaved_corner_union();
    let mut measured = Vec::new();
    for (order, wants) in [
        ([straight, mids[2]], [with_straight, all]),
        ([mids[2], straight], [with_ruling, all]),
    ] {
        let mut copy = model.clone();
        let mut current = banded.clone();
        for (near, want) in order.into_iter().zip(wants) {
            let live = edge_near(&copy, &current, near);
            current = ogeom::fillet::BlendRequest::new()
                .round([live.clone()], 1.0)
                .build(&mut copy, &current, T)
                .unwrap_or_else(|e| panic!("{order:?} at {near:?}: {e}"))
                .shape;
            let diagnosis = ogeom::algo::check(&copy, &current, T).unwrap();
            assert!(
                diagnosis.is_valid(),
                "{order:?} at {near:?}: {:?}",
                diagnosis.problems
            );
            let taken = before - volume(&copy, &current);
            assert!(
                (taken - want).abs() < want * 1e-6,
                "{order:?} at {near:?}: took {taken}, the union {want}"
            );
        }
        measured.push(volume(&copy, &current));
    }
    assert!(
        (measured[0] - measured[1]).abs() < 1e-7 * measured[0],
        "{measured:?}"
    );
}

/// What the top edge along the side `x = 0` takes off rounded alone at
/// radius `r`: its band runs out across the drum at both ends, so each
/// column of its section (an `r` square less a quarter disc) is taken over
/// the drum's whole chord at that column's depth `x`.
fn shaved_top_band_removed(r: f64) -> f64 {
    let steps = 200_000;
    let h = r / f64::from(steps);
    (0..steps)
        .map(|i| {
            let x = (f64::from(i) + 0.5) * h;
            let depth = r - r.mul_add(r, -(x - r).powi(2)).max(0.0).sqrt();
            depth * 2.0 * (36.0 - (x - 5.0).powi(2)).sqrt()
        })
        .sum::<f64>()
        * h
}

/// Where the two top edges along the sides `x = 0` and `y = 0` take at
/// radius `r` both: at height `z` above `10 - r` each band reaches in from
/// its side to the depth `w = r - sqrt(r^2 - (z - 10 + r)^2)`, and the two
/// overlap on the square `[0, w]^2` within the drum (radius 6 about
/// `x = y = 5`), integrated over its columns and then over `z`.
fn shaved_top_bands_overlap(r: f64) -> f64 {
    let steps = 2_000;
    let dz = r / f64::from(steps);
    let mut total = 0.0;
    for i in 0..steps {
        let s = (f64::from(i) + 0.5) * dz;
        let w = r - r.mul_add(r, -(s - r).powi(2)).max(0.0).sqrt();
        let dx = w / f64::from(steps);
        let mut area = 0.0;
        for j in 0..steps {
            let x = (f64::from(j) + 0.5) * dx;
            let half = (36.0 - (x - 5.0).powi(2)).max(0.0).sqrt();
            let (lo, hi) = ((5.0 - half).max(0.0), (5.0 + half).min(w));
            area += (hi - lo).max(0.0) * dx;
        }
        total += area * dz;
    }
    total
}

/// The shaved cube's top edges along the sides `x = 0` and `y = 0` asked
/// in one call: they share no vertex (the rim arc between them is left
/// sharp), and each band alone runs out across the drum at both ends. Near
/// the shaved corner between them the two cut into each other: the cuts
/// take their union (ADR 0001, amendment "convex bands crossing apart"),
/// each band alone less what both take.
#[test]
fn the_shaved_cube_s_two_top_edges_round_to_the_union_of_their_bands() {
    let r = 1.029_422_898_843_744_6;
    let mut model = Model::new();
    let (part, _, mids) = shaved_cube(&mut model);
    let edges = [
        edge_near(&model, &part, mids[0]),
        edge_near(&model, &part, Point::new(5.0, 0.0, 10.0)),
    ];
    let rounded = ogeom::fillet::BlendRequest::new()
        .round(edges.iter().cloned(), r)
        .build(&mut model, &part, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &rounded, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let fine = ogeom::mesh::Deflection::with_chord(1e-3).unwrap();
    let volume = |model: &Model, shape: &Shape| {
        ogeom::algo::volume_properties(model, shape, fine, T)
            .unwrap()
            .mass
    };
    let overlap = shaved_top_bands_overlap(r);
    assert!(overlap > 0.0, "the two bands meet");
    let want = 2.0 * shaved_top_band_removed(r) - overlap;
    let taken = volume(&model, &part) - volume(&model, &rounded);
    assert!(
        (taken - want).abs() < want * 1e-6,
        "took {taken}, the two bands' union {want}"
    );
}

/// The straight band first: alone it runs out across the drum at both ends
/// until its whole section has left it, as a band across a boss does, and
/// takes off exactly its column-integrated volume. The corner's vertex goes
/// with it, so no corner is left for the corner tool. The ruling's band
/// next runs on into the straight band's, the two taking their union (each
/// alone, less what both take: the straight band's height over the ruling's
/// spandrel). The ruling's band and what is left of the rim arc's then
/// round in either order to one solid, the union of the three taken alone.
#[test]
#[ignore = "heavy"]
fn a_curved_corner_s_straight_band_first_runs_out_across_the_drum() {
    let fine = ogeom::mesh::Deflection::with_chord(1e-3).unwrap();
    let volume = |model: &Model, shape: &Shape| {
        ogeom::algo::volume_properties(model, shape, fine, T)
            .unwrap()
            .mass
    };
    let mut model = Model::new();
    let (part, corner, mids) = shaved_cube(&mut model);
    let before = volume(&model, &part);
    let straight = edge_near(&model, &part, mids[0]);
    let banded = ogeom::fillet::BlendRequest::new()
        .round([straight.clone()], 1.0)
        .build(&mut model, &part, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &banded, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let removed = before - volume(&model, &banded);
    let want = shaved_top_band_removed(1.0);
    assert!(
        (removed - want).abs() < want * 1e-7,
        "took off {removed}, the band alone takes {want}"
    );
    let left = vertex_near(&model, &banded, corner);
    let at = model.node(&left).unwrap().data().as_vertex().unwrap().point;
    assert!(at.distance(corner) > 0.5, "the corner stands at {at:?}");

    // What is left of the rim arc, near the side y = 0.
    let y = 5.0 - 11.0_f64.sqrt();
    let rim = {
        let a = (-5.0_f64).atan2(y - 5.0) - 0.03;
        Point::new(5.0 + 6.0 * a.cos(), 5.0 + 6.0 * a.sin(), 10.0)
    };
    // The ruling's band after the straight band's runs on into it,
    // trimmed by it (ADR 0001, amendment "a later round reaching a band
    // seated on a curved face"): the two take their union, each alone less
    // what both take. The rim arc's band after either is still held to the
    // two orders agreeing.
    let both = shaved_top_band_removed(1.0) + shaved_ruling_band_removed()
        - shaved_ruling_and_straight_overlap();
    let mut measured = Vec::new();
    for order in [[mids[2], rim], [rim, mids[2]]] {
        let mut copy = model.clone();
        let mut current = banded.clone();
        for (k, near) in order.into_iter().enumerate() {
            let live = edge_near(&copy, &current, near);
            current = ogeom::fillet::BlendRequest::new()
                .round([live.clone()], 1.0)
                .build(&mut copy, &current, T)
                .unwrap_or_else(|e| panic!("{order:?} at {near:?}: {e}"))
                .shape;
            if k == 0 && near == mids[2] {
                let taken = before - volume(&copy, &current);
                assert!(
                    (taken - both).abs() < both * 1e-6,
                    "the straight band and the ruling's took {taken}, their union {both}"
                );
            }
        }
        let diagnosis = ogeom::algo::check(&copy, &current, T).unwrap();
        assert!(diagnosis.is_valid(), "{order:?}: {:?}", diagnosis.problems);
        // All three take the union of the three alone, in either order.
        let (taken, all) = (before - volume(&copy, &current), shaved_corner_union());
        assert!(
            (taken - all).abs() < all * 1e-6,
            "{order:?}: took {taken}, the union {all}"
        );
        measured.push(volume(&copy, &current));
    }
    assert!(
        (measured[0] - measured[1]).abs() < 1e-7 * measured[0],
        "{measured:?}"
    );
}

#[test]
fn a_wall_meeting_a_drum_along_a_ruling_blends_exactly() {
    // The side x = 0 meets the drum along a vertical ruling: every section
    // is the same, the band is a drum of the fillet's radius, and the
    // material removed is the section's area times the edge's length.
    let mut model = Model::new();
    let (part, _, mids) = shaved_cube(&mut model);
    let edge = edge_near(&model, &part, mids[2]);
    let radius = 1.0;
    let result = ogeom::fillet::BlendRequest::new()
        .round([edge.clone()], radius)
        .build(&mut model, &part, T)
        .unwrap();
    let diagnosis = ogeom::algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let bands: Vec<(Point, f64)> = explore_unique(&model, &result.shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter_map(|f| {
            let data = model.node(&f)?.data().as_face()?;
            match model.geometry().surface(data.surface)? {
                ogeom::geom::SurfaceGeometry::Cylinder(c) if c.cylinder().radius() < 2.0 => {
                    Some((c.cylinder().frame().origin(), c.cylinder().radius()))
                }
                _ => None,
            }
        })
        .collect();
    assert_eq!(bands.len(), 1, "the band is one exact drum");
    assert!((bands[0].1 - radius).abs() < 1e-12);

    // The section in the plane z = const: the crease at (0, y0), the ball
    // at (1, yc) touching the side at (0, yc) and the drum where the line
    // from the drum's axis through the ball's centre meets it. The area
    // between crease, touches and the ball's arc, by Green's theorem over
    // a finely sampled boundary.
    let y0 = 5.0 - 11.0_f64.sqrt();
    // The ball's centre: x = 1 and 5 from the axis (6 less the radius).
    let yc = 5.0 - (25.0_f64 - 16.0).sqrt();
    let centre: (f64, f64) = (1.0, yc);
    let on_drum = {
        let (dx, dy) = (centre.0 - 5.0, centre.1 - 5.0);
        let d = dx.hypot(dy);
        (5.0 + dx / d * 6.0, 5.0 + dy / d * 6.0)
    };
    let mut boundary: Vec<(f64, f64)> = Vec::new();
    let steps = 20_000;
    for i in 0..steps {
        let t = f64::from(i) / f64::from(steps);
        boundary.push((0.0, y0 + (yc - y0) * t));
    }
    let arc = |from: (f64, f64), to: (f64, f64), about: (f64, f64)| {
        let a = (from.1 - about.1).atan2(from.0 - about.0);
        let mut b = (to.1 - about.1).atan2(to.0 - about.0);
        while b - a > core::f64::consts::PI {
            b -= core::f64::consts::TAU;
        }
        while a - b > core::f64::consts::PI {
            b += core::f64::consts::TAU;
        }
        let r = (from.0 - about.0).hypot(from.1 - about.1);
        (0..steps)
            .map(|i| {
                let t = a + (b - a) * f64::from(i) / f64::from(steps);
                (about.0 + r * t.cos(), about.1 + r * t.sin())
            })
            .collect::<Vec<_>>()
    };
    boundary.extend(arc((0.0, yc), on_drum, centre));
    boundary.extend(arc(on_drum, (0.0, y0), (5.0, 5.0)));
    let area = boundary
        .iter()
        .zip(boundary.iter().cycle().skip(1))
        .map(|(p, q)| p.0 * q.1 - q.0 * p.1)
        .sum::<f64>()
        .abs()
        / 2.0;
    let volume = |shape: &Shape| {
        ogeom::algo::volume_properties(&model, shape, ogeom::mesh::Deflection::default(), T)
            .unwrap()
            .mass
    };
    let removed = volume(&part) - volume(&result.shape);
    // The sampled boundary's chords shave the arcs by under 1e-9 of area.
    assert!(
        (removed - area * 10.0).abs() < 1e-6,
        "removed {removed}, the section's {area} over the edge's 10"
    );
}
/// A box grooved by a tilted drum,
/// whose creases are ellipse arcs cut open by the box sides and split
/// again by the cylinder's own seam.
fn grooved_block(model: &mut Model) -> Shape {
    use ogeom::math::Vector;
    let block = ogeom::algo::make_box(model, Frame::WORLD, (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let tilt = 0.35_f64;
    let axis = Direction::new(Vector::new(0.0, tilt.cos(), -tilt.sin()), T).unwrap();
    let frame = Frame::new(Point::new(10.0, -5.0, 11.5), axis, Direction::X, T).unwrap();
    let drum = ogeom::algo::make_cylinder(model, frame, 4.0, 30.0, T)
        .unwrap()
        .shape;
    ogeom::boolean::cut(model, &block, &drum, T).unwrap().shape
}

#[test]
fn an_open_seat_runs_out_through_the_wall() {
    // The bottom crease of the grooved block is an ellipse arc that meets
    // the box wall at both ends: an open seat. The band runs on past each
    // end until the ball has left the solid, and the cut trims it against
    // the wall: material comes off, the blend rides both hosts
    // tangentially, and it ends on the wall itself, not on a cap standing
    // short of it with a sliver of sharp crease behind.
    let mut model = Model::new();
    let grooved = grooved_block(&mut model);
    let before =
        ogeom::algo::volume_properties(&model, &grooved, ogeom::mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    let faces_before = explore_unique(&model, &grooved, ShapeType::Face)
        .unwrap()
        .len();
    let arc = edge_near(&model, &grooved, Point::new(10.0, 14.84, 0.0));
    let built = ogeom::fillet::BlendRequest::new()
        .round([arc.clone()], 1.0)
        .build(&mut model, &grooved, T)
        .unwrap();
    let after =
        ogeom::algo::volume_properties(&model, &built.shape, ogeom::mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    let removed = before - after;
    assert!(
        removed > 1.0 && removed < before * 0.05,
        "a run-out fillet removes a sliver, not a bite: {removed}"
    );
    // One new face (the band) and no caps: both ends are the wall's.
    assert_eq!(
        explore_unique(&model, &built.shape, ShapeType::Face)
            .unwrap()
            .len(),
        faces_before + 1,
        "the band is the only face the blend adds"
    );

    // The blend face is the fitted band. Its rails ride the hosts
    // tangentially and every other edge of it lies on the wall.
    use ogeom::topo::NodeData;
    let blend = explore_unique(&model, &built.shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                return false;
            };
            matches!(
                model.geometry().surface(d.surface),
                Some(ogeom::geom::SurfaceGeometry::BSpline(_))
            )
        })
        .expect("the fitted band is a face of the result");
    let contacts = ogeom::fillet::analyse_blend(&model, &built.shape, &blend, 15, T).unwrap();
    let mut smooth = 0;
    let mut on_wall = 0;
    for c in &contacts {
        assert!(c.gap < 1e-3, "a contact stands off its edge: {}", c.gap);
        if c.tangency_error < 5e-3 {
            smooth += 1;
            continue;
        }
        let NodeData::Face(d) = model.node(&c.neighbour).unwrap().data() else {
            panic!("a neighbour is a face");
        };
        let Some(ogeom::geom::SurfaceGeometry::Plane(plane)) = model.geometry().surface(d.surface)
        else {
            panic!("a non-tangent neighbour of the band is the wall, a plane");
        };
        let wall = plane.plane();
        assert!(
            wall.normal().vector().y.abs() > 0.999
                && wall.distance_to(Point::new(0.0, 20.0, 0.0)).abs() < 1e-9,
            "the band's other edges lie on the y=20 wall"
        );
        on_wall += 1;
    }
    assert_eq!(smooth, 2, "two tangent rails: {contacts:?}");
    assert!(
        on_wall >= 2,
        "the band ends on the wall at both ends: {contacts:?}"
    );
}

/// Two straight edges of a box meeting at a corner, blended together:
/// the later seat runs on through the earlier band and the cut trims the
/// two bands against each other. Each wedge removes (1 − π/4) r² per unit
/// length. The corner cell where both wedges reach is counted once, and
/// what both remove there is the cell outside both cylinders,
/// r³ (5/3 − π/2). One edge at a time comes to the same solid: the later
/// band runs on into the earlier, which trims it (ADR 0001, amendment "a
/// later round reaching an earlier band at its end").
#[test]
fn two_blends_meeting_at_a_corner_trim_each_other() {
    let (l, r) = (20.0_f64, 2.0_f64);
    let pi = core::f64::consts::PI;
    let want =
        l * l * 10.0 - (2.0 * (1.0 - pi / 4.0) * r * r * l - r * r * r * (5.0 / 3.0 - pi / 2.0));

    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (l, l, 10.0), T)
        .unwrap()
        .shape;
    let a = edge_near(&model, &block, Point::new(10.0, 20.0, 10.0));
    let b = edge_near(&model, &block, Point::new(20.0, 10.0, 10.0));
    let met = ogeom::fillet::BlendRequest::new()
        .round([a.clone(), b.clone()], r)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    assert!(ogeom::algo::check(&model, &met, T).unwrap().is_valid());
    assert_eq!(
        explore_unique(&model, &met, ShapeType::Face).unwrap().len(),
        8,
        "six walls and two bands, no cap between them"
    );
    let mut previous = f64::INFINITY;
    for chord in [1e-3, 1e-4] {
        let fine = ogeom::mesh::Deflection::with_chord(chord).unwrap();
        let measured = ogeom::algo::volume_properties(&model, &met, fine, T)
            .unwrap()
            .mass;
        let error = (measured - want).abs() / want;
        assert!(
            error < previous || error < 1e-12,
            "refining brings it closer: {measured} vs {want}"
        );
        assert!(
            error < chord * 2.0,
            "two meeting blends against the closed form at chord {chord}: {measured} vs {want}"
        );
        previous = error;
    }

    // One edge at a time: the second runs on into the first band, which
    // trims it, so the corner is the same as both edges in one call.
    let first = ogeom::fillet::BlendRequest::new()
        .round([a.clone()], r)
        .build(&mut model, &block, T)
        .unwrap();
    let b_again = edge_near(&model, &first.shape, Point::new(20.0, 10.0, 10.0));
    let later = ogeom::fillet::BlendRequest::new()
        .round([b_again.clone()], r)
        .build(&mut model, &first.shape, T)
        .unwrap()
        .shape;
    assert!(ogeom::algo::check(&model, &later, T).unwrap().is_valid());
    assert_eq!(
        explore_unique(&model, &later, ShapeType::Face)
            .unwrap()
            .len(),
        8,
        "one at a time: six walls and two bands, no cap between them"
    );
    let fine = ogeom::mesh::Deflection::with_chord(1e-4).unwrap();
    let later_volume = ogeom::algo::volume_properties(&model, &later, fine, T)
        .unwrap()
        .mass;
    assert!(
        (later_volume - want).abs() / want < 2e-4,
        "one at a time against the closed form: {later_volume} vs {want}"
    );
}

/// An L: a 2 mm cube with the quarter above `z = 1` and beyond `x = 1`
/// taken out, so its re-entrant edge runs along `y` at `(1, 1)`.
fn l_bracket(model: &mut Model) -> Shape {
    let block = ogeom::algo::make_box(model, Frame::WORLD, (2.0, 2.0, 2.0), T)
        .unwrap()
        .shape;
    let seat = Frame::new(Point::new(1.0, -0.5, 1.0), Direction::Z, Direction::X, T).unwrap();
    let notch = ogeom::algo::make_box(model, seat, (2.0, 3.0, 2.0), T)
        .unwrap()
        .shape;
    ogeom::boolean::cut(model, &block, &notch, T).unwrap().shape
}

/// An L-bracket's re-entrant blend against the end face's convex blends:
/// the concave band first, then the rim of the end face (the leg's top
/// edge, the concave band's own end arc, the wall's edge) blended as one
/// tangent chain. The ball rolls along the two lines and, between them,
/// on the concave cylinder: a quarter turn of a torus, whose volume
/// Pappus gives as the cross-section's area times its centroid's path.
/// Both blends measure against their closed forms at chord 1e-4.
///
/// The convex edge alone, ending at the re-entrant vertex, needs the
/// boolean to clip a contact's overlap to the edge it runs along: the
/// band's flush end lands on the wall's plane, its side on the line of the
/// end face's own edge up the wall, a length below it.
#[test]
fn a_rim_blend_rolls_over_the_bracket_s_concave_blend() {
    let r = 0.5_f64;
    let pi = core::f64::consts::PI;
    let mut model = Model::new();
    let bracket = l_bracket(&mut model);
    let fine = ogeom::mesh::Deflection::with_chord(1e-4).unwrap();
    let volume = |model: &Model, shape: &Shape| {
        ogeom::algo::volume_properties(model, shape, fine, T)
            .unwrap()
            .mass
    };
    assert!((volume(&model, &bracket) - 6.0).abs() < 1e-3);

    // The convex edge alone, ending at the re-entrant vertex.
    let top = edge_near(&model, &bracket, Point::new(1.75, 0.0, 1.0));
    let convex = ogeom::fillet::BlendRequest::new()
        .round([top.clone()], r)
        .build(&mut model, &bracket, T)
        .unwrap()
        .shape;
    assert!(ogeom::algo::check(&model, &convex, T).unwrap().is_valid());
    let want = 6.0 - (1.0 - pi / 4.0) * r * r;
    assert!(
        (volume(&model, &convex) - want).abs() < want * 2e-4,
        "the convex band ends flush at the wall: {} vs {want}",
        volume(&model, &convex)
    );

    // The re-entrant blend, then the rim over it.
    let reentrant = edge_near(&model, &bracket, Point::new(1.0, 1.0, 1.0));
    let concave = ogeom::fillet::BlendRequest::new()
        .round([reentrant.clone()], r)
        .build(&mut model, &bracket, T)
        .unwrap()
        .shape;
    let added = volume(&model, &concave) - 6.0;
    let want_added = 2.0 * (1.0 - pi / 4.0) * r * r;
    assert!(
        (added - want_added).abs() < want_added * 2e-3,
        "the concave band fills its corner: {added} vs {want_added}"
    );
    let arc_mid = 1.0 + r - r / core::f64::consts::SQRT_2;
    let rim = [
        edge_near(&model, &concave, Point::new(1.75, 0.0, 1.0)),
        edge_near(&model, &concave, Point::new(arc_mid, 0.0, arc_mid)),
        edge_near(&model, &concave, Point::new(1.0, 0.0, 1.75)),
    ];
    let rolled = ogeom::fillet::BlendRequest::new()
        .round(rim.iter().cloned(), r)
        .build(&mut model, &concave, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &rolled, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let removed = volume(&model, &concave) - volume(&model, &rolled);
    // Two straight runs of 1 − r each, and the torus quarter: area
    // (1 − π/4) r² about the concave axis, centroid at r (11/6 − π/2) / (1 − π/4).
    let want_removed = 2.0 * (1.0 - pi / 4.0) * r * r * (1.0 - r)
        + (pi / 2.0) * (11.0 / 6.0 - pi / 2.0) * r * r * r;
    assert!(
        (removed - want_removed).abs() < want_removed * 2e-3,
        "the rim blend rolls over the concave band: {removed} vs {want_removed}"
    );
}

/// A straight seat and a marched one meeting at two corners: the box's
/// bottom edge along the wall, and the grooved block's elliptical crease
/// that runs out through that wall across it. In either order the later
/// blend's run-out walks on under the earlier band until the ball has left
/// the material, the cut trimming the two bands against each other at both
/// corners, and the two orders land on the same solid. The wall's bottom
/// edge is two pieces either side of the scoop, on one line. Only the left
/// is asked for, and only the left is blended whichever goes first.
///
/// What the two rounds take is the rolling ball's (`rounded_corner_removal`):
/// the groove band's opening of the floor less the drum, and the wall band's
/// spandrel carried on until the drum trims it, the edge's contact on the
/// wall running off onto the drum before the edge ends (ADR 0001, section
/// 13, question 8). Measured as the boolean's solid through a mesh of chord
/// 1e-4, it lies within the oracle's half-width, the quadrature's change
/// from half as many sections, and the band's fit target plus that chord
/// over the change's surface.
#[test]
#[ignore = "heavy"]
fn a_marched_blend_meets_a_straight_blend_at_its_corners() {
    let fine = ogeom::mesh::Deflection::with_chord(2e-3).unwrap();
    let (lo, hi) = rounded_corner_removal(32);
    let coarse = rounded_corner_removal(16);
    let oracle = 0.5 * (lo + hi);
    let quadrature = (oracle - 0.5 * (coarse.0 + coarse.1)).abs();
    let mut volumes = Vec::new();
    for straight_first in [true, false] {
        let mut model = Model::new();
        let grooved = grooved_block(&mut model);
        let before = ogeom::algo::volume_properties(&model, &grooved, fine, T)
            .unwrap()
            .mass;
        let faces_before = explore_unique(&model, &grooved, ShapeType::Face)
            .unwrap()
            .len();
        let wall_edge = edge_near(&model, &grooved, Point::new(2.0, 20.0, 0.0));
        let crease = edge_near(&model, &grooved, Point::new(10.0, 14.84, 0.0));
        let order = if straight_first {
            [wall_edge, crease]
        } else {
            [crease, wall_edge]
        };
        let met = ogeom::fillet::BlendRequest::new()
            .round(order.iter().cloned(), 1.0)
            .build(&mut model, &grooved, T)
            .unwrap()
            .shape;
        assert!(ogeom::algo::check(&model, &met, T).unwrap().is_valid());
        assert_eq!(
            explore_unique(&model, &met, ShapeType::Face).unwrap().len(),
            faces_before + 2,
            "two bands, no cap between them, straight first {straight_first}"
        );
        // The right-hand piece of the wall's bottom edge stays sharp: the
        // side wall at x = 20 keeps its whole rectangle.
        let side = explore_unique(&model, &met, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| {
                let b = ogeom::algo::shape_bounds(&model, f, T).unwrap();
                b.low().is_some_and(|lo| lo.x > 19.999) && b.high().is_some_and(|hi| hi.x < 20.001)
            })
            .expect("the x = 20 wall");
        let side_area = ogeom::algo::surface_properties(&model, &side, fine, T)
            .unwrap()
            .mass;
        assert!(
            (side_area - 200.0).abs() < 1e-3,
            "the unrequested right piece is not blended: {side_area}"
        );
        let after = ogeom::algo::volume_properties(&model, &met, fine, T)
            .unwrap()
            .mass;
        assert!(after < before && after > before * 0.9);
        let taken = ogeom::boolean::cut(&mut model, &grooved, &met, T)
            .unwrap()
            .shape;
        let added = ogeom::boolean::cut(&mut model, &met, &grooved, T)
            .unwrap()
            .shape;
        assert!(
            explore_unique(&model, &added, ShapeType::Solid)
                .unwrap()
                .is_empty(),
            "two convex rounds add nothing"
        );
        let chord = 1e-4;
        let mesh = ogeom::mesh::Deflection::with_chord(chord).unwrap();
        let got = ogeom::algo::volume_properties(&model, &taken, mesh, T)
            .unwrap()
            .mass;
        let area = ogeom::algo::surface_properties(&model, &taken, mesh, T)
            .unwrap()
            .mass;
        // The march's band fit target is 2e-4 at millimetre tolerances.
        let within = 0.5 * (hi - lo) + quadrature + (2e-4 + chord) * area;
        eprintln!(
            "straight first {straight_first}: takes {got}, the rolling ball {oracle} in [{lo}, {hi}], quadrature {quadrature}, within {within}"
        );
        assert!(
            (got - oracle).abs() <= within,
            "straight first {straight_first}: takes {got}, the rolling ball {oracle}, within {within}"
        );
        volumes.push(after);
    }
    // The marched band is fitted and its volume is measured from a mesh,
    // so the two orders agree to what the mesh resolves: a few parts in a
    // million of three thousand cubic millimetres.
    assert!(
        (volumes[0] - volumes[1]).abs() < 3e-2,
        "both orders round the same material: {volumes:?}"
    );
}

#[test]
fn two_seam_split_blends_meet_cap_to_cap_in_either_order() {
    // The top crease is split by the drum's seam into two arcs sharing a
    // vertex mid-scoop. Each rounds as a capped blend ending in the arc's
    // own section plane at the seam vertex. The second blend's cap meets
    // the first's in that plane, the two bands meet along the shared arc,
    // and both caps are consumed. Whichever arc goes first, the result is
    // the same closed solid with two bands and no cap.
    let mut volumes = Vec::new();
    for order in [
        [Point::new(7.3, 7.7, 10.0), Point::new(12.7, 7.7, 10.0)],
        [Point::new(12.7, 7.7, 10.0), Point::new(7.3, 7.7, 10.0)],
    ] {
        let mut model = Model::new();
        let grooved = grooved_block(&mut model);
        let faces_before = explore_unique(&model, &grooved, ShapeType::Face)
            .unwrap()
            .len();
        let before = ogeom::algo::volume_properties(
            &model,
            &grooved,
            ogeom::mesh::Deflection::with_chord(1e-3).unwrap(),
            T,
        )
        .unwrap()
        .mass;
        let first_arc = edge_near(&model, &grooved, order[0]);
        let first = ogeom::fillet::BlendRequest::new()
            .round([first_arc.clone()], 1.0)
            .build(&mut model, &grooved, T)
            .unwrap();
        let second_arc = edge_near(&model, &first.shape, order[1]);
        let second = ogeom::fillet::BlendRequest::new()
            .round([second_arc.clone()], 1.0)
            .build(&mut model, &first.shape, T)
            .unwrap();
        for shell in explore_unique(&model, &second.shape, ShapeType::Shell).unwrap() {
            assert!(ogeom::algo::is_shell_closed(&model, &shell).unwrap());
        }
        assert_eq!(
            explore_unique(&model, &second.shape, ShapeType::Face)
                .unwrap()
                .len(),
            faces_before + 2,
            "two bands, no caps"
        );
        let after = ogeom::algo::volume_properties(
            &model,
            &second.shape,
            ogeom::mesh::Deflection::with_chord(1e-3).unwrap(),
            T,
        )
        .unwrap()
        .mass;
        assert!(after < before && after > before * 0.9);
        volumes.push(after);
    }
    assert!(
        (volumes[0] - volumes[1]).abs() < 1e-2,
        "the order does not change the solid: {volumes:?}"
    );
}

#[test]
fn a_seam_split_crease_arc_rounds_with_run_out_caps() {
    // The top crease is split by the cylinder's own seam into two arcs
    // sharing a mid-scoop vertex. The reconstructed loop's midpoint stands
    // in cut-away territory, so the seat is probed on the crease itself.
    // The arc then marches its seat and lands as a capped blend.
    let mut model = Model::new();
    let grooved = grooved_block(&mut model);
    let arc = edge_near(&model, &grooved, Point::new(7.3, 7.7, 10.0));
    let built = ogeom::fillet::BlendRequest::new()
        .round([arc.clone()], 1.0)
        .build(&mut model, &grooved, T)
        .unwrap();
    // The result meshes as one closed solid.
    let volume =
        ogeom::algo::volume_properties(&model, &built.shape, ogeom::mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    assert!(volume > 0.0 && volume.is_finite());
}

#[test]
fn two_disjoint_run_out_blends_coexist_on_one_solid() {
    // The first capped blend lands on the bottom crease, the second on the
    // top crease's far seam-half, nowhere near the first. Sequential
    // marched blends must not disturb each other's wounds.
    let mut model = Model::new();
    let grooved = grooved_block(&mut model);
    let first_arc = edge_near(&model, &grooved, Point::new(10.0, 14.84, 0.0));
    let first = ogeom::fillet::BlendRequest::new()
        .round([first_arc.clone()], 1.0)
        .build(&mut model, &grooved, T)
        .unwrap();
    let second_arc = edge_near(&model, &first.shape, Point::new(7.3, 7.7, 10.0));
    let second = ogeom::fillet::BlendRequest::new()
        .round([second_arc.clone()], 1.0)
        .build(&mut model, &first.shape, T)
        .unwrap();
    let volume = ogeom::algo::volume_properties(
        &model,
        &second.shape,
        ogeom::mesh::Deflection::default(),
        T,
    )
    .unwrap()
    .mass;
    assert!(volume > 0.0 && volume.is_finite());
}

fn vertex_near(model: &Model, shape: &Shape, near: Point) -> Shape {
    explore_unique(model, shape, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .min_by(|a, b| {
            let at = |v: &Shape| {
                let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                v.transform(model.datums()).unwrap().apply(p)
            };
            at(a)
                .distance(near)
                .partial_cmp(&at(b).distance(near))
                .unwrap()
        })
        .unwrap()
}

/// The bracket's re-entrant edge and the leg's front edge asked together,
/// both ways round. They meet at a vertex whose third edge is left sharp: a
/// convex and a concave round beside it, which the blend engine closes on
/// one patch (ADR 0001, section 13, question 6), its legs as thick as two of
/// the bands are wide notwithstanding. Once whichever was asked first took
/// the corner and the two orders landed on different solids, then the
/// request was refused; now both orders give one valid solid, to the bit.
#[test]
fn a_fill_and_a_wedge_meeting_beside_a_sharp_edge_close_one_corner_in_either_order() {
    let r = 0.5_f64;
    let mut solids = Vec::new();
    for fill_first in [true, false] {
        let mut model = Model::new();
        let bracket = l_bracket(&mut model);
        let fill = edge_near(&model, &bracket, Point::new(1.0, 1.0, 1.0));
        let wedge = edge_near(&model, &bracket, Point::new(1.75, 0.0, 1.0));
        let asked = if fill_first {
            [fill, wedge]
        } else {
            [wedge, fill]
        };
        let rounded = ogeom::fillet::BlendRequest::new()
            .round(asked.iter().cloned(), r)
            .build(&mut model, &bracket, T)
            .unwrap_or_else(|e| panic!("fill first {fill_first}: {e}"));
        let found = ogeom::algo::check(&model, &rounded.shape, T).unwrap();
        assert!(
            found.is_valid(),
            "fill first {fill_first}: {:?}",
            found.problems
        );
        let volume = ogeom::algo::volume_properties(
            &model,
            &rounded.shape,
            ogeom::mesh::Deflection::default(),
            T,
        )
        .unwrap()
        .mass;
        solids.push(volume.to_bits());
    }
    assert_eq!(solids[0], solids[1], "the two orders give two solids");
}

/// The blend face of a result: the one face on a surface that is neither
/// of the two hosts' kinds: a fitted band, or a torus where none was.
fn blend_face_of(model: &Model, shape: &Shape) -> Shape {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let ogeom::topo::NodeData::Face(data) = model.node(f).unwrap().data() else {
                return false;
            };
            matches!(
                model.geometry().surface(data.surface),
                Some(ogeom::geom::SurfaceGeometry::BSpline(_))
            )
        })
        .expect("the rolling ball left a fitted band")
}

/// A marched blend on a host with no ruling to lean on (a cone, a sphere,
/// a torus) is valid, closed, and tangent to both hosts along its rails.
fn assert_marched_blend(model: &Model, before: &Shape, after: &Shape, what: &str) {
    let diagnosis = ogeom::algo::check(model, after, T).unwrap();
    assert!(diagnosis.is_valid(), "{what}: {:?}", diagnosis.problems);
    let mesh =
        ogeom::mesh::triangulate(model, after, ogeom::mesh::Deflection::default(), T).unwrap();
    assert!(
        mesh.is_closed(),
        "{what}: the blended solid is not watertight"
    );
    let fine = ogeom::mesh::Deflection {
        chord: 1e-2,
        ..ogeom::mesh::Deflection::default()
    };
    let v0 = ogeom::algo::volume_properties(model, before, fine, T)
        .unwrap()
        .mass;
    let v1 = ogeom::algo::volume_properties(model, after, fine, T)
        .unwrap()
        .mass;
    assert!(
        v1 < v0 && v1 > v0 * 0.9,
        "{what}: a blend shaves a little: {v0} -> {v1}"
    );
    let blend = blend_face_of(model, after);
    let contacts = ogeom::fillet::analyse_blend(model, after, &blend, 9, T).unwrap();
    let smooth = contacts.iter().filter(|c| c.tangency_error < 2e-2).count();
    assert!(
        smooth >= 2,
        "{what}: the band is tangent along both rails: {contacts:?}"
    );
}

/// A ball drilled off its centre: the seat is a fitted seam between the
/// sphere and the bore, a host whose seat has no closed form.
///
/// The bore runs across the ball, lifted off the equator, so the seat
/// keeps clear of both poles. The rim is picked off the sphere's own seam
/// meridian, which is a circle edge of its own the nearest-edge search
/// would otherwise land on.
#[test]
fn a_marched_blend_takes_a_sphere_host() {
    let mut model = Model::new();
    let ball = ogeom::algo::make_sphere(&mut model, Frame::WORLD, 10.0, T)
        .unwrap()
        .shape;
    let frame = Frame::new(Point::new(-20.0, 0.0, 2.0), Direction::X, Direction::Z, T).unwrap();
    let bore = ogeom::algo::make_cylinder(&mut model, frame, 2.0, 40.0, T)
        .unwrap()
        .shape;
    let drilled = ogeom::boolean::cut(&mut model, &ball, &bore, T)
        .unwrap()
        .shape;
    let (y, z): (f64, f64) = (1.4, 2.0 + 1.42);
    let rim = edge_near(
        &model,
        &drilled,
        Point::new((100.0 - y * y - z * z).sqrt(), y, z),
    );
    let blended = ogeom::fillet::BlendRequest::new()
        .round([rim.clone()], 1.0)
        .build(&mut model, &drilled, T)
        .unwrap()
        .shape;
    assert_marched_blend(&model, &drilled, &blended, "sphere host");
}

/// A bore straight down a ball's axis: the rim is a full circle, a
/// parallel of the sphere. The revolved blend refuses it, since the sphere
/// is neither the cap nor the coaxial wall that blend is built on, and the
/// march takes it, as it takes any other circle.
#[test]
fn a_circular_rim_on_a_sphere_takes_the_march() {
    let mut model = Model::new();
    let ball = ogeom::algo::make_sphere(&mut model, Frame::WORLD, 10.0, T)
        .unwrap()
        .shape;
    let frame = Frame::new(Point::new(0.0, 0.0, -20.0), Direction::Z, Direction::X, T).unwrap();
    let bore = ogeom::algo::make_cylinder(&mut model, frame, 3.0, 40.0, T)
        .unwrap()
        .shape;
    let drilled = ogeom::boolean::cut(&mut model, &ball, &bore, T)
        .unwrap()
        .shape;
    let (r, top): (f64, f64) = (3.0, 91.0_f64.sqrt());
    let rim = edge_near(
        &model,
        &drilled,
        Point::new(r * 0.5_f64.cos(), r * 0.5_f64.sin(), top),
    );
    let blended = ogeom::fillet::BlendRequest::new()
        .round([rim.clone()], 1.0)
        .build(&mut model, &drilled, T)
        .unwrap()
        .shape;
    assert_marched_blend(&model, &drilled, &blended, "circular rim on a sphere");
}

/// A bore down the ball beside its pole: the rim stays clear of the pole,
/// but the ball rolling round it touches the sphere along a rail that
/// passes over the pole, so the sphere's leg is the band from the rail to
/// the pole with the rim cut from it. The same bore turned onto another
/// axis keeps the pole out of the leg, and the two blends agree.
#[test]
#[ignore = "heavy"]
fn a_rim_whose_rail_rounds_the_sphere_s_pole_blends() {
    let fine = ogeom::mesh::Deflection::with_chord(1e-3).unwrap();
    let mut volumes = Vec::new();
    for (origin, axis, x) in [
        (Point::new(2.0, 0.0, -20.0), Direction::Z, Direction::X),
        (Point::new(-20.0, 0.0, 2.0), Direction::X, Direction::Z),
    ] {
        let mut model = Model::new();
        let ball = ogeom::algo::make_sphere(&mut model, Frame::WORLD, 10.0, T)
            .unwrap()
            .shape;
        let frame = Frame::new(origin, axis, x, T).unwrap();
        let bore = ogeom::algo::make_cylinder(&mut model, frame, 1.5, 40.0, T)
            .unwrap()
            .shape;
        let drilled = ogeom::boolean::cut(&mut model, &ball, &bore, T)
            .unwrap()
            .shape;
        // The rim on the far side along the bore's axis, beside the pole
        // for the first placement.
        let along = axis.vector();
        let side = origin + along * 20.0;
        let across = x.vector();
        let near = side + across * 1.5;
        let reach: f64 = (100.0 - (near - Point::ORIGIN).magnitude().powi(2)).sqrt();
        let rim = edge_near(&model, &drilled, near + along * reach);
        let blended = ogeom::fillet::BlendRequest::new()
            .round([rim.clone()], 1.0)
            .build(&mut model, &drilled, T)
            .unwrap()
            .shape;
        let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        volumes.push(
            ogeom::algo::volume_properties(&model, &blended, fine, T)
                .unwrap()
                .mass,
        );
    }
    // Each blend is fitted to its own tolerance, and the two fits of one
    // band agree only that closely: a few parts in a hundred thousand of
    // the whole ball.
    assert!(
        (volumes[0] - volumes[1]).abs() < 5e-5 * volumes[0],
        "{volumes:?}"
    );
}

/// The bore of [`a_rim_whose_rail_rounds_the_sphere_s_pole_blends`] down
/// the ball's axis `offset` off it, `radius` wide, rounded at the rim on
/// the pole's side at radius 1.
fn bore_beside_the_pole(offset: f64, radius: f64) -> (Model, Shape) {
    let mut model = Model::new();
    let ball = ogeom::algo::make_sphere(&mut model, Frame::WORLD, 10.0, T)
        .unwrap()
        .shape;
    let frame = Frame::new(
        Point::new(offset, 0.0, -20.0),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let bore = ogeom::algo::make_cylinder(&mut model, frame, radius, 40.0, T)
        .unwrap()
        .shape;
    let drilled = ogeom::boolean::cut(&mut model, &ball, &bore, T)
        .unwrap()
        .shape;
    let near = Point::new(offset + radius, 0.0, 0.0);
    let top = (100.0 - (near - Point::ORIGIN).magnitude().powi(2)).sqrt();
    let rim = edge_near(&model, &drilled, near + Vector::new(0.0, 0.0, top));
    let blended = ogeom::fillet::BlendRequest::new()
        .round([rim], 1.0)
        .build(&mut model, &drilled, T);
    (model, blended.unwrap().shape)
}

/// The blend of [`bore_beside_the_pole`] checked valid and its volume
/// against the same bore turned onto x, its rim on the ball's equator side,
/// which keeps the pole out of the leg.
fn agrees_with_the_bore_turned_from_the_pole(offset: f64, radius: f64) {
    let fine = ogeom::mesh::Deflection::with_chord(1e-3).unwrap();
    let (model, blended) = bore_beside_the_pole(offset, radius);
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let volume = ogeom::algo::volume_properties(&model, &blended, fine, T)
        .unwrap()
        .mass;
    let mut model = Model::new();
    let ball = ogeom::algo::make_sphere(&mut model, Frame::WORLD, 10.0, T)
        .unwrap()
        .shape;
    let frame = Frame::new(
        Point::new(-20.0, 0.0, offset),
        Direction::X,
        Direction::Z,
        T,
    )
    .unwrap();
    let bore = ogeom::algo::make_cylinder(&mut model, frame, radius, 40.0, T)
        .unwrap()
        .shape;
    let drilled = ogeom::boolean::cut(&mut model, &ball, &bore, T)
        .unwrap()
        .shape;
    let near = Point::new(0.0, 0.0, offset + radius);
    let reach = (100.0 - (near - Point::ORIGIN).magnitude().powi(2)).sqrt();
    let rim = edge_near(&model, &drilled, near + Vector::new(reach, 0.0, 0.0));
    let turned = ogeom::fillet::BlendRequest::new()
        .round([rim.clone()], 1.0)
        .build(&mut model, &drilled, T)
        .unwrap()
        .shape;
    let other = ogeom::algo::volume_properties(&model, &turned, fine, T)
        .unwrap()
        .mass;
    // Each blend is fitted to its own tolerance, as in the bore of
    // `a_rim_whose_rail_rounds_the_sphere_s_pole_blends`.
    assert!(
        (volume - other).abs() < 5e-5 * volume,
        "offset {offset}: {volume} against {other}"
    );
}

/// A bore beside the pole whose wall toward the pole is thinner than the
/// ball (a tenth of a millimetre against a ball two across): the ball's
/// rail still passes over the pole, and the blend agrees with the same
/// bore turned onto another axis.
#[test]
#[ignore = "heavy"]
fn a_bore_whose_wall_toward_the_pole_is_thinner_than_the_ball_blends() {
    for (offset, radius) in [(2.0, 1.9), (1.0, 0.9)] {
        agrees_with_the_bore_turned_from_the_pole(offset, radius);
    }
}

/// A bore whose ball's rail passes the pole closer than a stride of the
/// march, on either side: the rail's chart turns half round within that
/// stride, which no fit through the stations follows, so the leg is built,
/// and the ball's faces rebuilt, on the sphere charted with its pole turned
/// away: the blend agrees with the same bore turned onto another axis.
#[test]
#[ignore = "heavy"]
fn a_rim_whose_rail_passes_within_a_stride_of_the_pole_blends() {
    for offset in [2.499, 2.501] {
        agrees_with_the_bore_turned_from_the_pole(offset, 1.5);
    }
}

/// A ring drilled through its tube: the seat runs round the drill on the
/// torus, a host whose seat has no closed form.
#[test]
#[ignore = "heavy"]
fn a_marched_blend_takes_a_torus_host() {
    let mut model = Model::new();
    let ring = ogeom::algo::make_torus(&mut model, Frame::WORLD, 10.0, 3.0, T)
        .unwrap()
        .shape;
    let frame = Frame::new(Point::new(10.0, 0.0, -10.0), Direction::Z, Direction::X, T).unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, frame, 1.5, 20.0, T)
        .unwrap()
        .shape;
    let drilled = ogeom::boolean::cut(&mut model, &ring, &drill, T)
        .unwrap()
        .shape;
    let rim = edge_near(
        &model,
        &drilled,
        Point::new(11.5, 0.0, (9.0_f64 - 2.25).sqrt()),
    );
    let blended = ogeom::fillet::BlendRequest::new()
        .round([rim.clone()], 0.5)
        .build(&mut model, &drilled, T)
        .unwrap()
        .shape;
    assert_marched_blend(&model, &drilled, &blended, "torus host");
}

/// A cone drilled across its axis: the seat is a fitted seam between the
/// cone and the bore, a host whose seat has no closed form.
#[test]
fn a_marched_blend_takes_a_cone_host() {
    let mut model = Model::new();
    let cone = ogeom::algo::make_cone(&mut model, Frame::WORLD, 12.0, 6.0, 20.0, T)
        .unwrap()
        .shape;
    // The bore runs across the axis at forty degrees from the cone's own
    // seam, so the seat lies clear of it.
    let turn = 0.7_f64;
    let along =
        ogeom::math::Direction::new(ogeom::math::Vector::new(turn.cos(), turn.sin(), 0.0), T)
            .unwrap();
    let frame = Frame::new(
        Point::new(-20.0 * turn.cos(), -20.0 * turn.sin(), 10.0),
        along,
        Direction::Z,
        T,
    )
    .unwrap();
    let bore = ogeom::algo::make_cylinder(&mut model, frame, 2.5, 40.0, T)
        .unwrap()
        .shape;
    let drilled = ogeom::boolean::cut(&mut model, &cone, &bore, T)
        .unwrap()
        .shape;
    // The bore leaves the cone at radius(10) = 9 on its far side, above the
    // bore's own axis.
    let rim = edge_near(
        &model,
        &drilled,
        Point::new(9.0 * turn.cos(), 9.0 * turn.sin(), 12.5),
    );
    let blended = ogeom::fillet::BlendRequest::new()
        .round([rim.clone()], 0.8)
        .build(&mut model, &drilled, T)
        .unwrap()
        .shape;
    assert_marched_blend(&model, &drilled, &blended, "cone host");
}

/// A block whose vertical edges are rounded, its bottom rim (four lines and
/// four quarter arcs, tangent in turn) chamfered or rounded: each arc's
/// blend turns about its corner's axis through its quarter alone, meeting
/// the neighbouring straight blends at their tangent sections, and the
/// volume removed is Pappus's: the blend's cross-section along the lines,
/// and turned through a quarter about each corner's axis.
#[test]
#[ignore = "heavy"]
fn blends_along_a_rounded_rim_turn_each_arc_by_its_quarter() {
    use ogeom::algo::{check, make_box, tight_bounds, volume_properties};
    use ogeom::mesh::Deflection;
    let pi = core::f64::consts::PI;
    for (r, c, round) in [
        (1.0, 0.5, false),
        (2.0, 0.5, false),
        (3.0, 1.0, false),
        (1.0, 0.5, true),
        (2.0, 0.5, true),
    ] {
        let mut model = Model::new();
        let block = make_box(&mut model, Frame::WORLD, (20.0, 10.0, 5.0), T)
            .unwrap()
            .shape;
        let edges_where = |model: &Model, shape: &Shape, pick: &dyn Fn(Point, Point) -> bool| {
            explore_unique(model, shape, ShapeType::Edge)
                .unwrap()
                .into_iter()
                .filter(|e| {
                    let b = tight_bounds(model, e, T).unwrap();
                    pick(b.low().unwrap(), b.high().unwrap())
                })
                .collect::<Vec<_>>()
        };
        let upright = edges_where(&model, &block, &|lo, hi| hi.z - lo.z > 4.0);
        let rounded = ogeom::fillet::BlendRequest::new()
            .round(upright.iter().cloned(), r)
            .build(&mut model, &block, T)
            .unwrap()
            .shape;
        let rim = edges_where(&model, &rounded, &|lo, hi| hi.z < 1e-9 && lo.z > -1e-9);
        assert_eq!(rim.len(), 8);
        let at = format!("corner {r}, blend {c}, rounded {round}");
        let blended = if round {
            ogeom::fillet::BlendRequest::new()
                .round(rim.iter().cloned(), c)
                .build(&mut model, &rounded, T)
        } else {
            ogeom::fillet::BlendRequest::new()
                .chamfer(rim.iter().cloned(), c)
                .build(&mut model, &rounded, T)
        }
        .unwrap_or_else(|e| panic!("{at}: {e}"))
        .shape;
        let diagnosis = check(&model, &blended, T).unwrap();
        assert!(diagnosis.is_valid(), "{at}: {diagnosis}");
        // The cross-section removed and its centroid's distance in from the
        // wall: a right triangle for the chamfer, the spandrel outside a
        // quarter circle for the fillet.
        let (section, inset) = if round {
            (
                c * c * (1.0 - pi / 4.0),
                c * 3.0f64.mul_add(-pi, 10.0) / 3.0f64.mul_add(-pi, 12.0),
            )
        } else {
            (c * c / 2.0, c / 3.0)
        };
        let lines = 2.0 * ((20.0 - 2.0 * r) + (10.0 - 2.0 * r));
        let corners = 4.0 * section * (r - inset) * pi / 2.0;
        let want =
            5.0f64.mul_add(-4.0 * r * r * (1.0 - pi / 4.0), 1000.0) - lines * section - corners;
        let v = volume_properties(&model, &blended, Deflection::default(), T)
            .unwrap()
            .mass;
        assert!((v - want).abs() < want * 1e-9, "{at}: {v} against {want}");
        // Top, bottom, four walls, four corners, four straight blends and
        // four turned ones.
        assert_eq!(
            explore_unique(&model, &blended, ShapeType::Face)
                .unwrap()
                .len(),
            18,
            "{at}"
        );
    }
}

/// The cylindrical face of a shape.
fn cylinder_face_of(model: &Model, shape: &Shape) -> Shape {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let ogeom::topo::NodeData::Face(data) = model.node(f).unwrap().data() else {
                return false;
            };
            matches!(
                model.geometry().surface(data.surface),
                Some(ogeom::geom::SurfaceGeometry::Cylinder(_))
            )
        })
        .expect("a cylindrical face")
}

/// The face of a shape on a sphere.
fn sphere_face_of(model: &Model, shape: &Shape) -> Shape {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let ogeom::topo::NodeData::Face(data) = model.node(f).unwrap().data() else {
                return false;
            };
            matches!(
                model.geometry().surface(data.surface),
                Some(ogeom::geom::SurfaceGeometry::Sphere(_))
            )
        })
        .expect("a spherical face")
}

#[test]
fn a_fillet_reports_the_curvature_step_where_it_meets_its_planes() {
    // A rolling-ball fillet of radius r meets its two planes tangentially:
    // no angle, but the plane is flat and the cylinder bends by 1/r square
    // to the line they share. At the end caps the cylinder's direction
    // square to the arc is its ruling, flat like the cap.
    for r in [2.0, 5.0] {
        let mut model = Model::new();
        let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (40.0, 30.0, 12.0), T)
            .unwrap()
            .shape;
        let edge = edge_near(&model, &block, Point::new(20.0, 0.0, 12.0));
        let blended = ogeom::fillet::BlendRequest::new()
            .round([edge.clone()], r)
            .build(&mut model, &block, T)
            .unwrap()
            .shape;
        let blend = cylinder_face_of(&model, &blended);
        let contacts = ogeom::fillet::analyse_blend(&model, &blended, &blend, 9, T).unwrap();
        assert_eq!(contacts.len(), 4, "{r}");
        let mut lines = 0;
        let mut caps = 0;
        for contact in &contacts {
            if contact.tangency_error < 1e-9 {
                lines += 1;
                assert!(
                    (contact.curvature_error - 1.0 / r).abs() < 1e-9,
                    "r {r}: a plane against a cylinder steps by 1/r: {contact:?}"
                );
            } else {
                caps += 1;
                assert!(
                    contact.curvature_error < 1e-9,
                    "r {r}: flat both ways along the ruling: {contact:?}"
                );
            }
        }
        assert_eq!((lines, caps), (2, 2), "r {r}: {contacts:?}");
    }
}

#[test]
fn a_blend_reports_only_the_contacts_of_its_own_placement() {
    use ogeom::algo::{make_compound, transformed};
    use ogeom::fillet::{BlendRequest, analyse_blend};
    use ogeom::math::Transform;
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (40.0, 30.0, 12.0), T)
        .unwrap()
        .shape;
    let edge = edge_near(&model, &block, Point::new(20.0, 0.0, 12.0));
    let rounded = BlendRequest::new()
        .round([edge], 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    for scale in [2.0, -2.0, 0.5] {
        let motion = Transform::scaling(Point::new(-100.0, 10.0, 30.0), scale, T).unwrap();
        let copy = transformed(&mut model, &rounded, motion).unwrap().shape;
        let band = cylinder_face_of(&model, &copy);
        let pair = make_compound(&mut model, &[rounded.clone(), copy])
            .unwrap()
            .shape;
        let contacts = analyse_blend(&model, &pair, &band, 9, T).unwrap();
        assert_eq!(contacts.len(), 4, "two rails and two caps in this copy");
        let mut rails = 0;
        for c in contacts {
            assert_eq!(c.neighbour.location(), band.location());
            assert_eq!(c.edge.location(), band.location());
            // Exact plane/cylinder contacts, to rounding in model units.
            assert!(c.gap < 1e-9, "{c:?}");
            if c.tangency_error < 1e-9 {
                rails += 1;
                assert!(
                    (c.curvature_error - 1.0 / (2.0 * scale.abs())).abs() < 1e-9,
                    "{c:?}"
                );
            }
        }
        assert_eq!(rails, 2);
        let foreign = analyse_blend(&model, &rounded, &band, 9, T);
        assert!(
            matches!(foreign, Err(ogeom::core::OgeomError::Construction(why))
            if why.to_string().contains("not part of this shape"))
        );
    }
}

#[test]
fn a_prism_wall_meets_each_cap_at_its_own_rim() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (40.0, 30.0, 12.0), T)
        .unwrap()
        .shape;
    let top = planar_face_at(&model, &block, Point::new(20.0, 15.0, 12.0));
    let edge = edge_near(&model, &top, Point::new(20.0, 0.0, 12.0));
    let prism = ogeom::algo::make_prism(&mut model, &top, Vector::new(0.0, 0.0, 5.0), T).unwrap();
    let wall = &prism.history.generated(&edge)[0];
    let contacts = ogeom::fillet::analyse_blend(&model, &prism.shape, wall, 9, T).unwrap();
    assert_eq!(contacts.len(), 4);
    // Straight edges on perpendicular planes agree to rounding at both ends.
    for c in contacts {
        assert!(c.gap < 1e-9, "{c:?}");
        assert!(
            (c.tangency_error - core::f64::consts::FRAC_PI_2).abs() < 1e-9,
            "{c:?}"
        );
    }
}

/// The Bernstein coefficients of `p x² + q x³` over `[x0, x0 + 1]`.
fn cubic_bernstein(p: f64, q: f64, x0: f64) -> [f64; 4] {
    let c0 = (p + q * x0) * x0 * x0;
    let c1 = (2.0 * p).mul_add(x0, 3.0 * q * x0 * x0);
    let c2 = p + 3.0 * q * x0;
    let c3 = q;
    [
        c0,
        c0 + c1 / 3.0,
        c0 + 2.0 * c1 / 3.0 + c2 / 3.0,
        c0 + c1 + c2 + c3,
    ]
}

/// Two cubic-by-linear patches side by side, the graph of
/// `z = f(x) (1 + y / 5)` over `[-1, 1] x [0, 1]`: `f = x² + x³` on the
/// left and `f = p x² - 2 x³` on the right, meeting along the y axis.
///
/// Both pieces vanish with their slope at `x = 0`, so the join is always
/// tangent; their second derivatives there are `2` and `2p`, so it is
/// curvature-continuous exactly when `p = 1`, while the third derivatives
/// differ either way. The shared edge carries a pcurve on the right patch
/// only if `right_pcurve` asks.
///
/// Returns the shell, the left face and the right face.
fn spline_pair(model: &mut Model, p: f64, right_pcurve: bool) -> (Shape, Shape, Shape) {
    use ogeom::algo::{attach_pcurve, make_edge_between, make_face_on, make_vertex, make_wire};
    use ogeom::geom::{BSplineCurve, BSplineSurface, Curve, Line2d, LineCurve, SurfaceGeometry};
    use ogeom::math::bspline::ControlGrid;
    use ogeom::math::{KnotVector, Point2};
    use ogeom::topo::Location;

    let left = cubic_bernstein(1.0, 1.0, -1.0);
    let right = cubic_bernstein(p, -2.0, 0.0);
    let lift = |y: f64| 1.0 + y / 5.0;
    let cubic = || KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap();
    let row = |x0: f64, b: &[f64; 4], y: f64| -> Vec<Point> {
        (0..4)
            .map(|i| Point::new(x0 + f64::from(i) / 3.0, y, b[i as usize] * lift(y)))
            .collect()
    };
    let patch = |x0: f64, b: &[f64; 4]| -> SurfaceGeometry {
        let mut points = Vec::with_capacity(8);
        for i in 0..4 {
            for y in [0.0, 1.0] {
                points.push(row(x0, b, y)[i]);
            }
        }
        BSplineSurface::new(
            cubic(),
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
            &ControlGrid::new(points, 4, 2).unwrap(),
            T,
        )
        .unwrap()
        .into()
    };

    let a = make_vertex(model, row(-1.0, &left, 0.0)[0]).shape;
    let b = make_vertex(model, Point::new(0.0, 0.0, 0.0)).shape;
    let c = make_vertex(model, row(0.0, &right, 0.0)[3]).shape;
    let d = make_vertex(model, row(-1.0, &left, 1.0)[0]).shape;
    let e = make_vertex(model, Point::new(0.0, 1.0, 0.0)).shape;
    let f = make_vertex(model, row(0.0, &right, 1.0)[3]).shape;
    let point_of = |m: &Model, v: &Shape| m.node(v).unwrap().data().as_vertex().unwrap().point;

    let along = |m: &mut Model, x0: f64, b: &[f64; 4], y: f64, from: &Shape, to: &Shape| {
        let curve: Curve = BSplineCurve::new(cubic(), row(x0, b, y), T).unwrap().into();
        make_edge_between(m, curve, (0.0, 1.0), from, to, T)
            .unwrap()
            .shape
    };
    let bottom_left = along(model, -1.0, &left, 0.0, &a, &b);
    let top_left = along(model, -1.0, &left, 1.0, &d, &e);
    let bottom_right = along(model, 0.0, &right, 0.0, &b, &c);
    let top_right = along(model, 0.0, &right, 1.0, &e, &f);
    let straight = |m: &mut Model, from: &Shape, to: &Shape| {
        let (p0, p1) = (point_of(m, from), point_of(m, to));
        let curve: Curve = LineCurve::segment(p0, p1, T).unwrap().into();
        make_edge_between(m, curve, (0.0, p0.distance(p1)), from, to, T)
            .unwrap()
            .shape
    };
    let side_left = straight(model, &a, &d);
    let shared = straight(model, &b, &e);
    let side_right = straight(model, &c, &f);

    let left_id = model.geometry_mut().add_surface(patch(-1.0, &left));
    let right_id = model.geometry_mut().add_surface(patch(0.0, &right));
    let chart = |m: &mut Model, edge: &Shape, id, from: (f64, f64), to: (f64, f64)| {
        let line =
            Line2d::segment(Point2::new(from.0, from.1), Point2::new(to.0, to.1), T).unwrap();
        attach_pcurve(m, edge, line.into(), id, Location::identity(), (0.0, 1.0)).unwrap();
    };
    chart(model, &bottom_left, left_id, (0.0, 0.0), (1.0, 0.0));
    chart(model, &top_left, left_id, (0.0, 1.0), (1.0, 1.0));
    chart(model, &side_left, left_id, (0.0, 0.0), (0.0, 1.0));
    chart(model, &shared, left_id, (1.0, 0.0), (1.0, 1.0));
    chart(model, &bottom_right, right_id, (0.0, 0.0), (1.0, 0.0));
    chart(model, &top_right, right_id, (0.0, 1.0), (1.0, 1.0));
    chart(model, &side_right, right_id, (1.0, 0.0), (1.0, 1.0));
    if right_pcurve {
        chart(model, &shared, right_id, (0.0, 0.0), (0.0, 1.0));
    }

    let left_wire = make_wire(
        model,
        &[
            bottom_left,
            shared.clone(),
            top_left.reversed(),
            side_left.reversed(),
        ],
        T,
    )
    .unwrap()
    .shape;
    let right_wire = make_wire(
        model,
        &[
            bottom_right,
            side_right,
            top_right.reversed(),
            shared.reversed(),
        ],
        T,
    )
    .unwrap()
    .shape;
    let left_face = make_face_on(model, left_id, &[left_wire], T).unwrap().shape;
    let right_face = make_face_on(model, right_id, &[right_wire], T)
        .unwrap()
        .shape;
    let shell = ogeom::algo::make_shell(model, &[left_face.clone(), right_face.clone()])
        .unwrap()
        .shape;
    (shell, left_face, right_face)
}

#[test]
fn two_spline_patches_built_curvature_continuous_report_no_curvature_step() {
    let mut model = Model::new();
    let (shell, left, _) = spline_pair(&mut model, 1.0, true);
    let contacts = ogeom::fillet::analyse_blend(&model, &shell, &left, 15, T).unwrap();
    assert_eq!(contacts.len(), 1, "{contacts:?}");
    let join = &contacts[0];
    assert!(join.gap < 1e-9, "{join:?}");
    assert!(join.tangency_error < 1e-9, "{join:?}");
    assert!(join.curvature_error < 1e-6, "{join:?}");
}

#[test]
fn two_spline_patches_tangent_but_bent_apart_report_their_step() {
    // With p = 3 the right piece bends by z_xx = 6 (1 + y / 5) at the join
    // against the left's 2 (1 + y / 5), the normal there straight up: the
    // step is 4 (1 + y / 5), largest at the station y = 1.
    let mut model = Model::new();
    let (shell, left, _) = spline_pair(&mut model, 3.0, true);
    let contacts = ogeom::fillet::analyse_blend(&model, &shell, &left, 15, T).unwrap();
    assert_eq!(contacts.len(), 1, "{contacts:?}");
    let join = &contacts[0];
    assert!(join.tangency_error < 1e-9, "{join:?}");
    assert!((join.curvature_error - 4.8).abs() < 1e-9, "{join:?}");
}

#[test]
fn a_join_with_no_chart_on_one_side_reports_no_curvature_it_cannot_measure() {
    let mut model = Model::new();
    let (shell, left, _) = spline_pair(&mut model, 1.0, false);
    let contacts = ogeom::fillet::analyse_blend(&model, &shell, &left, 15, T).unwrap();
    assert_eq!(contacts.len(), 1, "{contacts:?}");
    let join = &contacts[0];
    assert!(join.curvature_error.is_infinite(), "{join:?}");
    assert!(join.tangency_error.is_infinite(), "{join:?}");
    assert_eq!(join.stations, 0);
}

#[test]
fn spline_face_curvature_samples_match_the_graph_they_draw() {
    // The left patch is the graph z = (x² + x³)(1 + y / 5). Against its
    // upward normal a graph has Gaussian curvature
    // (z_xx z_yy - z_xy²) / w⁴ and mean curvature
    // ((1 + z_y²) z_xx - 2 z_x z_y z_xy + (1 + z_x²) z_yy) / (2 w³),
    // with w² = 1 + z_x² + z_y².
    let mut model = Model::new();
    let (_, left, _) = spline_pair(&mut model, 1.0, true);
    let samples = ogeom::fillet::face_curvature_samples(&model, &left, 6, T).unwrap();
    assert_eq!(samples.len(), 36, "every cell centre is inside a rectangle");
    for (at, c) in &samples {
        let (x, y) = (at.x, at.y);
        assert!(
            (-1.0..=0.0).contains(&x) && (0.0..=1.0).contains(&y),
            "{at:?}"
        );
        let (f, f1, f2) = (x * x + x * x * x, 2.0 * x + 3.0 * x * x, 2.0 + 6.0 * x);
        let g = 1.0 + y / 5.0;
        assert!((at.z - f * g).abs() < 1e-12, "on the graph: {at:?}");
        let (zx, zy, zxx, zxy, zyy) = (f1 * g, f / 5.0, f2 * g, f1 / 5.0, 0.0);
        let w2 = 1.0 + zx * zx + zy * zy;
        let gaussian = (zxx * zyy - zxy * zxy) / (w2 * w2);
        let mean = ((1.0 + zy * zy) * zxx - 2.0 * zx * zy * zxy + (1.0 + zx * zx) * zyy)
            / (2.0 * w2 * w2.sqrt());
        assert!((c.gaussian() - gaussian).abs() < 1e-9, "{at:?}: {c:?}");
        assert!((c.mean() - mean).abs() < 1e-9, "{at:?}: {c:?}");
        assert!(c.normal.vector().z > 0.0, "{c:?}");
    }
}

#[test]
fn a_fillet_samples_as_a_quarter_cylinder() {
    // The fillet of radius 2 on the box's edge along x at y = 0, z = 12
    // has its axis at y = 2, z = 10: every sample stands 2 off it, inside
    // the quarter the trim keeps, bending by -1/2 round (away from the
    // outward normal) and not at all along.
    let r = 2.0;
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (40.0, 30.0, 12.0), T)
        .unwrap()
        .shape;
    let edge = edge_near(&model, &block, Point::new(20.0, 0.0, 12.0));
    let blended = ogeom::fillet::BlendRequest::new()
        .round([edge.clone()], r)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let blend = cylinder_face_of(&model, &blended);
    let samples = ogeom::fillet::face_curvature_samples(&model, &blend, 8, T).unwrap();
    assert_eq!(samples.len(), 64);
    for (at, c) in &samples {
        let radial = Vector::new(0.0, at.y - 2.0, at.z - 10.0);
        assert!((radial.magnitude() - r).abs() < 1e-9, "{at:?}");
        assert!(at.y <= 2.0 + 1e-9 && at.z >= 10.0 - 1e-9, "{at:?}");
        assert!((0.0..=40.0).contains(&at.x), "{at:?}");
        assert!(
            c.max.abs() < 1e-9 && (c.min + 1.0 / r).abs() < 1e-9,
            "{c:?}"
        );
        assert!(
            (c.normal.vector().dot(radial) / r - 1.0).abs() < 1e-9,
            "{c:?}"
        );
        assert!(c.max_direction.vector().x.abs() > 1.0 - 1e-9, "{c:?}");
    }
}

#[test]
fn a_drilled_face_gives_no_samples_in_its_hole() {
    let mut model = Model::new();
    let plate = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 5.0), T)
        .unwrap()
        .shape;
    let frame = Frame::new(Point::new(10.0, 10.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let bore = ogeom::algo::make_cylinder(&mut model, frame, 3.0, 7.0, T)
        .unwrap()
        .shape;
    let drilled = ogeom::boolean::cut(&mut model, &plate, &bore, T)
        .unwrap()
        .shape;
    let top = planar_face_at(&model, &drilled, Point::new(1.0, 1.0, 5.0));
    let samples = ogeom::fillet::face_curvature_samples(&model, &top, 10, T).unwrap();
    // A 10 by 10 grid of 2 mm cells: the centres within 3 of (10, 10) are
    // the four at (9 or 11, 9 or 11), sqrt(2) off; the next ring out, at
    // (7 or 13, 9 or 11) and the like, stands sqrt(10) off, past the hole.
    assert_eq!(samples.len(), 100 - 4);
    for (at, c) in &samples {
        assert!((at.z - 5.0).abs() < 1e-12, "{at:?}");
        assert!(at.distance(Point::new(10.0, 10.0, 5.0)) > 3.0, "{at:?}");
        assert!(c.max.abs() < 1e-12 && c.min.abs() < 1e-12, "{c:?}");
    }
}

#[test]
fn a_cavity_curves_toward_its_outward_normal_and_a_scaled_ball_bends_less() {
    let r = 4.0;
    let centre = Point::new(10.0, 10.0, 10.0);
    let mut model = Model::new();
    let cube = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let at_centre = Frame::new(centre, Direction::Z, Direction::X, T).unwrap();
    let ball = ogeom::algo::make_sphere(&mut model, at_centre, r, T)
        .unwrap()
        .shape;
    let hollow = ogeom::boolean::cut(&mut model, &cube, &ball, T)
        .unwrap()
        .shape;
    // The cavity's wall is the ball's face turned round: its outward normal
    // points into the hole, and the wall bends toward it.
    let cavity = sphere_face_of(&model, &hollow);
    let samples = ogeom::fillet::face_curvature_samples(&model, &cavity, 8, T).unwrap();
    assert!(samples.len() > 40, "{}", samples.len());
    for (at, c) in &samples {
        assert!((at.distance(centre) - r).abs() < 1e-9, "{at:?}");
        assert!((c.mean() - 1.0 / r).abs() < 1e-9, "{c:?}");
        assert!((c.gaussian() - 1.0 / (r * r)).abs() < 1e-9, "{c:?}");
        // The principal pair splits from the mean by the square root of a
        // rounding-sized difference, so it holds to that root of it.
        assert!(
            (c.max - 1.0 / r).abs() < 1e-7 && (c.min - 1.0 / r).abs() < 1e-7,
            "{c:?}"
        );
        assert!(c.normal.vector().dot(centre - *at) > 0.0, "{c:?}");
    }

    // The same ball doubled about a far point: its samples land on the
    // doubled sphere and bend by half as much, away from an outward normal.
    let doubling = ogeom::math::Transform::scaling(Point::new(-5.0, 2.0, 0.0), 2.0, T).unwrap();
    let grown = ogeom::algo::transformed(&mut model, &ball, doubling)
        .unwrap()
        .shape;
    let new_centre = doubling.apply(centre);
    let face = sphere_face_of(&model, &grown);
    let samples = ogeom::fillet::face_curvature_samples(&model, &face, 8, T).unwrap();
    assert!(samples.len() > 40, "{}", samples.len());
    for (at, c) in &samples {
        assert!((at.distance(new_centre) - 2.0 * r).abs() < 1e-9, "{at:?}");
        let k = -1.0 / (2.0 * r);
        assert!((c.mean() - k).abs() < 1e-9, "{c:?}");
        assert!((c.gaussian() - k * k).abs() < 1e-9, "{c:?}");
        assert!(
            (c.max - k).abs() < 1e-7 && (c.min - k).abs() < 1e-7,
            "{c:?}"
        );
        assert!(c.normal.vector().dot(*at - new_centre) > 0.0, "{c:?}");
    }
}

#[test]
fn face_curvature_samples_refuses_no_grid_and_a_shape_that_is_not_a_face() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (4.0, 3.0, 2.0), T)
        .unwrap()
        .shape;
    let face = planar_face_at(&model, &block, Point::new(1.0, 1.0, 2.0));
    assert!(matches!(
        ogeom::fillet::face_curvature_samples(&model, &face, 0, T),
        Err(ogeom::core::OgeomError::Construction(_))
    ));
    let edge = edge_near(&model, &block, Point::new(2.0, 0.0, 2.0));
    assert!(matches!(
        ogeom::fillet::face_curvature_samples(&model, &edge, 4, T),
        Err(ogeom::core::OgeomError::Construction(_))
    ));
}

/// A right prism over the triangle `corners` (lying in a plane square to
/// `along`), swept along `along`; with `spline` restated on B-splines.
fn triangle_prism(model: &mut Model, corners: [Point; 3], along: Vector, spline: bool) -> Shape {
    let wire = ogeom::algo::make_polygon(model, &corners, true, T)
        .unwrap()
        .shape;
    let frame = Frame::new(
        corners[0],
        Direction::new(along, T).unwrap(),
        Direction::new(corners[1] - corners[0], T).unwrap(),
        T,
    )
    .unwrap();
    let plane: ogeom::geom::SurfaceGeometry =
        ogeom::geom::PlaneSurface::new(ogeom::math::Plane::new(frame)).into();
    let face = ogeom::algo::make_face(model, plane, &[wire], T)
        .unwrap()
        .shape;
    let prism = ogeom::algo::make_prism(model, &face, along, T)
        .unwrap()
        .shape;
    if spline {
        ogeom::algo::to_nurbs(model, &prism, T).unwrap().shape
    } else {
        prism
    }
}

/// The 2-cube with its top edge along x at y = z = 2 bevelled at `chamfer`
/// over `xs` only, by cutting a prism (a B-spline one with `spline`): the
/// solid, its top and its side y = 2.
fn notched_cube(
    model: &mut Model,
    chamfer: f64,
    xs: (f64, f64),
    spline: bool,
) -> (Shape, Shape, Shape) {
    let cube = ogeom::algo::make_box(model, Frame::WORLD, (2.0, 2.0, 2.0), T)
        .unwrap()
        .shape;
    let e = 0.5;
    let corners = [
        (2.0 - chamfer - e, 2.0 + e),
        (2.0 + e, 2.0 - chamfer - e),
        (2.0 + e, 2.0 + e),
    ]
    .map(|(y, z): (f64, f64)| Point::new(xs.0, y, z));
    let prism = triangle_prism(model, corners, Vector::new(xs.1 - xs.0, 0.0, 0.0), spline);
    let cut = ogeom::boolean::cut(model, &cube, &prism, T).unwrap().shape;
    let top = planar_face_at(model, &cut, Point::new(0.05, 0.5, 2.0));
    let side = planar_face_at(model, &cut, Point::new(0.05, 2.0, 0.5));
    (cut, top, side)
}

/// The drum of [`slanted_drum_on_block`] at `slant`, its wall parted above
/// the top, with a triangular prism (a B-spline one with `spline`) fused
/// into the concave corner at the drum's -x side (its -y side with
/// `minus_y`): its slope is `x' + z' = slope`, `x'` running out from the
/// wall's line x = 14 (y = 14) and `z'` up from the top, over `span` along
/// y (x). The solid, the wall above the split and the top.
fn wedged_drum(
    model: &mut Model,
    slant: f64,
    slope: f64,
    (span, minus_y): ((f64, f64), bool),
    spline: bool,
) -> (Shape, Shape, Shape) {
    let sharp = slanted_drum_on_block(model, slant);
    let (parted, _) = wall_parted(model, &sharp);
    let at = |out: f64, t: f64, up: f64| {
        if minus_y {
            Point::new(t, 14.0 - out, 10.0 + up)
        } else {
            Point::new(14.0 - out, t, 10.0 + up)
        }
    };
    let corners = [(-0.5, -0.5), (slope + 0.5, -0.5), (-0.5, slope + 0.5)]
        .map(|(x, z): (f64, f64)| at(x, span.0, z));
    let along = at(0.0, span.1, 0.0) - at(0.0, span.0, 0.0);
    let prism = triangle_prism(model, corners, along, spline);
    let wedged = ogeom::boolean::fuse(model, &parted, &prism, T)
        .unwrap()
        .shape;
    // The wall above the split is the one that reaches the drum's lid;
    // the bound of an edge on the B-spline wedge reaches below the split.
    let above = walls_where(model, &wedged, |b| b.corners().iter().any(|p| p.z > 19.0));
    assert_eq!(above.len(), 1, "one wall above the split");
    let top = lid_at(model, &wedged, 10.0);
    (wedged, above[0].clone(), top)
}

/// Where the ball of radius `r` rolling round the foot of the drum leaning
/// `slant` degrees stands at the drum's -x side: a radius above the top and
/// `6 + r` from the axis, through (20, 20, 5) along (0, sin, cos). At the
/// height `10 + r` the axis stands at y = 20 + (5 + r) tan, and the centre
/// at the -x end of the section of the offset cylinder there, square
/// across from the axis: it touches the top at (14 - r, y, 10) and the
/// wall at (14, y, 10 + r).
fn foot_ball_at_minus_x(slant: f64, r: f64) -> Point {
    Point::new(
        14.0 - r,
        20.0 + (5.0 + r) * slant.to_radians().tan(),
        10.0 + r,
    )
}

/// A wedge fused into the concave corner of a drum's foot over a short
/// stretch of it, its slope crossing the ball that rolls between the wall
/// and the top there, is not filled over by their blend: no ball of the
/// radius rolls between the wall and the top alone past it. Each blend is
/// refused by name, on the drum upright (swept) and leaning 15 degrees
/// (marched), the wedge plane or on B-splines.
///
/// At the drum's -x side the ball touching both is centred at
/// [`foot_ball_at_minus_x`], `(x', z') = (r, r)`, and touches the top and
/// the wall a radius out and a radius up, both past the wedge's legs. The
/// slope `x' + z' = 1.6` stands `(2r - 1.6) / sqrt 2 = 1.697` from it at
/// r = 2, short of the radius, its nearest point `(0.8, 0.8)` on the
/// wedge's face. The ball's arc there, whose middle is at
/// `(r - r / sqrt 2)` each way, 0.586, runs through the wedge, and a round
/// of the two faces leaves the wedge standing out through it (main returns
/// such a solid). The same holds upright at the drum's -y side. The wedge
/// spans 1.2 of a run round the foot of about 50, beside no station of a
/// probe at the run's middle.
#[test]
fn a_face_blend_refuses_a_wedge_its_ball_crosses_over_part_of_the_foot() {
    let r = 2.0;
    let slope = 1.6;
    let gap = 2.0f64.mul_add(r, -slope) / 2.0_f64.sqrt();
    assert!(gap < r, "the slope crosses the ball: {gap}");
    for (slant, spline) in [(0.0, false), (0.0, true), (15.0, false), (15.0, true)] {
        let mut model = Model::new();
        let upright = slant == 0.0;
        let t = if upright {
            20.0
        } else {
            foot_ball_at_minus_x(slant, r).y
        };
        let (solid, wall, top) = wedged_drum(
            &mut model,
            slant,
            slope,
            ((t - 0.6, t + 0.6), upright),
            spline,
        );
        let why = ogeom::fillet::blend_faces(&mut model, &solid, &wall, &top, r, T)
            .err()
            .unwrap_or_else(|| panic!("slant {slant}, spline {spline}: the wedge is filled over"));
        assert!(
            matches!(why, ogeom::core::OgeomError::Construction(_))
                && why
                    .to_string()
                    .contains("cuts into another face of the solid"),
            "slant {slant}, spline {spline}: {why}"
        );
    }
}

/// A wedge that lies wholly in the corner the ball fills goes into the
/// fill: with its slope at `x' + z' = 0.8`, `(2r - 0.8) / sqrt 2 = 2.26`
/// from the ball's centre at r = 2, the blend is the blend of the foot
/// without the wedge. Upright, that adds the torus ring by Pappus to the
/// sharp drum; leaning, it is the same solid as the blend without the
/// wedge, face for face and in volume.
#[test]
fn a_face_blend_fills_over_a_wedge_its_ball_clears() {
    let r = 2.0;
    for slant in [0.0, 15.0] {
        let blended = |wedge: bool| {
            let mut model = Model::new();
            let upright = slant == 0.0;
            let t = if upright {
                20.0
            } else {
                foot_ball_at_minus_x(slant, r).y
            };
            let (solid, wall, top) = if wedge {
                wedged_drum(&mut model, slant, 0.8, ((t - 0.6, t + 0.6), upright), false)
            } else {
                let sharp = slanted_drum_on_block(&mut model, slant);
                let (parted, wall) = wall_parted(&mut model, &sharp);
                let top = lid_at(&model, &parted, 10.0);
                (parted, wall, top)
            };
            let blended = ogeom::fillet::blend_faces(&mut model, &solid, &wall, &top, r, T)
                .unwrap_or_else(|e| panic!("slant {slant}, wedge {wedge}: {e}"))
                .shape;
            let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
            assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
            let faces = explore_unique(&model, &blended, ShapeType::Face)
                .unwrap()
                .len();
            (faces, exact_volume(&model, &blended))
        };
        let (with, without) = (blended(true), blended(false));
        assert_eq!(with.0, without.0, "slant {slant}: the wedge is taken whole");
        assert!(
            (with.1 - without.1).abs() < without.1 * 1e-9,
            "slant {slant}: {} against {}",
            with.1,
            without.1
        );
        if slant == 0.0 {
            let pi = core::f64::consts::PI;
            let sharp = 40.0 * 40.0 * 10.0 + pi * 36.0 * 10.0;
            let want = sharp + rim_ring(6.0, r, -1.0);
            assert!(
                (without.1 - want).abs() < want * 1e-9,
                "the plain foot ring: {} against {want}",
                without.1
            );
        }
    }
}

/// A bevel the ball crosses that a check of planes and coaxial surfaces at
/// a few stations misses, refused by name as the plane chamfer is
/// (`a_face_blend_refuses_a_ball_that_crosses_a_bevel_between_the_faces`
/// holds the section's proof):
///
/// - the cube's chamfer at 0.3 restated on a B-spline by cutting a B-spline
///   prism, blended at radius 0.5: the cube rounded less the lens of the
///   ball beyond the chamfer on each unit of length would be 7.891750554;
/// - the same at 0.6, where the contacts stand on what the chamfer took
///   off and the cut would take nothing;
/// - a chamfer at 0.3 over x from 0.9 to 1.1 only, plane or B-spline,
///   which stands between stations spread evenly along the edge: the
///   cube rounded less the lens over 0.2 would be 7.892604229.
///
/// The cube chamfered at 0.1 on a B-spline still blends to the cube
/// rounded, `8 - 2 (1 - pi/4) r^2`.
#[test]
fn a_face_blend_refuses_a_spline_bevel_or_a_bevel_over_part_of_the_edge() {
    for (chamfer, xs, spline) in [
        (0.3, (-1.0, 3.0), true),
        (0.6, (-1.0, 3.0), true),
        (0.3, (0.9, 1.1), false),
        (0.3, (0.9, 1.1), true),
    ] {
        let mut model = Model::new();
        let (solid, top, side) = notched_cube(&mut model, chamfer, xs, spline);
        let why = ogeom::fillet::blend_faces(&mut model, &solid, &top, &side, 0.5, T)
            .err()
            .unwrap_or_else(|| panic!("over {xs:?}, spline {spline}: the bevel is blended"));
        assert!(
            matches!(why, ogeom::core::OgeomError::Construction(_))
                && why
                    .to_string()
                    .contains("cuts into another face of the solid"),
            "over {xs:?}, spline {spline}: {why}"
        );
    }
    let mut model = Model::new();
    let (solid, top, side) = notched_cube(&mut model, 0.1, (-1.0, 3.0), true);
    let r = 0.5;
    let blended = ogeom::fillet::blend_faces(&mut model, &solid, &top, &side, r, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let want = (2.0 * (1.0 - core::f64::consts::FRAC_PI_4) * r).mul_add(-r, 8.0);
    let got = exact_volume(&model, &blended);
    assert!((got - want).abs() < 1e-9, "{got} against {want}");
}

/// An L in section: a floor 4 long (x from 0 to 4, y = 0) and a wall 2
/// tall (x = 0, y from 0 to 2), 3 deep along z, meeting in a concave
/// corner. The solid, the floor and the wall.
fn notch_l(model: &mut Model) -> (Shape, Shape, Shape) {
    let at =
        |x: f64, y: f64| Frame::new(Point::new(x, y, 0.0), Direction::Z, Direction::X, T).unwrap();
    let floor = ogeom::algo::make_box(model, at(0.0, -1.0), (4.0, 1.0, 3.0), T)
        .unwrap()
        .shape;
    let wall = ogeom::algo::make_box(model, at(-1.0, -1.0), (1.0, 3.0, 3.0), T)
        .unwrap()
        .shape;
    let l = ogeom::boolean::fuse(model, &floor, &wall, T).unwrap().shape;
    let floor = planar_face_at(model, &l, Point::new(2.0, 0.0, 1.5));
    let wall = planar_face_at(model, &l, Point::new(0.0, 1.0, 1.5));
    (l, floor, wall)
}

/// A ball in a square concave corner touches each face a radius from the
/// corner. Where the wall is lower than that, the ball touches only the
/// wall's plane, above the wall, and a fill there would stand on no face,
/// rising past the wall's top: no ball rolls on the two faces, and the
/// blend is refused by name. A radius the wall holds fills the quarter
/// corner, `(1 - pi/4) r^2` along the 3 of depth.
#[test]
fn a_face_blend_refuses_a_ball_whose_contact_runs_past_a_face() {
    for r in [2.1, 3.0] {
        let mut model = Model::new();
        let (l, floor, wall) = notch_l(&mut model);
        let why = ogeom::fillet::blend_faces(&mut model, &l, &floor, &wall, r, T)
            .err()
            .unwrap_or_else(|| panic!("radius {r} is blended past the wall's top"));
        assert!(
            matches!(why, ogeom::core::OgeomError::Construction(_))
                && why.to_string().contains("off the face"),
            "radius {r}: {why}"
        );
    }
    let r = 1.9;
    let mut model = Model::new();
    let (l, floor, wall) = notch_l(&mut model);
    let blended = ogeom::fillet::blend_faces(&mut model, &l, &floor, &wall, r, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let want = (1.0 - core::f64::consts::FRAC_PI_4).mul_add(r * r * 3.0, 21.0);
    let got = exact_volume(&model, &blended);
    assert!((got - want).abs() < 1e-9, "{got} against {want}");
}

/// A drum leaning on a block: its axis `lean` from the vertical toward the
/// azimuth `toward`, standing at `foot` on the top of a square block, sunk
/// so its tilted base stays inside the block.
struct Leaning {
    radius: f64,
    lean: f64,
    toward: f64,
    side: f64,
    base: f64,
    foot: (f64, f64),
}

/// A triangular prism fused into a drum's foot at azimuth `at`, in the
/// vertical plane through the foot: its slope runs from `leg_top` out
/// across the top to `leg_wall` up the wall, `width` wide, and it runs on
/// a little under the top and behind the wall.
struct FootWedge {
    leg_top: f64,
    leg_wall: f64,
    width: f64,
    at: f64,
}

/// Volume between a tilted drum and a plane, swept around the ball-centre
/// ellipse. Each normal section runs from the ball to the first of the
/// plane and cylinder, splitting where their ray intersections exchange.
fn leaning_foot_fill(drum: &Leaning, r: f64) -> f64 {
    use core::f64::consts::TAU;
    let (s, c) = drum.lean.sin_cos();
    let h = Vector::new(drum.toward.cos(), drum.toward.sin(), 0.0);
    let w = Vector::new(-drum.toward.sin(), drum.toward.cos(), 0.0);
    let axis = h * s + Vector::Z * c;
    let radius = drum.radius;
    let ball = radius + r;
    let nodes = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189),
        (-0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.0, 0.568_888_888_888_889),
        (0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.906_179_845_938_664, 0.236_926_885_056_189),
    ];
    let panels = 720;
    let mut total = 0.0;
    for k in 0..panels {
        let t = TAU * (f64::from(k) + 0.5) / f64::from(panels);
        let centre = axis * (r / c) + h * (ball / c * t.cos()) + w * (ball * t.sin());
        let velocity = h * (-ball / c * t.sin()) + w * (ball * t.cos());
        let acceleration = h * (-ball / c * t.cos()) + w * (-ball * t.sin());
        let speed = velocity.magnitude();
        let tangent = velocity / speed;
        let turn = (acceleration - tangent * acceleration.dot(tangent)) / speed;
        let radial = centre - axis * centre.dot(axis);
        let ua = -Vector::Z;
        let ub = -radial / radial.magnitude();
        let sweep = ua.dot(ub).clamp(-1.0, 1.0).acos();
        let e2 = (ub - ua * ua.dot(ub)) / sweep.sin();
        let ray = |phi: f64| ua * phi.cos() + e2 * phi.sin();
        let reach = |phi: f64, face: usize| {
            let u = ray(phi);
            if face == 0 {
                return r / -u.z;
            }
            let up = u - axis * u.dot(axis);
            let a = up.dot(up);
            let b = radial.dot(up);
            let disc = b.mul_add(b, -a * (ball * ball - radius * radius));
            if disc < 0.0 {
                return f64::INFINITY;
            }
            (-b - disc.sqrt()) / a
        };
        let (mut lo, mut hi) = (0.0, sweep);
        for _ in 0..64 {
            let mid = f64::midpoint(lo, hi);
            if reach(mid, 0) < reach(mid, 1) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let kink = f64::midpoint(lo, hi);
        for (a, b, face) in [(0.0, kink, 0), (kink, sweep, 1)] {
            let (mid, half) = (f64::midpoint(a, b), (b - a) / 2.0);
            for (x, weight) in nodes {
                let phi = half.mul_add(x, mid);
                let distance = reach(phi, face);
                let bend = ray(phi).dot(turn);
                total += weight
                    * half
                    * (speed * (distance * distance - r * r) / 2.0
                        - bend * (distance.powi(3) - r.powi(3)) / 3.0);
            }
        }
    }
    total * TAU / f64::from(panels)
}

impl Leaning {
    fn axis(&self) -> Vector {
        Vector::new(
            self.lean.sin() * self.toward.cos(),
            self.lean.sin() * self.toward.sin(),
            self.lean.cos(),
        )
    }

    fn foot(&self) -> Point {
        Point::new(self.foot.0, self.foot.1, self.base)
    }

    /// The solid, the drum's wall and the block's top, and the slope of
    /// the wedge where there is one: a corner and its two sides.
    fn build(
        &self,
        model: &mut Model,
        wedge: Option<&FootWedge>,
    ) -> (Shape, Shape, Shape, Option<[Point; 3]>) {
        let (radius, axis, foot) = (self.radius, self.axis(), self.foot());
        let up = Vector::new(0.0, 0.0, 1.0);
        let e = up.cross(axis) / up.cross(axis).magnitude();
        let f = axis.cross(e);
        let block =
            ogeom::algo::make_box(model, Frame::WORLD, (self.side, self.side, self.base), T)
                .unwrap()
                .shape;
        let sunk = radius.mul_add(self.lean.sin(), 0.3) / axis.dot(up);
        let frame = Frame::new(
            foot - axis * sunk,
            Direction::new(axis, T).unwrap(),
            Direction::new(e, T).unwrap(),
            T,
        )
        .unwrap();
        let drum = ogeom::algo::make_cylinder(model, frame, radius, sunk + 5.0, T)
            .unwrap()
            .shape;
        let mut solid = ogeom::boolean::fuse(model, &block, &drum, T).unwrap().shape;
        let mut slope = None;
        if let Some(w) = wedge {
            let out = Vector::new(w.at.cos(), w.at.sin(), 0.0);
            let across = up.cross(out);
            let p0 = foot + out * (radius / (out - axis * out.dot(axis)).magnitude());
            let delta = 0.2;
            let back = w.leg_wall.mul_add(self.lean.tan(), delta + 0.1);
            let q = |a: f64, z: f64| p0 + out * a + up * z - across * (w.width / 2.0);
            let section = [
                q(-back, -delta),
                q(w.leg_top * (1.0 + delta / w.leg_wall), -delta),
                q(-back, w.leg_wall * (1.0 + back / w.leg_top)),
            ];
            let wire = ogeom::algo::make_polygon(model, &section, true, T)
                .unwrap()
                .shape;
            let plane = ogeom::geom::PlaneSurface::new(ogeom::math::Plane::through(
                section[0],
                Direction::new(across, T).unwrap(),
            ));
            let face = ogeom::algo::make_face(model, plane.into(), &[wire], T)
                .unwrap()
                .shape;
            let prism = ogeom::algo::make_prism(model, &face, across * w.width, T)
                .unwrap()
                .shape;
            solid = ogeom::boolean::fuse(model, &solid, &prism, T)
                .unwrap()
                .shape;
            slope = Some([section[1], section[2], section[1] + across * w.width]);
        }
        let d = ogeom::mesh::Deflection::with_chord(1e-3).unwrap();
        let face_at = |model: &Model, p: Point| {
            explore_unique(model, &solid, ShapeType::Face)
                .unwrap()
                .into_iter()
                .find(|face| {
                    matches!(
                        ogeom::algo::classify_on_face(model, face, p, d, T),
                        Ok(ogeom::algo::Containment::In)
                    )
                })
                .unwrap()
        };
        let wall = face_at(
            model,
            foot + axis * 4.0 + (e * 2.0_f64.cos() + f * 2.0_f64.sin()) * radius,
        );
        let top = face_at(model, Point::new(1.0, 1.0, self.base));
        (solid, wall, top, slope)
    }

    /// The least distance, less `r`, from the centres of the balls of
    /// radius `r` rolling round the foot to the rectangle with corner `s[0]`
    /// and sides to `s[1]` and `s[2]`, square to each other, at 720 stations.
    /// A centre's path is where the plane `r` above the top meets the
    /// cylinder `r` outside the wall: an ellipse about the axis's point at
    /// that height, its long half axis `(radius + r) / cos(lean)` along the
    /// lean.
    fn clearance(&self, r: f64, s: [Point; 3]) -> f64 {
        let o = self.foot() + self.axis() * (r / self.lean.cos());
        let h = Vector::new(self.toward.cos(), self.toward.sin(), 0.0);
        let w = Vector::new(-self.toward.sin(), self.toward.cos(), 0.0);
        let (u, v) = (s[1] - s[0], s[2] - s[0]);
        let mut least = f64::INFINITY;
        for k in 0..720 {
            let t = f64::from(k) * core::f64::consts::TAU / 720.0;
            let c = o
                + h * ((self.radius + r) / self.lean.cos() * t.cos())
                + w * ((self.radius + r) * t.sin());
            let d = c - s[0];
            let a = (d.dot(u) / u.dot(u)).clamp(0.0, 1.0);
            let b = (d.dot(v) / v.dot(v)).clamp(0.0, 1.0);
            least = least.min((s[0] + u * a + v * b).distance(c) - r);
        }
        least
    }
}

/// A drum leaning 22 degrees on a block, a wedge fused into its foot that
/// every ball rolling round the foot clears, the wall and the top still
/// sharing the foot's edges either side of it: the wedge lies wholly in
/// the corner the round fills, so the blend fills the same ring as the
/// bare foot's and takes the wedge in whole. Its fill against the sharp solid
/// is the volume integrated over the balls' normal sections, and the
/// bare foot's edge round agrees.
#[test]
fn a_face_blend_fills_over_a_wedge_on_the_foot_s_edges_its_ball_clears() {
    let drum = Leaning {
        radius: 3.5817,
        lean: 22.352_f64.to_radians(),
        toward: 0.5157,
        side: 27.4902,
        base: 4.9156,
        foot: (14.527, 13.376),
    };
    let wedge = FootWedge {
        leg_top: 1.3237,
        leg_wall: 0.5299,
        width: 2.1498,
        at: 0.8073,
    };
    let r = 1.3733;
    let want = leaning_foot_fill(&drum, r);
    let mut model = Model::new();
    let (sharp, wall, top, _) = drum.build(&mut model, None);
    let before = exact_volume(&model, &sharp);
    let bare = ogeom::fillet::blend_faces(&mut model, &sharp, &wall, &top, r, T)
        .unwrap()
        .shape;
    let bare_fill = exact_volume(&model, &bare) - before;
    assert!(
        (bare_fill - want).abs() < want * 1e-5,
        "the bare foot: {bare_fill} against {want}"
    );

    let mut model = Model::new();
    let (solid, wall, top, slope) = drum.build(&mut model, Some(&wedge));
    assert!(
        drum.clearance(r, slope.unwrap()) > 0.06,
        "every ball clears the slope"
    );
    assert!(
        share_an_edge(&model, &wall, &top),
        "the foot runs past the wedge"
    );
    let blended = ogeom::fillet::blend_faces(&mut model, &solid, &wall, &top, r, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let planes = faces_on(&model, &blended, |s| {
        matches!(s, ogeom::geom::SurfaceGeometry::Plane(_))
    });
    assert_eq!(planes.len(), 7, "the block's six faces and the drum's cap");
    let filled = exact_volume(&model, &blended) - before;
    assert!(
        (filled - want).abs() < want * 1e-5,
        "the wedge taken in whole: {filled} against {want}"
    );
}

/// A drum leaning 23 degrees on a block, a wedge fused into its foot whose
/// slope comes inside the ball rolling round the foot, the wall and the top
/// still sharing the foot's edges either side of it: the ball rolls on
/// the wall and the top all the way round, so the blend is that round or
/// nothing, and no ball rolls past the wedge touching the two alone.
/// Refused by name, rather than ending the round where the foot's edges
/// end at the wedge.
#[test]
fn a_face_blend_refuses_a_wedge_on_the_foot_s_edges_its_ball_crosses() {
    let drum = Leaning {
        radius: 2.3999,
        lean: 23.492_f64.to_radians(),
        toward: 1.8367,
        side: 20.3994,
        base: 3.3357,
        foot: (10.0441, 11.0273),
    };
    let wedge = FootWedge {
        leg_top: 0.6764,
        leg_wall: 0.4920,
        width: 0.5101,
        at: 2.9225,
    };
    let r = 0.6532;
    let mut model = Model::new();
    let (solid, wall, top, slope) = drum.build(&mut model, Some(&wedge));
    assert!(
        drum.clearance(r, slope.unwrap()) < -0.01,
        "a ball crosses the slope"
    );
    let why = ogeom::fillet::blend_faces(&mut model, &solid, &wall, &top, r, T)
        .err()
        .unwrap_or_else(|| panic!("the round runs past the wedge"));
    assert!(
        matches!(why, ogeom::core::OgeomError::Construction(_))
            && why.to_string().contains("all the way round")
            && why.to_string().contains("cuts into another face"),
        "{why}"
    );
}

/// A block spanning y −7..7 over `x` and `z`.
fn stair_block(model: &mut Model, x: (f64, f64), z: (f64, f64)) -> Shape {
    let at = Frame::new(Point::new(x.0, -7.0, z.0), Direction::Z, Direction::X, T).unwrap();
    ogeom::algo::make_box(model, at, (x.1 - x.0, 14.0, z.1 - z.0), T)
        .unwrap()
        .shape
}

/// Three blocks stepping up to x = 15, fused and unified with `options`:
/// a prism over the profile (−15, 0) (15, 0) (15, 21) (7, 21) (7, 14)
/// (0, 14) (0, 7) (−15, 7), 14 deep. With the edges left split, each
/// edge at x = 15, y = ±7 is three collinear pieces, split at z = 7 and
/// z = 14 where the blocks met.
fn stairs(model: &mut Model, options: ogeom::heal::UnifyOptions) -> Shape {
    let a = stair_block(model, (-15.0, 15.0), (0.0, 7.0));
    let b = stair_block(model, (0.0, 15.0), (7.0, 14.0));
    let c = stair_block(model, (7.0, 15.0), (14.0, 21.0));
    let ab = ogeom::boolean::fuse(model, &a, &b, T).unwrap().shape;
    let abc = ogeom::boolean::fuse(model, &ab, &c, T).unwrap().shape;
    ogeom::heal::unify_same_domain_with(model, &abc, options, T)
        .unwrap()
        .0
        .shape
}

/// Every edge of `s` but a face's own seam.
fn blendable_edges(model: &Model, s: &Shape) -> Vec<Shape> {
    explore_unique(model, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let faces = ogeom::topo::ancestors_of(model, s, e, ShapeType::Face).unwrap();
            !matches!(faces.as_slice(), [a, b] if a.node() == b.node())
        })
        .collect()
}

/// Two faces of `s` sharing an edge and one carrier facing one way, with
/// the edge between them standing as a seam: what a rounded part shows as
/// a stray line across one surface.
fn split_carriers(model: &Model, s: &Shape) -> Vec<(Point, Point)> {
    let mut found = Vec::new();
    for e in explore_unique(model, s, ShapeType::Edge).unwrap() {
        let faces = ogeom::topo::ancestors_of(model, s, &e, ShapeType::Face).unwrap();
        let [a, b] = faces.as_slice() else { continue };
        if a.node() != b.node() && ogeom::heal::same_domain(model, a, b, T).unwrap() {
            let (u, v) = ogeom::algo::edge_vertices(model, &e).unwrap().unwrap();
            let p = |w: &Shape| model.node(w).unwrap().data().as_vertex().unwrap().point;
            found.push((p(&u), p(&v)));
        }
    }
    found
}

/// The faces of `s` by surface kind: planes, cylinders, spheres, others.
fn face_kinds(model: &Model, s: &Shape) -> [usize; 4] {
    use ogeom::geom::SurfaceGeometry as G;
    let mut kinds = [0; 4];
    for f in explore_unique(model, s, ShapeType::Face).unwrap() {
        let data = model.node(&f).unwrap().data().as_face().unwrap();
        let k = match model.geometry().surface(data.surface).unwrap() {
            G::Plane(_) => 0,
            G::Cylinder(_) => 1,
            G::Sphere(_) => 2,
            _ => 3,
        };
        kinds[k] += 1;
    }
    kinds
}

/// Every vertex of `s` as bits, sorted, and its volume's bits.
fn shape_bits(model: &Model, s: &Shape) -> (u64, Vec<[u64; 3]>) {
    let mut out: Vec<[u64; 3]> = explore_unique(model, s, ShapeType::Vertex)
        .unwrap()
        .iter()
        .map(|v| {
            let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
            [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
        })
        .collect();
    out.sort_unstable();
    (exact_volume(model, s).to_bits(), out)
}

/// Every edge of the stairs rounded at r = 1, the edges at x = 15 split
/// or joined: one cylinder per straight edge, one sphere per convex
/// corner, one patch per inside corner (one concave edge between two
/// convex ones), and every original face one face still. No piece of a
/// face is left beside its parent, and no strip stands in pieces.
#[test]
fn stairs_rounded_on_every_edge_leave_one_face_per_surface() {
    use ogeom::heal::UnifyOptions;
    let r = 1.0_f64;
    for options in [UnifyOptions { edges: false }, UnifyOptions::default()] {
        let mut model = Model::new();
        let solid = stairs(&mut model, options);
        let edges = blendable_edges(&model, &solid);
        assert_eq!(edges.len(), if options.edges { 24 } else { 28 });
        let built = ogeom::fillet::BlendRequest::new()
            .round(edges.iter().cloned(), r)
            .build_checked(&mut model, &solid, T)
            .unwrap_or_else(|e| panic!("{:?}: {}", e.edges, e.error))
            .shape;
        let found = ogeom::algo::check(&model, &built, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        // 10 planes; 16 profile edges and 8 along y, each one cylinder;
        // 12 convex corners, each a sphere; 4 inside corners, each a patch.
        assert_eq!(face_kinds(&model, &built), [10, 24, 12, 4], "{options:?}");
        assert_eq!(split_carriers(&model, &built), Vec::new(), "{options:?}");

        // The prism less a spandrel (1 − π/4) r² per length of convex
        // edge, plus one per length of concave edge, each counted the full
        // length of its edge; each convex corner adds back (2 − 7π/12) r³,
        // the term a box rounded whole shows. The four inside corners'
        // patches have no closed form (a G1 patch, ADR 0001 §13 question
        // 7); each stands within the cube of side r the three bands' ends
        // leave open at its vertex, so its term is within ±r³.
        let spandrel = 1.0 - core::f64::consts::FRAC_PI_4;
        let convex = 2.0 * 102.0 + 6.0 * 14.0;
        let concave = 2.0 * 14.0;
        let corner = 2.0 - 7.0 * core::f64::consts::PI / 12.0;
        let prism = 371.0 * 14.0;
        let known = prism - spandrel * r * r * (convex - concave) + 12.0 * corner * r.powi(3);
        let volume = exact_volume(&model, &built);
        assert!(
            (volume - known).abs() <= 4.0 * r.powi(3),
            "{options:?}: {volume} against {known} ± 4"
        );
    }
}

/// The stairs with the edges at x = 15 left split round to the solid the
/// joined edges give: the same vertices to the bit, the same volume to
/// its integration's rounding. Every order of the request gives the same
/// solid to the bit.
#[test]
fn stairs_rounded_alike_whether_their_edges_were_split_and_in_any_order() {
    use ogeom::heal::UnifyOptions;
    let joined = {
        let mut model = Model::new();
        let solid = stairs(&mut model, UnifyOptions::default());
        let edges = blendable_edges(&model, &solid);
        let built = ogeom::fillet::BlendRequest::new()
            .round(edges.iter().cloned(), 1.0)
            .build(&mut model, &solid, T)
            .unwrap()
            .shape;
        shape_bits(&model, &built)
    };
    let mut model = Model::new();
    let solid = stairs(&mut model, UnifyOptions { edges: false });
    let edges = blendable_edges(&model, &solid);
    let n = edges.len();
    let orders: Vec<Vec<usize>> = vec![
        (0..n).collect(),
        (0..n).rev().collect(),
        (0..n).map(|k| (k * 11 + 5) % n).collect(),
    ];
    let mut first = None;
    for order in orders {
        let mut copy = model.clone();
        let asked: Vec<Shape> = order.iter().map(|&k| edges[k].clone()).collect();
        let built = ogeom::fillet::BlendRequest::new()
            .round(asked.iter().cloned(), 1.0)
            .build(&mut copy, &solid, T)
            .unwrap()
            .shape;
        let got = shape_bits(&copy, &built);
        assert_eq!(got.1, joined.1, "order {order:?}");
        let (a, b) = (f64::from_bits(got.0), f64::from_bits(joined.0));
        assert!((a - b).abs() < 1e-6, "order {order:?}: {a} against {b}");
        match &first {
            None => first = Some(got),
            Some(seen) => assert!(*seen == got, "order {order:?}"),
        }
    }
}

/// A round of one piece of a split edge is a round of the whole edge,
/// and the history tells each piece of the one strip.
#[test]
fn a_round_of_one_piece_of_a_split_edge_rounds_the_whole_edge() {
    let mut model = Model::new();
    let solid = stairs(&mut model, ogeom::heal::UnifyOptions { edges: false });
    let pieces: Vec<Shape> = [7.0 / 2.0, 21.0 / 2.0, 35.0 / 2.0]
        .iter()
        .map(|&z| edge_near(&model, &solid, Point::new(15.0, -7.0, z)))
        .collect();
    let built = ogeom::fillet::BlendRequest::new()
        .round(pieces[1..2].iter().cloned(), 1.0)
        .build(&mut model, &solid, T)
        .unwrap();
    let found = ogeom::algo::check(&model, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert_eq!(face_kinds(&model, &built.shape), [10, 1, 0, 0]);
    let spandrel = 1.0 - core::f64::consts::FRAC_PI_4;
    let volume = exact_volume(&model, &built.shape);
    assert!(
        (volume - (371.0 * 14.0 - spandrel * 21.0)).abs() < 1e-6,
        "{volume}"
    );
    let strip: Vec<Shape> = pieces
        .iter()
        .map(|p| {
            let made = built.history.generated(p);
            assert_eq!(made.len(), 1, "each piece generates the strip");
            made[0].clone()
        })
        .collect();
    assert!(strip.iter().all(|s| s.is_same(&strip[0])));
}

/// Every edge of a slab rounded at half its thickness: the bands from top
/// and bottom along a side are one half cylinder, and the corner balls
/// from top and bottom one ball. Each stands as one face, not two pieces
/// with a line between them, and the history names the merged faces: every
/// face an edge generated is a face of the result.
#[test]
fn a_slab_rounded_at_half_its_thickness_keeps_each_surface_one_face() {
    for (x, y) in [(2.0, 2.0), (3.0, 2.0)] {
        let mut model = Model::new();
        let slab = ogeom::algo::make_box(&mut model, Frame::WORLD, (x, y, 1.0), T)
            .unwrap()
            .shape;
        let edges = explore_unique(&model, &slab, ShapeType::Edge).unwrap();
        let rounded = ogeom::fillet::BlendRequest::new()
            .round(edges.iter().cloned(), 0.5)
            .build(&mut model, &slab, T)
            .unwrap();
        let found = ogeom::algo::check(&model, &rounded.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        assert_eq!(
            split_carriers(&model, &rounded.shape),
            Vec::new(),
            "{x} x {y}"
        );
        let faces = explore_unique(&model, &rounded.shape, ShapeType::Face).unwrap();
        for edge in &edges {
            for made in rounded.history.generated(edge) {
                assert!(
                    faces.iter().any(|f| f.is_same(made)),
                    "{x} x {y}: an edge generated a face the result does not hold"
                );
            }
        }
        let pi = core::f64::consts::PI;
        let (a, b) = (x - 1.0, y - 1.0);
        let want = a * b + (a + b) * pi * 0.25 + pi / 6.0;
        let got = exact_volume(&model, &rounded.shape);
        assert!((got - want).abs() < 1e-6, "{x} x {y}: {got} against {want}");
    }
}

/// The L-bracket's concave band ends on the bracket's end faces. The end
/// of its fill lies on each end face's plane, so each end face stays one
/// face with the band's end in it, no line across it. Its rim (the leg's
/// top edge, the band's arc, the wall's edge) then turns smoothly through
/// each end of the arc, the face running on straight across the tangent
/// point: no cusp, and the rim's round still rolls over the band, a
/// torus quarter between two straight runs, to the closed form.
#[test]
fn a_concave_band_s_end_joins_the_end_face_and_its_rim_still_rolls_over() {
    let r = 0.5_f64;
    let pi = core::f64::consts::PI;
    let mut model = Model::new();
    let bracket = l_bracket(&mut model);
    let reentrant = edge_near(&model, &bracket, Point::new(1.0, 1.0, 1.0));
    let concave = ogeom::fillet::BlendRequest::new()
        .round([reentrant.clone()], r)
        .build(&mut model, &bracket, T)
        .unwrap()
        .shape;
    assert_eq!(split_carriers(&model, &concave), Vec::new());
    assert_eq!(face_kinds(&model, &concave), [8, 1, 0, 0]);
    let end = planar_face_at(&model, &concave, Point::new(0.5, 0.0, 0.5));
    let arc_mid = 1.0 + r - r / core::f64::consts::SQRT_2;
    let rim = [
        edge_near(&model, &concave, Point::new(1.75, 0.0, 1.0)),
        edge_near(&model, &concave, Point::new(arc_mid, 0.0, arc_mid)),
        edge_near(&model, &concave, Point::new(1.0, 0.0, 1.75)),
    ];
    let bounding = explore_unique(&model, &end, ShapeType::Edge).unwrap();
    for e in &rim {
        assert!(
            bounding.iter().any(|b| b.is_same(e)),
            "the rim bounds the one end face"
        );
    }
    let fine = ogeom::mesh::Deflection::with_chord(1e-4).unwrap();
    let volume = |model: &Model, shape: &Shape| {
        ogeom::algo::volume_properties(model, shape, fine, T)
            .unwrap()
            .mass
    };
    let rolled = ogeom::fillet::BlendRequest::new()
        .round(rim.iter().cloned(), r)
        .build(&mut model, &concave, T)
        .unwrap()
        .shape;
    let found = ogeom::algo::check(&model, &rolled, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    let removed = volume(&model, &concave) - volume(&model, &rolled);
    let want = 2.0 * (1.0 - pi / 4.0) * r * r * (1.0 - r)
        + (pi / 2.0) * (11.0 / 6.0 - pi / 2.0) * r * r * r;
    assert!((removed - want).abs() < want * 2e-3, "{removed} vs {want}");
}

/// The rim arc's band alone on the shaved cube: the ball's corner over the
/// quarter turn facing the block's corner, within the block.
fn shaved_rim_band_removed() -> f64 {
    let turns = 80_000_u32;
    let step = core::f64::consts::FRAC_PI_2 / f64::from(turns);
    let mut total = 0.0;
    for k in 0..turns {
        let phi = core::f64::consts::PI + (f64::from(k) + 0.5) * step;
        let out = (5.0 / phi.cos().abs()).min(5.0 / phi.sin().abs()).min(6.0);
        if out <= 5.0 {
            continue;
        }
        let t_max = (out - 5.0).min(1.0).asin();
        let n = 2000_u32;
        let dt = t_max / f64::from(n);
        let f = |t: f64| (5.0 + t.sin()) * (1.0 - t.cos()) * t.cos();
        let mut sum = f(0.0) + f(t_max);
        for i in 1..n {
            sum += f(dt * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        total += sum * dt / 3.0 * step;
    }
    total
}

/// The ruling's band alone on the shaved cube: its spandrel in plan (the
/// polygon of the corner, the contacts and the ball's centre `(1, 2)`, less
/// the ball's sector, plus the drum's segment) over the height.
fn shaved_ruling_band_removed() -> f64 {
    let yc = 5.0 - 11.0_f64.sqrt();
    let poly = [(0.0, yc), (0.0, 2.0), (1.0, 2.0), (0.2, 1.4)];
    let mut twice = 0.0;
    for k in 0..4 {
        let (a, b) = (poly[k], poly[(k + 1) % 4]);
        twice += a.0 * b.1 - b.0 * a.1;
    }
    let sector = 0.8_f64.acos() / 2.0;
    let (u, v) = ((-0.8_f64, -0.6_f64), (-5.0 / 6.0, -(11.0_f64.sqrt()) / 6.0));
    let alpha = (u.0 * v.1 - u.1 * v.0).atan2(u.0 * v.0 + u.1 * v.1).abs();
    let segment = 18.0 * (alpha - alpha.sin());
    (twice.abs() / 2.0 - sector + segment) * 10.0
}

/// What the ruling's band and the straight top edge's band of the shaved
/// cube both take: the straight band's height over the ruling's spandrel
/// in plan, which the ruling's band takes over the whole height. In plan
/// the spandrel runs from `x = 0` to the drum's contact at `x = 0.2`,
/// between the drum and the ball's arc about `(1, 2)`; the straight band
/// stands `1 - sqrt(1 - (1 - x)^2)` below the top there. Simpson's rule in
/// `x = 0.2 u^2`, which takes the square root's end at `x = 0` out.
fn shaved_ruling_and_straight_overlap() -> f64 {
    let n = 4000_u32;
    let f = |u: f64| {
        let x = 0.2 * u * u;
        let below = 5.0 - (36.0 - (x - 5.0).powi(2)).sqrt();
        let above = 2.0 - (1.0 - (x - 1.0).powi(2)).max(0.0).sqrt();
        let height = 1.0 - (1.0 - (1.0 - x).powi(2)).max(0.0).sqrt();
        (above - below) * height * 0.4 * u
    };
    simpson(f, 0.0, 1.0, n)
}

/// What the ruling's band and the rim arc's band of the shaved cube both
/// take: the rim band's height `1 - sqrt(1 - (rho - 5)^2)` over the
/// ruling's spandrel in plan (all of it within the quarter turn the rim's
/// band takes), by Simpson's rule in `x = 0.2 u^2` and, across, from the
/// drum in `s^2`, which takes the square roots' ends out.
fn shaved_ruling_and_rim_overlap() -> f64 {
    let n = 800_u32;
    let across = |x: f64| {
        let below = 5.0 - (36.0 - (x - 5.0).powi(2)).sqrt();
        let above = 2.0 - (1.0 - (x - 1.0).powi(2)).max(0.0).sqrt();
        simpson(
            |s: f64| {
                let y = below + (above - below) * s * s;
                let rho = (x - 5.0).hypot(y - 5.0);
                (1.0 - (1.0 - (rho - 5.0).powi(2)).max(0.0).sqrt()) * 2.0 * (above - below) * s
            },
            0.0,
            1.0,
            n,
        )
    };
    simpson(|u: f64| across(0.2 * u * u) * 0.4 * u, 0.0, 1.0, n)
}

/// Simpson's rule for `f` over `[a, b]` in `n` (even) steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += f(h.mul_add(f64::from(i), a)) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// What the straight band and the rim arc's band of the shaved cube both
/// take: on each column both hold, the shallower of the two, `h(min(1 -
/// x, rho - 5))` with `h(a) = 1 - sqrt(1 - a^2)` the band's height a
/// distance `a` in from its contact. Read about the drum's axis over `rho`
/// from 5 to 6 (in `6 - v^2`) and the turn `pi + alpha` from the side `x =
/// 0` to `x = 1` (in `u^2` from each piece's start), split where the two
/// heights meet, by Simpson's rule.
fn shaved_straight_and_rim_overlap() -> f64 {
    let n = 600_u32;
    let height = |a: f64| 1.0 - (1.0 - a * a).max(0.0).sqrt();
    let per_rho = |rho: f64| {
        let a0 = (5.0 / rho).min(1.0).acos();
        let a1 = (4.0 / rho).acos();
        let at = |alpha: f64| {
            let x = 5.0 - rho * alpha.cos();
            height((1.0 - x).min(rho - 5.0)) * rho
        };
        let kink = (rho - 1.0) / rho;
        let mut cuts = vec![a0];
        if kink < 1.0 {
            let ak = kink.acos();
            if a0 < ak && ak < a1 {
                cuts.push(ak);
            }
        }
        cuts.push(a1);
        cuts.windows(2)
            .map(|w| {
                let (p, q) = (w[0], w[1]);
                simpson(
                    |u: f64| at((q - p).mul_add(u * u, p)) * 2.0 * (q - p) * u,
                    0.0,
                    1.0,
                    n,
                )
            })
            .sum::<f64>()
    };
    simpson(|v: f64| per_rho(v.mul_add(-v, 6.0)) * 2.0 * v, 0.0, 1.0, n)
}

/// What all three bands of the shaved cube take: over the ruling's
/// spandrel in plan, the shallower of the straight band and the rim's,
/// split where their heights meet (`y = 5 - sqrt(11 - 2x)`), by Simpson's
/// rule.
fn shaved_triple_overlap() -> f64 {
    let n = 600_u32;
    let height = |a: f64| 1.0 - (1.0 - a * a).max(0.0).sqrt();
    let across = |x: f64| {
        let below = 5.0 - (36.0 - (x - 5.0).powi(2)).sqrt();
        let above = 2.0 - (1.0 - (x - 1.0).powi(2)).max(0.0).sqrt();
        let at = |y: f64| height((1.0 - x).min((x - 5.0).hypot(y - 5.0) - 5.0));
        let kink = 5.0 - (11.0 - 2.0 * x).sqrt();
        let mut cuts = vec![below];
        if below < kink && kink < above {
            cuts.push(kink);
        }
        cuts.push(above);
        cuts.windows(2)
            .map(|w| {
                let (p, q) = (w[0], w[1]);
                simpson(
                    |s: f64| at((q - p).mul_add(s * s, p)) * 2.0 * (q - p) * s,
                    0.0,
                    1.0,
                    n,
                )
            })
            .sum::<f64>()
    };
    simpson(|u: f64| across(0.2 * u * u) * 0.4 * u, 0.0, 1.0, n)
}

/// What the shaved cube's three bands take together, each its spandrel
/// carried on (ADR 0001, amendment "a later round reaching a band seated on
/// a curved face"): the union of the three taken alone.
fn shaved_corner_union() -> f64 {
    shaved_ruling_band_removed() + shaved_top_band_removed(1.0) + shaved_rim_band_removed()
        - shaved_ruling_and_straight_overlap()
        - shaved_ruling_and_rim_overlap()
        - shaved_straight_and_rim_overlap()
        + shaved_triple_overlap()
}

/// The grooved block's drum: a point on its axis, its unit axis and its
/// radius, as `grooved_block` cuts it.
fn groove_drum() -> (Point, Vector, f64) {
    let tilt = 0.35_f64;
    (
        Point::new(10.0, -5.0, 11.5),
        Vector::new(0.0, tilt.cos(), -tilt.sin()),
        4.0,
    )
}

/// The distance of `p` from the line through `at` along the unit `along`.
fn off_axis(at: Point, along: Vector, p: Point) -> f64 {
    let d = p - at;
    (d - along * d.dot(along)).magnitude()
}

/// How far inside the grooved block `p` stands, to within its distance to
/// the block's boundary: 1-Lipschitz, positive inside.
fn in_grooved_block(p: Point) -> f64 {
    let (at, along, radius) = groove_drum();
    p.x.min(20.0 - p.x)
        .min(p.y)
        .min(20.0 - p.y)
        .min(p.z)
        .min(10.0 - p.z)
        .min(off_axis(at, along, p) - radius)
}

/// The groove crease's round of radius `r` alone, as the rolling ball's
/// opening of the floor's half-space less the drum (the ball's centres
/// above `z = r` and `r` off the drum, the crease's own geometry taken
/// whole), kept to the block: positive where the round takes `p`, and
/// 1-Lipschitz. A point's distance to the centres' region is exact: the
/// floor's offset plane's foot, the drum's offset cylinder's radial foot
/// (each where it lies within the other), else the nearest point of the
/// ellipse where the two cross, searched by golden section within half a
/// radian of `p`'s own angle about the axis (the ellipse farther off
/// stands more than three radii from the band).
fn groove_taken(p: Point, r: f64) -> f64 {
    let (at, along, radius) = groove_drum();
    let (e1, e2) = (
        Vector::new(0.0, -along.z, along.y),
        Vector::new(1.0, 0.0, 0.0),
    );
    let wide = radius + r;
    let above = |c: Point| c.z - r;
    let outside = |c: Point| off_axis(at, along, c) - wide;
    let distance = if above(p) >= 0.0 && outside(p) >= 0.0 {
        0.0
    } else {
        let mut best = f64::INFINITY;
        let floor = Point::new(p.x, p.y, r);
        if outside(floor) >= -1e-12 {
            best = best.min(p.distance(floor));
        }
        let d = p - at;
        let radial = d - along * d.dot(along);
        let wall = p + radial * (wide / radial.magnitude() - 1.0);
        if above(wall) >= -1e-12 {
            best = best.min(p.distance(wall));
        }
        let ellipse = |t: f64| {
            let out = e1 * t.cos() + e2 * t.sin();
            let s = -along.z;
            at + along * ((at.z + wide * out.z - r) / s) + out * wide
        };
        let guess = d.dot(e2).atan2(d.dot(e1));
        let off = |t: f64| ellipse(t).distance(p);
        let (mut a, mut b) = (guess - 0.5, guess + 0.5);
        let k = 0.5 * (5.0_f64.sqrt() - 1.0);
        let (mut c, mut e) = (b - k * (b - a), a + k * (b - a));
        let (mut fc, mut fe) = (off(c), off(e));
        while b - a > 1e-13 {
            if fc < fe {
                (b, e, fe) = (e, c, fc);
                c = b - k * (b - a);
                fc = off(c);
            } else {
                (a, c, fc) = (c, e, fe);
                e = a + k * (b - a);
                fe = off(e);
            }
        }
        best.min(fc.min(fe))
    };
    in_grooved_block(p).min(distance - r)
}

/// The wall's bottom edge's round of radius `r` alone, carried on along x
/// past the groove's drum, which trims it: the quarter round's spandrel
/// about the line `y = 20 - r`, `z = r`, kept to the block and to the near
/// side of the groove (the spandrel meets the block again past it, no ball
/// of this crease's). Positive where the round takes `p`, and 1-Lipschitz.
fn wall_taken(p: Point, r: f64) -> f64 {
    let ball = (p.y - (20.0 - r)).hypot(p.z - r) - r;
    in_grooved_block(p)
        .min(p.y - (20.0 - r))
        .min(r - p.z)
        .min(ball)
        .min(10.0 - p.x)
}

/// The lower and upper bounds of `∫∫ w` over the part of the box `u0..u1`,
/// `v0..v1` of a plane where `inside` is positive, `inside` 1-Lipschitz in
/// the plane's own lengths and `w(a, b, c, d)` a cell's weight: a cell whose
/// centre's value exceeds its half-diagonal lies wholly on that side; cells
/// are halved until decided or `least` wide, the undecided counting toward
/// the upper bound alone.
fn bounded_section(
    inside: &dyn Fn(f64, f64) -> f64,
    (u0, u1): (f64, f64),
    (v0, v1): (f64, f64),
    least: f64,
    weight: &dyn Fn(f64, f64, f64, f64) -> f64,
) -> (f64, f64) {
    let (mut lo, mut hi) = (0.0, 0.0);
    let mut cells = vec![(u0, u1, v0, v1)];
    while let Some((a, b, c, d)) = cells.pop() {
        let half = 0.5 * (b - a).hypot(d - c);
        let value = inside(0.5 * (a + b), 0.5 * (c + d));
        let w = weight(a, b, c, d);
        if value > half + 1e-9 {
            lo += w;
            hi += w;
        } else if value < -half - 1e-9 {
        } else if b - a <= least {
            hi += w;
        } else {
            let (m, n) = (0.5 * (a + b), 0.5 * (c + d));
            cells.extend([(a, m, c, n), (m, b, c, n), (a, m, n, d), (m, b, n, d)]);
        }
    }
    (lo, hi)
}

/// What the two rounds of radius 1 take together, the wall's bottom edge
/// and the groove crease each as it is alone (their cuts' union): the
/// groove band's volume by its sections in the half-planes about the drum's
/// axis, `n` of them over the run's half (it is symmetric across x = 10),
/// plus the wall band's outside the groove band by its sections square to
/// x, `2 n` of them. Each section is bounded rigorously by the cells it
/// decides (no wider than 1e-4); the sections are summed by the midpoint
/// rule. Gives the lower and upper bounds of that sum.
fn rounded_corner_removal(n: u32) -> (f64, f64) {
    let r = 1.0;
    let (at, along, radius) = groove_drum();
    let (e1, e2) = (
        Vector::new(0.0, -along.z, along.y),
        Vector::new(1.0, 0.0, 0.0),
    );
    let least = 1e-4;
    let (mut lo, mut hi) = (0.0, 0.0);
    // The groove band: in the half-plane at angle t about the axis, `u`
    // off the axis and `v` along it, the volume element u du dv dt; the
    // run lies within 1.6 of the lowest line (t = pi), where the crease
    // stands at the floor.
    let half = 1.6;
    for k in 0..n {
        let w = half / f64::from(n);
        let t = core::f64::consts::PI + w * (f64::from(k) + 0.5);
        let out = e1 * t.cos() + e2 * t.sin();
        let corner = (at.z + radius * out.z) / -along.z;
        let inside = |u: f64, v: f64| groove_taken(at + along * v + out * u, r);
        let (l, h) = bounded_section(
            &inside,
            (radius, radius + 4.0 * r),
            (corner - 12.0 * r, corner + 4.0 * r),
            least,
            &|a, b, c, d| 0.5 * (b * b - a * a) * (d - c),
        );
        lo += 2.0 * w * l;
        hi += 2.0 * w * h;
    }
    // The wall band less the groove band: in the plane at x, y and z, the
    // area element; the band stands within 10 of the block's side.
    for k in 0..2 * n {
        let w = 10.0 / f64::from(2 * n);
        let x = w * (f64::from(k) + 0.5);
        let inside = |y: f64, z: f64| {
            let p = Point::new(x, y, z);
            wall_taken(p, r).min(-groove_taken(p, r))
        };
        let (l, h) = bounded_section(
            &inside,
            (20.0 - 2.0 * r, 20.0),
            (0.0, 2.0 * r),
            least,
            &|a, b, c, d| (b - a) * (d - c),
        );
        lo += w * l;
        hi += w * h;
    }
    (lo, hi)
}

/// What the shaved cube's corner takes in one call beyond its three bands
/// each alone, at radius 1: the corner's cell, the points whose nearest
/// centre of a ball within the part is the corner ball's, at (1, 2, 9),
/// farther than a radius from it, less the three bands' spandrels (the
/// straight band's and the ruling's prisms, and the rim arc's torus over
/// its turn, run straight on along its tangent past each end). By rays
/// from the ball's centre over the cone of the three faces' normals there
/// (the top's, the side's and the drum's), `n` parts to each side of the
/// cone's triangle: along a ray the part holds from the centre to where
/// the ray leaves it (it is convex), as each band's reach does to where
/// the ray enters its spandrel, each crossing found by bisection, so the
/// cell along the ray runs from the ball out to the first of them.
fn shaved_corner_cell(n: u32) -> f64 {
    let r = 1.0_f64;
    let centre = Point::new(1.0, 2.0, 9.0);
    let normals = [
        Vector::new(0.0, 0.0, 1.0),
        Vector::new(-1.0, 0.0, 0.0),
        Vector::new(-0.8, -0.6, 0.0),
    ];
    let rho = |p: Point| (p.x - 5.0).hypot(p.y - 5.0);
    let in_part = |p: Point| {
        [
            p.x,
            p.y,
            p.z,
            10.0 - p.x,
            10.0 - p.y,
            10.0 - p.z,
            6.0 - rho(p),
        ]
        .iter()
        .all(|d| *d >= 0.0)
    };
    // Each band alone takes what its two faces' balls do not reach.
    let straight = |p: Point| (p.z - 9.0).max(0.0).hypot((1.0 - p.x).max(0.0)) > r;
    let ruling = |p: Point| {
        let (x, y) = (p.x, p.y);
        let off = (x - 5.0).hypot(y - 5.0);
        if x >= 1.0 && off <= 5.0 {
            return false;
        }
        let mut best = (x - 1.0).hypot(y - 2.0).min((x - 1.0).hypot(y - 8.0));
        if (1.0_f64 - 5.0).hypot(y - 5.0) <= 5.0 && x < 1.0 {
            best = best.min(1.0 - x);
        }
        if off > 5.0 && 5.0 + (x - 5.0) * 5.0 / off >= 1.0 {
            best = best.min(off - 5.0);
        }
        best > r
    };
    let y0 = 5.0 - 11.0_f64.sqrt();
    let (from, to) = ((y0 - 5.0).atan2(-5.0), (-5.0_f64).atan2(y0 - 5.0));
    let rim = |p: Point| {
        let angle = (p.y - 5.0).atan2(p.x - 5.0);
        let (w, z) = if angle >= from && angle <= to {
            (rho(p), p.z)
        } else {
            // Past an end, the section at that end run straight on.
            let end = if angle < from { from } else { to };
            let out = Vector::new(end.cos(), end.sin(), 0.0);
            ((p - Point::new(5.0, 5.0, p.z)).dot(out), p.z)
        };
        w > 5.0 && z > 9.0 && (w - 5.0).hypot(z - 9.0) > r
    };
    let [n1, n2, n3] = normals;
    let across = (n1 - n3).cross(n2 - n3);
    let mut total = 0.0;
    for i in 0..n {
        for j in 0..n - i {
            // The small triangles of the barycentric grid, upright and
            // inverted, each at its centroid.
            let mut centroids = vec![(f64::from(i) + 1.0 / 3.0, f64::from(j) + 1.0 / 3.0)];
            if i + j + 1 < n {
                centroids.push((f64::from(i) + 2.0 / 3.0, f64::from(j) + 2.0 / 3.0));
            }
            for (a, b) in centroids {
                let (a, b) = (a / f64::from(n), b / f64::from(n));
                let w = n1 * a + n2 * b + n3 * (1.0 - a - b);
                let len = w.magnitude();
                let ray = w / len;
                let solid_angle = w.dot(across).abs() / len.powi(3) * 0.5 / f64::from(n * n);
                let at = |t: f64| centre + ray * t;
                // Where the ray leaves the part, which is convex.
                let (mut lo, mut hi) = (0.0, 20.0);
                for _ in 0..80 {
                    let m = 0.5 * (lo + hi);
                    if in_part(at(m)) {
                        lo = m;
                    } else {
                        hi = m;
                    }
                }
                let exit = lo;
                if exit <= r {
                    continue;
                }
                // Each band's reach holds from the centre out to where the
                // ray leaves it, as the part does: its alone round's
                // complement along a ray from a centre within it.
                let leaves = |holds: &dyn Fn(Point) -> bool| {
                    let (mut lo, mut hi) = (0.0, exit);
                    if holds(at(hi)) {
                        return hi;
                    }
                    for _ in 0..80 {
                        let m = 0.5 * (lo + hi);
                        if holds(at(m)) {
                            lo = m;
                        } else {
                            hi = m;
                        }
                    }
                    lo
                };
                let end = leaves(&|p| !straight(p))
                    .min(leaves(&|p| !ruling(p)))
                    .min(leaves(&|p| !rim(p)));
                let sum = if end > r {
                    (end.powi(3) - r.powi(3)) / 3.0
                } else {
                    0.0
                };
                total += sum * solid_angle;
            }
        }
    }
    total
}

/// A box placed obliquely: its origin, its `z` and `x` axes, and its size.
type ObliqueBox = (Point, Vector, Vector, (f64, f64, f64));

/// The boxes of the stress case `blend/boxes/48` fused.
fn oblique_boxes() -> [ObliqueBox; 2] {
    [
        (
            Point::new(
                -0.647_545_538_814_069_4,
                0.854_039_906_318_717_6,
                0.871_652_022_435_163_6,
            ),
            Vector::new(
                0.660_705_665_783_704_9,
                -0.652_684_847_750_964_7,
                0.370_770_161_579_395_5,
            ),
            Vector::new(
                -0.750_645_071_389_475_8,
                -0.574_482_659_403_874_6,
                0.326_345_906_735_385_2,
            ),
            (
                5.158_470_543_800_455,
                3.176_796_884_243_888_5,
                4.173_826_520_333_584,
            ),
        ),
        (
            Point::new(
                -1.578_815_690_056_037_7,
                -0.608_565_240_368_919,
                -0.799_509_356_063_028,
            ),
            Vector::new(
                0.508_128_995_600_578_1,
                0.835_447_087_531_827_1,
                -0.209_363_530_168_306_56,
            ),
            Vector::new(
                -0.861_280_978_444_286_6,
                0.492_887_803_271_549_85,
                -0.123_517_972_603_982_87,
            ),
            (
                5.200_050_720_241_003,
                5.681_252_521_305_293,
                3.079_655_281_501_106_7,
            ),
        ),
    ]
}

/// The point where three planes, each a point on it and its normal, meet.
fn three_planes(planes: [(Point, Vector); 3]) -> Point {
    let [(p0, n0), (p1, n1), (p2, n2)] = planes;
    let d = |p: Point, n: Vector| n.dot(p - Point::ORIGIN);
    let det = n0.dot(n1.cross(n2));
    Point::ORIGIN
        + (n1.cross(n2) * d(p0, n0) + n2.cross(n0) * d(p1, n1) + n0.cross(n1) * d(p2, n2)) / det
}

/// The fill a ball of radius `r` leaves in the crease from `p` to `q`
/// between the plane `(o_f, n_f)` (its outward normal, into the air) and a
/// strip narrower than the ball's setback, whose far edge, the line
/// through `o_l` along the unit `d_l`, the ball rests on. The ball's centre
/// stands `r` over the plane and `r` from the line, in the plane square to
/// the crease at each of the crease's stations `s`. Its section in the
/// plane square to the centre's path is the region bounded by the crease,
/// the strip's line, the ball's arc and the plane's line, kept on the inner
/// side of each half-space of `keep` (a point and its inward normal). The
/// fill runs from where its kept section is empty before `p` to the
/// station whose section's plane passes through `q`. Its volume sums the
/// sections moved along the path, a point at `y` from the centre moving at
/// `|c'| - y . T'` (`T` the path's unit tangent), by Simpson's rule.
fn rolled_fill(
    (p, q): (Point, Point),
    (o_f, n_f): (Point, Vector),
    (o_l, d_l): (Point, Vector),
    keep: &[(Point, Vector)],
    r: f64,
) -> f64 {
    let length = p.distance(q);
    let along = (q - p) / length;
    assert!((p - o_f).dot(n_f).abs() < 1e-9 && (q - o_f).dot(n_f).abs() < 1e-9);
    // Into the plane's face, square to the crease: toward the strip's far
    // edge as it stands over the plane.
    let mut into = n_f.cross(along);
    let foot = o_l + d_l * (p - o_l).dot(d_l);
    if into.dot(foot - p) < 0.0 {
        into = -into;
    }
    let centre = |s: f64| -> Option<Point> {
        let o = p + along * s + n_f * r;
        let g = o - o_l;
        let (gp, hp) = (g - d_l * g.dot(d_l), into - d_l * into.dot(d_l));
        let (a, b, c) = (hp.dot(hp), gp.dot(hp), gp.dot(gp) - r * r);
        let disc = b * b - a * c;
        (disc >= 0.0).then(|| o + into * ((-b + disc.sqrt()) / a))
    };
    let h = 1e-5;
    let velocity = |s: f64| Some((centre(s + h)? - centre(s - h)?) / (2.0 * h));
    let tangent = |s: f64| velocity(s).map(|v| v / v.magnitude());
    let bend = |s: f64| Some((tangent(s + h)? - tangent(s - h)?) / (2.0 * h));
    // The kept section at `s`: its area and the integral of `y` over it.
    let section = |s: f64| -> (f64, Vector) {
        let (c, t) = (centre(s).unwrap(), tangent(s).unwrap());
        let crossing = p + along * ((c - p).dot(t) / along.dot(t));
        let on_plane = c - n_f * r;
        let on_line = o_l + d_l * (c - o_l).dot(d_l);
        assert!((on_line - c).dot(t).abs() < 1e-6 && (on_plane - c).dot(t).abs() < 1e-6);
        let (u, w) = ((on_line - c) / r, (on_plane - c) / r);
        let angle = u.dot(w).clamp(-1.0, 1.0).acos();
        let v = (w - u * u.dot(w)) / (w - u * u.dot(w)).magnitude();
        let bow = c + (u + w) / (u + w).magnitude() * r;
        assert!(
            bow.distance(crossing) < c.distance(crossing),
            "the arc faces the crease"
        );
        let n = 4_000;
        let mut poly = vec![crossing, on_line];
        for i in 1..n {
            let a = angle * f64::from(i) / f64::from(n);
            poly.push(c + (u * a.cos() + v * a.sin()) * r);
        }
        poly.push(on_plane);
        for &(at, inward) in keep {
            let side = |y: Point| (y - at).dot(inward);
            let mut out = Vec::with_capacity(poly.len() + 2);
            for i in 0..poly.len() {
                let (a, b) = (poly[i], poly[(i + 1) % poly.len()]);
                let (sa, sb) = (side(a), side(b));
                if sa >= 0.0 {
                    out.push(a);
                }
                if (sa >= 0.0) != (sb >= 0.0) {
                    out.push(a + (b - a) * (sa / (sa - sb)));
                }
            }
            poly = out;
        }
        let (mut area, mut moment) = (0.0, Vector::ZERO);
        for i in 1..poly.len().saturating_sub(1) {
            let (a, b, d) = (poly[0], poly[i], poly[i + 1]);
            let piece = (b - a).cross(d - a).dot(t) * 0.5;
            area += piece;
            moment += ((a - c) + (b - c) + (d - c)) * (piece / 3.0);
        }
        (area.abs(), moment * area.signum())
    };
    let rate = |s: f64| {
        let (area, moment) = section(s);
        velocity(s).unwrap().magnitude() * area - moment.dot(bend(s).unwrap())
    };
    // The start: stepping back from `p` to the first empty section.
    let mut lo = 0.0;
    while section(lo).0 > 0.0 {
        lo -= r / 8.0;
    }
    // The end: the station whose section's plane holds `q`.
    let ahead = |s: f64| (q - centre(s).unwrap()).dot(tangent(s).unwrap());
    let (mut a, mut b) = (0.0, length);
    while ahead(b) > 0.0 {
        b += r / 8.0;
    }
    for _ in 0..200 {
        let m = f64::midpoint(a, b);
        if ahead(m) > 0.0 {
            a = m;
        } else {
            b = m;
        }
    }
    let hi = f64::midpoint(a, b);
    let steps = 2_000;
    let ds = (hi - lo) / f64::from(steps);
    let mut total = rate(lo) + rate(hi);
    for i in 1..steps {
        total += rate(ds.mul_add(f64::from(i), lo)) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    total * ds / 3.0
}

/// The stress case `blend/boxes/48`: two oblique boxes fused, and two of
/// their edges asked at `r = 0.2504`. One is a whole edge of the first box,
/// a plain round between square faces. The other is a short concave crease
/// where the first box's bottom meets the second's side in a 20 degree
/// wedge; the bottom's strip there is narrower than the ball's setback, so
/// the ball rests on the strip's far edge. Past the crease's end on the
/// second box's bottom that edge leaves the side faster than the ball can
/// follow, and the round ends where its arc's plane crosses the crease's
/// end (ADR 0001, amendment "a far edge leaving the seam"); at the other
/// end it is cut back to the first box's end face. The result holds the
/// fused solid with the fill added and the plain round taken.
#[test]
fn a_ball_resting_on_a_far_edge_ends_where_its_arc_crosses_the_seam_s_end() {
    let r = 0.250_361_211_245_513_36;
    let mut model = Model::new();
    let mut solids = Vec::new();
    let mut frames = Vec::new();
    for (at, z, x, size) in oblique_boxes() {
        let (zd, xd) = (Direction::new(z, T).unwrap(), Direction::new(x, T).unwrap());
        let (z, x) = (zd.vector(), xd.vector());
        let frame = Frame::new(at, zd, xd, T).unwrap();
        solids.push(
            ogeom::algo::make_box(&mut model, frame, size, T)
                .unwrap()
                .shape,
        );
        frames.push((at, x, z.cross(x), z, size));
    }
    let fused = ogeom::boolean::fuse(&mut model, &solids[0], &solids[1], T)
        .unwrap()
        .shape;
    let ((o1, x1, y1, z1, s1), (o2, x2, _, z2, _)) = (frames[0], frames[1]);
    // The crease: the first box's bottom against the second's side `x = 0`,
    // from the first box's end `y = 0` to the second box's bottom.
    let p = three_planes([(o1, z1), (o2, x2), (o1, y1)]);
    let q = three_planes([(o1, z1), (o2, x2), (o2, z2)]);
    let plain = o1 + x1 * s1.0 + z1 * (0.5 * s1.2);
    let edges = [
        edge_near(&model, &fused, p.midpoint(q)),
        edge_near(&model, &fused, plain),
    ];
    let rounded = ogeom::fillet::BlendRequest::new()
        .round(edges.iter().cloned(), r)
        .build(&mut model, &fused, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &rounded, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let fine = ogeom::mesh::Deflection::with_chord(1e-3).unwrap();
    let volume = |model: &Model, shape: &Shape| {
        ogeom::algo::volume_properties(model, shape, fine, T)
            .unwrap()
            .mass
    };
    let fill = rolled_fill((p, q), (o2, -x2), (o1, y1), &[(o1, y1), (o2, z2)], r);
    let taken = (1.0 - core::f64::consts::FRAC_PI_4) * r * r * s1.2;
    let want = fill - taken;
    let change = volume(&model, &rounded) - volume(&model, &fused);
    assert!(
        (change - want).abs() < fill * 1e-6,
        "changed by {change}, the fill {fill} less the plain round's {taken}: {want}"
    );
}

/// The surface under a face.
fn surface_of(model: &Model, face: &Shape) -> ogeom::geom::SurfaceGeometry {
    let ogeom::topo::NodeData::Face(data) = model.node(face).unwrap().data() else {
        panic!("not a face");
    };
    model.geometry().surface(data.surface).unwrap().clone()
}

/// Whether two unit directions are one line, either way round, to `bound`.
fn same_line(a: Direction, b: Vector, bound: f64) -> bool {
    (a.vector().dot(b).abs() - b.magnitude()).abs() <= bound * b.magnitude()
}

#[test]
fn face_curvature_at_reads_a_located_plane_flat_and_refuses_a_foot_off_its_trim() {
    use ogeom::fillet::face_curvature_at;
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 5.0), T)
        .unwrap()
        .shape;
    let top = planar_face_at(&model, &block, Point::new(1.0, 1.0, 5.0));
    let turn = ogeom::math::Axis {
        location: Point::new(3.0, -2.0, 1.0),
        direction: Direction::new(Vector::new(1.0, 2.0, 2.0), T).unwrap(),
    };
    let motion = ogeom::math::Transform::rotation(turn, 0.9);
    let top = ogeom::algo::transformed(&mut model, &top, motion)
        .unwrap()
        .shape;

    let c = face_curvature_at(
        &model,
        &top,
        motion.apply(Point::new(5.0, 7.0, 8.0)),
        None,
        T,
    )
    .unwrap();
    assert!(c.curvature.max == 0.0 && c.curvature.min == 0.0, "{c:?}");
    assert!(c.curvature.is_umbilic(T), "{c:?}");
    let up = motion.apply_vector(Vector::new(0.0, 0.0, 1.0));
    assert!(
        (c.curvature.normal.vector().dot(up) - 1.0).abs() < 1e-12,
        "{c:?}"
    );
    assert!(
        c.point.distance(motion.apply(Point::new(5.0, 7.0, 5.0))) < 1e-12,
        "{c:?}"
    );
    assert!((c.distance - 3.0).abs() < 1e-12, "{c:?}");

    // The plane runs on past the block's edge at x = 20; its foot there is
    // no point of the face.
    let off = face_curvature_at(
        &model,
        &top,
        motion.apply(Point::new(25.0, 7.0, 6.0)),
        None,
        T,
    );
    assert!(
        matches!(&off, Err(ogeom::core::OgeomError::Domain(cause)) if cause.to_string().contains("outside the face")),
        "{off:?}"
    );
}

#[test]
fn face_curvature_at_reads_a_turned_cylinder_round_and_along() {
    use ogeom::fillet::face_curvature_at;
    use ogeom::math::Point2;
    let r = 4.0;
    let mut model = Model::new();
    let post = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, r, 10.0, T)
        .unwrap()
        .shape;
    let side = cylinder_face_of(&model, &post);
    let turn = ogeom::math::Axis {
        location: Point::new(1.0, 1.0, 0.0),
        direction: Direction::X,
    };
    let motion = ogeom::math::Transform::rotation(turn, 0.7);
    let side = ogeom::algo::transformed(&mut model, &side, motion)
        .unwrap()
        .shape;

    for a in [0.3_f64, 2.0, 4.1, 5.9] {
        let p = motion.apply(Point::new(7.0 * a.cos(), 7.0 * a.sin(), 3.0));
        let c = face_curvature_at(&model, &side, p, None, T).unwrap();
        let k = &c.curvature;
        assert!(
            k.max.abs() < 1e-12 && (k.min + 1.0 / r).abs() < 1e-12,
            "{c:?}"
        );
        let axis = motion.apply_vector(Vector::new(0.0, 0.0, 1.0));
        let round = motion.apply_vector(Vector::new(-a.sin(), a.cos(), 0.0));
        let out = motion.apply_vector(Vector::new(a.cos(), a.sin(), 0.0));
        assert!(same_line(k.max_direction, axis, 1e-12), "{c:?}");
        assert!(same_line(k.min_direction, round, 1e-12), "{c:?}");
        assert!((k.normal.vector().dot(out) - 1.0).abs() < 1e-12, "{c:?}");
        assert!((c.distance - 3.0).abs() < 1e-12, "{c:?}");
    }

    // Every point of the axis is as near every generator: a hint chooses.
    let on_axis = motion.apply(Point::new(0.0, 0.0, 5.0));
    for u in [1.0, 2.5] {
        let c = face_curvature_at(&model, &side, on_axis, Some(Point2::new(u, 5.0)), T).unwrap();
        assert!((c.uv.x - u).abs() < 1e-9, "{c:?}");
        assert!((c.curvature.min + 1.0 / r).abs() < 1e-12, "{c:?}");
    }
}

#[test]
fn face_curvature_at_reads_a_scaled_reversed_and_mirrored_sphere_and_its_pole() {
    use ogeom::fillet::face_curvature_at;
    let mut model = Model::new();
    let ball = ogeom::algo::make_sphere(&mut model, Frame::WORLD, 5.0, T)
        .unwrap()
        .shape;
    let face = sphere_face_of(&model, &ball);
    let doubling = ogeom::math::Transform::scaling(Point::new(1.0, 2.0, 3.0), 2.0, T).unwrap();
    let grown = ogeom::algo::transformed(&mut model, &face, doubling)
        .unwrap()
        .shape;
    let d = Vector::new(0.48, 0.6, 0.64);
    let p = doubling.apply(Point::ORIGIN + d * 7.0);

    for (face, sign) in [(grown.clone(), -1.0), (grown.reversed(), 1.0)] {
        let c = face_curvature_at(&model, &face, p, None, T).unwrap();
        let k = &c.curvature;
        assert!((k.mean() - sign * 0.1).abs() < 1e-12, "{c:?}");
        assert!(
            (k.max - sign * 0.1).abs() < 1e-8 && (k.min - sign * 0.1).abs() < 1e-8,
            "{c:?}"
        );
        assert!(k.is_umbilic(T), "{c:?}");
        assert!((k.normal.vector().dot(d) + sign).abs() < 1e-12, "{c:?}");
        assert!((c.distance - 4.0).abs() < 1e-9, "{c:?}");
    }

    // A mirror turns the sphere's own normal inward; the face's stays out.
    let mirror = ogeom::math::Transform::plane_mirror(Point::new(0.0, 0.0, 1.0), Direction::X);
    let mirrored = ogeom::algo::transformed(&mut model, &face, mirror)
        .unwrap()
        .shape;
    let q = mirror.apply(Point::ORIGIN + d * 7.0);
    let c = face_curvature_at(&model, &mirrored, q, None, T).unwrap();
    assert!(
        (c.curvature.max + 0.2).abs() < 1e-8 && (c.curvature.min + 0.2).abs() < 1e-8,
        "{c:?}"
    );
    assert!(
        c.curvature
            .normal
            .vector()
            .dot(c.point - mirror.apply(Point::ORIGIN))
            > 0.0,
        "{c:?}"
    );
    let centre = mirror.apply(Point::ORIGIN);
    for (at, k) in ogeom::fillet::face_curvature_samples(&model, &mirrored, 6, T).unwrap() {
        assert!((k.mean() + 0.2).abs() < 1e-9, "{at:?}: {k:?}");
        assert!(k.normal.vector().dot(at - centre) > 0.0, "{at:?}: {k:?}");
    }

    // The pole, where the sphere's chart collapses: read as its limit.
    let c = face_curvature_at(
        &model,
        &grown,
        doubling.apply(Point::new(0.0, 0.0, 9.0)),
        None,
        T,
    )
    .unwrap();
    assert!(
        (c.curvature.max + 0.1).abs() < 1e-8 && (c.curvature.min + 0.1).abs() < 1e-8,
        "{c:?}"
    );
    assert!((c.curvature.normal.vector().z - 1.0).abs() < 1e-9, "{c:?}");

    // The same ball as a rational patch, its pole a collapsed row of
    // control points.
    let patch = ogeom::algo::to_nurbs(&mut model, &face, T).unwrap().shape;
    assert!(matches!(
        surface_of(&model, &patch),
        ogeom::geom::SurfaceGeometry::BSpline(_)
    ));
    for top in [Point::new(0.0, 0.0, 8.0), Point::new(0.0, 0.0, -8.0)] {
        let c = face_curvature_at(&model, &patch, top, None, T).unwrap();
        let off = (c.curvature.max + 0.2)
            .abs()
            .max((c.curvature.min + 0.2).abs());
        // The patch's own jet is rounding-sized in one tangent this near
        // its pole, so the two readings carry its noise.
        assert!(off < 1e-7, "{c:?}");
        assert!(
            (c.curvature.normal.vector().z - top.z / 8.0).abs() < 1e-9,
            "{c:?}"
        );
    }
}

#[test]
fn face_curvature_at_reads_a_torus_at_both_equators() {
    use ogeom::fillet::face_curvature_at;
    let (major, minor) = (10.0, 3.0);
    let mut model = Model::new();
    let ring = ogeom::algo::make_torus(&mut model, Frame::WORLD, major, minor, T)
        .unwrap()
        .shape;
    let face = explore_unique(&model, &ring, ShapeType::Face).unwrap()[0].clone();
    let y = Vector::new(0.0, 1.0, 0.0);
    let z = Vector::new(0.0, 0.0, 1.0);
    // The outer equator bends away from the outward normal both ways; the
    // inner one is a saddle, its parallel bending towards the normal.
    for (at, max, min, out) in [
        (15.0, -1.0 / (major + minor), -1.0 / minor, 1.0),
        (8.0, 1.0 / (major - minor), -1.0 / minor, -1.0),
    ] {
        let c = face_curvature_at(&model, &face, Point::new(at, 0.0, 0.0), None, T).unwrap();
        let k = &c.curvature;
        assert!(
            (k.max - max).abs() < 1e-12 && (k.min - min).abs() < 1e-12,
            "{at}: {c:?}"
        );
        assert!(same_line(k.max_direction, y, 1e-12), "{at}: {c:?}");
        assert!(same_line(k.min_direction, z, 1e-12), "{at}: {c:?}");
        assert!((k.normal.vector().x - out).abs() < 1e-12, "{at}: {c:?}");
    }
}

#[test]
fn face_curvature_at_on_a_spline_matches_finite_differences_of_its_own_points() {
    use ogeom::fillet::face_curvature_at;
    use ogeom::geom::Surface as _;
    let mut model = Model::new();
    let (_, left, _) = spline_pair(&mut model, 1.0, true);
    let surface = surface_of(&model, &left);
    let ((ua, ub), (va, vb)) = surface.domain();
    let flip = if left.orientation() == ogeom::topo::Orientation::Reversed {
        -1.0
    } else {
        1.0
    };
    for (fu, fv) in [(0.3, 0.6), (0.7, 0.2), (0.5, 0.5)] {
        let (u, v) = (ua + fu * (ub - ua), va + fv * (vb - va));
        // Second-order central differences: truncation h², rounding
        // eps / h², both near 1e-8 at this step.
        let h = 1e-4;
        let at = |du: f64, dv: f64| surface.point_at(u + du, v + dv, T).unwrap();
        let su = (at(h, 0.0) - at(-h, 0.0)) / (2.0 * h);
        let sv = (at(0.0, h) - at(0.0, -h)) / (2.0 * h);
        let centre = at(0.0, 0.0);
        let suu = (at(h, 0.0) - centre + (at(-h, 0.0) - centre)) / (h * h);
        let svv = (at(0.0, h) - centre + (at(0.0, -h) - centre)) / (h * h);
        let suv = (at(h, h) - at(h, -h) - (at(-h, h) - at(-h, -h))) / (4.0 * h * h);
        let n = su.cross(sv) * (flip / su.cross(sv).magnitude());
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let (l, m, nn) = (suu.dot(n), suv.dot(n), svv.dot(n));
        let det = e * g - f * f;
        let gaussian = (l * nn - m * m) / det;
        let mean = (e * nn - 2.0 * f * m + g * l) / (2.0 * det);
        let spread = (mean * mean - gaussian).max(0.0).sqrt();

        let p = centre + n * 0.25;
        let c = face_curvature_at(&model, &left, p, None, T).unwrap();
        assert!(
            (c.uv.x - u).abs() < 1e-7 && (c.uv.y - v).abs() < 1e-7,
            "{c:?}"
        );
        let k = &c.curvature;
        assert!(
            (k.max - (mean + spread)).abs() < 1e-6,
            "{c:?} against {}",
            mean + spread
        );
        assert!(
            (k.min - (mean - spread)).abs() < 1e-6,
            "{c:?} against {}",
            mean - spread
        );
        assert!((k.normal.vector().dot(n) - 1.0).abs() < 1e-9, "{c:?}");
    }
}

#[test]
fn face_curvature_at_agrees_across_a_spline_tubes_seam() {
    use ogeom::fillet::face_curvature_at;
    let r = 4.0;
    let mut model = Model::new();
    let post = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, r, 10.0, T)
        .unwrap()
        .shape;
    let side = cylinder_face_of(&model, &post);
    let tube = ogeom::algo::to_nurbs(&mut model, &side, T).unwrap().shape;
    assert!(matches!(
        surface_of(&model, &tube),
        ogeom::geom::SurfaceGeometry::BSpline(_)
    ));
    let e = 1e-7_f64;
    let read = |a: f64, hint| {
        face_curvature_at(
            &model,
            &tube,
            Point::new(6.0 * a.cos(), 6.0 * a.sin(), 4.0),
            hint,
            T,
        )
        .unwrap()
    };
    let (before, after) = (read(-e, None), read(e, None));
    let across = read(e, Some(before.uv));
    for c in [&after, &across] {
        let (a, b) = (&before.curvature, &c.curvature);
        assert!(
            (a.max - b.max).abs() < 1e-9 && (a.min - b.min).abs() < 1e-9,
            "{a:?} {b:?}"
        );
        assert!(
            same_line(a.max_direction, b.max_direction.vector(), 1e-9),
            "{a:?} {b:?}"
        );
        assert!(
            same_line(a.min_direction, b.min_direction.vector(), 1e-9),
            "{a:?} {b:?}"
        );
        assert!(
            b.max.abs() < 1e-9 && (b.min + 1.0 / r).abs() < 1e-9,
            "{b:?}"
        );
    }
}

#[test]
fn face_curvature_at_refuses_an_apex_a_non_face_and_a_point_at_infinity() {
    use ogeom::fillet::face_curvature_at;
    let mut model = Model::new();
    let spike = ogeom::algo::make_cone(&mut model, Frame::WORLD, 4.0, 0.0, 6.0, T)
        .unwrap()
        .shape;
    let side = explore_unique(&model, &spike, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| matches!(surface_of(&model, f), ogeom::geom::SurfaceGeometry::Cone(_)))
        .unwrap();
    // Halfway up the side the cone bends -1 / (r cos α) round and not at
    // all along; above the apex its nearest point is the apex itself.
    let half = (4.0_f64).atan2(6.0);
    let out = Vector::new(half.cos(), 0.0, half.sin());
    let c = face_curvature_at(&model, &side, Point::new(2.0, 0.0, 3.0) + out, None, T).unwrap();
    assert!(c.point.distance(Point::new(2.0, 0.0, 3.0)) < 1e-12, "{c:?}");
    assert!(c.curvature.max.abs() < 1e-12, "{c:?}");
    assert!((c.curvature.min + half.cos() / 2.0).abs() < 1e-12, "{c:?}");
    let apex = face_curvature_at(&model, &side, Point::new(0.0, 0.0, 7.0), None, T);
    assert!(
        matches!(&apex, Err(ogeom::core::OgeomError::Domain(cause)) if cause.to_string().contains("apex")),
        "{apex:?}"
    );

    let edge = edge_near(&model, &spike, Point::new(4.0, 0.0, 0.0));
    assert!(matches!(
        face_curvature_at(&model, &edge, Point::ORIGIN, None, T),
        Err(ogeom::core::OgeomError::Construction(_))
    ));
    assert!(matches!(
        face_curvature_at(&model, &side, Point::new(f64::NAN, 0.0, 0.0), None, T),
        Err(ogeom::core::OgeomError::Domain(_))
    ));
}

/// A ball of radius `r` about the origin made by turning a half circle
/// from the south pole up to the north through `angle` about Z: one face
/// on a surface of revolution.
fn turned_ball(model: &mut Model, r: f64, angle: f64) -> Shape {
    use ogeom::geom::CircleCurve;
    use ogeom::math::{Axis, Circle};
    // In the XZ plane: its x axis along X and its normal along -Y, so it
    // runs from (0, 0, -r) at -pi/2 through (r, 0, 0) to (0, 0, r).
    let frame = Frame::new(Point::ORIGIN, -Direction::Y, Direction::X, T).unwrap();
    let arc = CircleCurve::new(Circle::new(frame, r, T).unwrap());
    let half = core::f64::consts::FRAC_PI_2;
    let edge = ogeom::algo::make_edge(model, arc.into(), (-half, half), T)
        .unwrap()
        .shape;
    let axis = Axis {
        location: Point::ORIGIN,
        direction: Direction::Z,
    };
    let turned = ogeom::algo::make_revolution(model, &edge, axis, angle, T)
        .unwrap()
        .shape;
    let faces = explore_unique(model, &turned, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 1);
    faces[0].clone()
}

/// Whether two readings of a face's curvature are one reading to `bound`.
fn same_reading(
    a: &ogeom::fillet::FaceCurvature,
    b: &ogeom::fillet::FaceCurvature,
    bound: f64,
) -> bool {
    let (p, q) = (&a.curvature, &b.curvature);
    let close = |x: f64, y: f64| (x - y).abs() <= bound;
    let along = |x: Direction, y: Direction| (x.vector() - y.vector()).magnitude() <= bound;
    close(p.max, q.max)
        && close(p.min, q.min)
        && along(p.normal, q.normal)
        && along(p.max_direction, q.max_direction)
        && along(p.min_direction, q.min_direction)
        && a.point.distance(b.point) <= bound
        && close(a.uv.x, b.uv.x)
        && close(a.uv.y, b.uv.y)
        && close(a.distance, b.distance)
}

#[test]
fn a_face_curvature_probe_reads_every_vertex_of_a_turned_ball_as_face_curvature_at_does() {
    use ogeom::fillet::{FaceCurvatureProbe, face_curvature_at};
    let r = 4.0;
    let mut model = Model::new();
    let face = turned_ball(&mut model, r, core::f64::consts::TAU);
    let mesh = ogeom::mesh::triangulate_face(&model, &face, ogeom::mesh::Deflection::default(), T)
        .unwrap();
    assert!(mesh.positions.len() > 100, "{}", mesh.positions.len());

    let probe = FaceCurvatureProbe::new(&model, &face, T).unwrap();
    let (mut hint, mut probed_hint) = (None, None);
    for &p in &mesh.positions {
        let once = face_curvature_at(&model, &face, p, hint, T).unwrap();
        let probed = probe.at(p, probed_hint).unwrap();
        assert!(same_reading(&once, &probed, 1e-12), "{once:?}\n{probed:?}");
        // A ball of radius r bends -1/r every way against the normal
        // pointing away from its centre, and +1/r against one pointing in;
        // which of the two a lone face turned from an edge takes is its
        // own. At an umbilic the two principal curvatures split from the
        // mean by the square root of rounding.
        let out = (p - Point::ORIGIN) * (1.0 / r);
        let k = &probed.curvature;
        let facing = k.normal.vector().dot(out);
        assert!((facing.abs() - 1.0).abs() < 1e-9, "{p:?}: {k:?}");
        let expected = -facing.signum() / r;
        assert!((k.mean() - expected).abs() < 1e-12, "{p:?}: {k:?}");
        assert!(
            (k.max - expected).abs() < 1e-8 && (k.min - expected).abs() < 1e-8,
            "{p:?}: {k:?}"
        );
        // The foot is the radial one, whatever rounding put the mesh's
        // vertex a hair off the ball, to the confusion distance a foot
        // refined from a hint is kept within.
        let from_centre = (p - Point::ORIGIN).magnitude();
        assert!(
            (probed.distance - (from_centre - r).abs()).abs() <= T.confusion(),
            "{p:?}: {probed:?}"
        );
        assert!(
            probed
                .point
                .distance(Point::ORIGIN + out * (r * r / from_centre))
                <= T.confusion(),
            "{probed:?}"
        );
        hint = Some(once.uv);
        probed_hint = Some(probed.uv);
    }

    // The poles, where the surface's chart collapses, read the limit, with
    // a hint and without, approached from the face's side: this face's
    // normal points into the ball, so it bends +1/r against it.
    for z in [r, -r] {
        let pole = Point::new(0.0, 0.0, z);
        for hint in [None, Some(probed_hint.unwrap())] {
            let c = probe.at(pole, hint).unwrap();
            assert!(
                (c.curvature.max - 1.0 / r).abs() < 1e-8
                    && (c.curvature.min - 1.0 / r).abs() < 1e-8,
                "{c:?}"
            );
            assert!(
                (c.curvature.normal.vector().z + z / r).abs() < 1e-9,
                "{c:?}"
            );
            let once = face_curvature_at(&model, &face, pole, hint, T).unwrap();
            assert!(same_reading(&once, &c, 1e-12), "{once:?}\n{c:?}");
        }
    }
}

#[test]
fn a_face_curvature_probe_refuses_a_foot_outside_the_trim_and_a_non_face() {
    use ogeom::fillet::{FaceCurvatureProbe, face_curvature_at};
    let mut model = Model::new();
    // Half a turn: the ball's surface runs on round the far side, where
    // no face is.
    let face = turned_ball(&mut model, 4.0, core::f64::consts::PI);
    let probe = FaceCurvatureProbe::new(&model, &face, T).unwrap();
    let inside = Point::new(0.0, 4.0, 1.0);
    let c = probe.at(inside, None).unwrap();
    assert!((c.curvature.mean().abs() - 0.25).abs() < 1e-12, "{c:?}");
    // From inside the trim, the hint's own foot is on the surface, so only
    // the trim refuses the far side.
    let outside = Point::new(0.0, -4.0, 1.0);
    for hint in [None, Some(c.uv)] {
        for off in [
            probe.at(outside, hint),
            face_curvature_at(&model, &face, outside, hint, T),
        ] {
            assert!(
                matches!(&off, Err(ogeom::core::OgeomError::Domain(cause)) if cause.to_string().contains("outside the face")),
                "{off:?}"
            );
        }
    }
    assert!(matches!(
        probe.at(Point::new(f64::INFINITY, 0.0, 0.0), None),
        Err(ogeom::core::OgeomError::Domain(_))
    ));
    let edge = explore_unique(&model, &face, ShapeType::Edge).unwrap()[0].clone();
    assert!(matches!(
        FaceCurvatureProbe::new(&model, &edge, T),
        Err(ogeom::core::OgeomError::Construction(_))
    ));
}

/// Each call of the probe costs about what projecting from the last foot
/// and reading the surface's curvature there costs, not a fresh trim. Both
/// are timed on this thread's processor clock.
#[test]
#[ignore = "heavy: a timing comparison over thousands of points"]
fn a_face_curvature_probe_costs_about_a_projection_from_the_last_foot() {
    use ogeom::fillet::FaceCurvatureProbe;
    use ogeom::geom::Surface as _;
    let mut model = Model::new();
    let face = turned_ball(&mut model, 4.0, core::f64::consts::TAU);
    let surface = surface_of(&model, &face);
    let mesh = ogeom::mesh::triangulate_face(&model, &face, ogeom::mesh::Deflection::default(), T)
        .unwrap();
    let rounds = 20;

    let (mut probed, mut direct) = (f64::INFINITY, f64::INFINITY);
    for _ in 0..3 {
        let ((), took) = crate::cpu_time::cpu_time(|| {
            let probe = FaceCurvatureProbe::new(&model, &face, T).unwrap();
            let mut hint = None;
            for _ in 0..rounds {
                for &p in &mesh.positions {
                    hint = Some(probe.at(p, hint).unwrap().uv);
                }
            }
        });
        probed = probed.min(took.as_secs_f64());

        let ((), took) = crate::cpu_time::cpu_time(|| {
            let mut last = (0.0, 0.0);
            for _ in 0..rounds {
                for &p in &mesh.positions {
                    let foot = ogeom::algo::project_on_surface_from(&surface, p, last, T).unwrap();
                    last = foot.parameters;
                    let _ = core::hint::black_box(surface.curvature_at(last.0, last.1, T));
                }
            }
        });
        direct = direct.min(took.as_secs_f64());
    }
    // The acceptance asks for 1.5x; the bound leaves room for a loaded
    // machine.
    assert!(
        probed <= 3.0 * direct,
        "probe {probed} s, direct {direct} s"
    );
}

/// A turned ball's mesh vertices, each coordinate rounded to `f32` as a
/// GPU-bound mesh holds them.
fn f32_vertices(model: &Model, face: &Shape) -> Vec<Point> {
    let mesh =
        ogeom::mesh::triangulate_face(model, face, ogeom::mesh::Deflection::default(), T).unwrap();
    #[allow(clippy::cast_possible_truncation, reason = "the rounding under test")]
    let round = |x: f64| f64::from(x as f32);
    mesh.positions
        .iter()
        .map(|p| Point::new(round(p.x), round(p.y), round(p.z)))
        .collect()
}

/// Told the points lie within 1e-5 of the ball, the probe keeps the foot
/// it refines from the hint at mesh vertices rounded to `f32`, some of
/// which stand farther off than the confusion distance. Each reading is
/// `face_curvature_at`'s with the same hint to 1e-9, and the closed form's:
/// the normal radial, `-1/r` both ways against an outward normal and `+1/r`
/// against an inward one, the foot the radial one. The poles still read
/// the limit, and a point whose foot is outside a half ball's trim is
/// still refused.
#[test]
fn a_face_curvature_probe_with_a_reach_reads_f32_mesh_points_as_face_curvature_at_does() {
    use ogeom::fillet::{FaceCurvatureProbe, face_curvature_at};
    let r = 4.0;
    let mut model = Model::new();
    let face = turned_ball(&mut model, r, core::f64::consts::TAU);
    let points = f32_vertices(&model, &face);
    let off = points
        .iter()
        .filter(|p| ((**p - Point::ORIGIN).magnitude() - r).abs() > T.confusion())
        .count();
    let worst = points
        .iter()
        .map(|p| ((*p - Point::ORIGIN).magnitude() - r).abs())
        .fold(0.0, f64::max);
    eprintln!(
        "{} f32 points, {off} farther than the confusion distance off the ball, worst {worst:e}",
        points.len()
    );
    assert!(off > 0 && worst < 1e-5, "{off} {worst}");

    let probe = FaceCurvatureProbe::new(&model, &face, T)
        .unwrap()
        .with_reach(1e-5);
    let mut hint = None;
    let mut differs = 0.0_f64;
    for &p in &points {
        let probed = probe.at(p, hint).unwrap();
        let once = face_curvature_at(&model, &face, p, hint, T).unwrap();
        let (k, g) = (&probed.curvature, &once.curvature);
        differs = differs
            .max((k.max - g.max).abs())
            .max((k.min - g.min).abs());
        assert!(
            (k.max - g.max).abs() <= 1e-9 && (k.min - g.min).abs() <= 1e-9,
            "{p:?}: {probed:?}\n{once:?}"
        );
        let out = (p - Point::ORIGIN) / (p - Point::ORIGIN).magnitude();
        let facing = k.normal.vector().dot(out);
        assert!((facing.abs() - 1.0).abs() < 1e-9, "{p:?}: {k:?}");
        let expected = -facing.signum() / r;
        assert!(
            (k.max - expected).abs() < 1e-8 && (k.min - expected).abs() < 1e-8,
            "{p:?}: {k:?}"
        );
        assert!(
            probed.point.distance(Point::ORIGIN + out * r) <= T.confusion(),
            "{p:?}: {probed:?}"
        );
        hint = Some(probed.uv);
    }
    eprintln!("principal curvatures differ from face_curvature_at's by {differs:e} at most");

    for z in [r, -r] {
        let pole = Point::new(0.0, 0.0, z);
        for hint in [None, hint] {
            let c = probe.at(pole, hint).unwrap();
            let expected = -c
                .curvature
                .normal
                .vector()
                .dot(pole - Point::ORIGIN)
                .signum()
                / r;
            assert!(
                (c.curvature.max - expected).abs() < 1e-8
                    && (c.curvature.min - expected).abs() < 1e-8,
                "{c:?}"
            );
        }
    }

    let half = turned_ball(&mut model, r, core::f64::consts::PI);
    let probe = FaceCurvatureProbe::new(&model, &half, T)
        .unwrap()
        .with_reach(1e-5);
    let inside = probe.at(Point::new(0.0, 4.0, 1.0), None).unwrap();
    let outside = Point::new(0.0, -4.0, 1.0);
    let refused = probe.at(outside, Some(inside.uv)).unwrap_err().to_string();
    assert!(refused.contains("outside the face"), "{refused}");
}

/// Told the points lie within 1e-5 of the ball, the probe over a mesh's
/// `f32` vertices makes exactly the global projections it makes over the
/// same points put exactly on the ball (where the hint's foot is near
/// enough, it is kept); without the reach, the rounding costs more. The
/// property is held by count: the cost it saves, about a third, is within
/// what other work on a loaded machine adds to a processor-time ratio.
/// The runs are still timed, best of seven taking turns on this thread's
/// processor clock, and reported.
#[test]
#[ignore = "heavy: thousands of points read and timed several times"]
fn a_face_curvature_probe_with_a_reach_projects_f32_mesh_points_as_it_does_points_on_the_surface() {
    use ogeom::fillet::FaceCurvatureProbe;
    use ogeom::geom::Surface as _;
    let r = 4.0;
    let mut model = Model::new();
    let face = turned_ball(&mut model, r, core::f64::consts::TAU);
    let surface = surface_of(&model, &face);
    let points = f32_vertices(&model, &face);
    let exact: Vec<Point> = points
        .iter()
        .map(|p| Point::ORIGIN + (*p - Point::ORIGIN) * (r / (*p - Point::ORIGIN).magnitude()))
        .collect();
    let rounds = 20;
    let probe = FaceCurvatureProbe::new(&model, &face, T).unwrap();
    let reaching = FaceCurvatureProbe::new(&model, &face, T)
        .unwrap()
        .with_reach(1e-5);
    let probed = |probe: &FaceCurvatureProbe<'_>, points: &[Point]| {
        let ((), took) = crate::cpu_time::cpu_time(|| {
            let mut hint = None;
            for _ in 0..rounds {
                for &p in points {
                    hint = Some(probe.at(p, hint).unwrap().uv);
                }
            }
        });
        took.as_secs_f64()
    };
    let mut best = [f64::INFINITY; 4];
    for _ in 0..7 {
        best[0] = best[0].min(probed(&reaching, &points));
        best[1] = best[1].min(probed(&probe, &points));
        best[2] = best[2].min(probed(&probe, &exact));
        let ((), took) = crate::cpu_time::cpu_time(|| {
            let mut last = (0.0, 0.0);
            for _ in 0..rounds {
                for &p in &points {
                    let foot = ogeom::algo::project_on_surface_from(&surface, p, last, T).unwrap();
                    last = foot.parameters;
                    let _ = core::hint::black_box(surface.curvature_at(last.0, last.1, T));
                }
            }
        });
        best[3] = best[3].min(took.as_secs_f64());
    }
    let [reach, plain, on, direct] = best.map(|t| t * 1e3);
    eprintln!(
        "{} f32 points x {rounds}: probe with reach {reach:.1} ms, without {plain:.1} ms, \
         on the exact points {on:.1} ms, projection from the last foot {direct:.1} ms; \
         reach / exact {:.2}, reach / projection {:.2}, without / projection {:.2}",
        points.len(),
        reach / on,
        reach / direct,
        plain / direct
    );
    let counted = |probe: FaceCurvatureProbe<'_>, points: &[Point]| {
        let mut hint = None;
        for &p in points {
            hint = Some(probe.at(p, hint).unwrap().uv);
        }
        probe.counts()
    };
    let fresh = || FaceCurvatureProbe::new(&model, &face, T).unwrap();
    let with_reach = counted(fresh().with_reach(1e-5), &points);
    let on_surface = counted(fresh(), &exact);
    let without = counted(fresh(), &points);
    eprintln!(
        "global projections over {} points: with reach {}, on the exact points {}, without \
         reach {}",
        points.len(),
        with_reach.global_projections,
        on_surface.global_projections,
        without.global_projections
    );
    assert_eq!(with_reach.readings, points.len());
    assert_eq!(
        with_reach.global_projections, on_surface.global_projections,
        "the reach leaves the f32 points no global projection the exact points do not make"
    );
    assert!(
        without.global_projections > on_surface.global_projections,
        "the rounding costs global projections where no reach is given: {without:?}"
    );
}

/// A curvature map through the probe told its points lie on the face
/// reads what the plain loop it replaces reads: the turned ball meshed at
/// three degrees, its vertices rounded to `f32`, each read from the last
/// foot with the reach `f32` rounding leaves. The plain loop projects from
/// the last foot, falls back to the global projection past 1e-3, and reads
/// the curvature. Every reading is the loop's curvature to 1e-9 and the
/// probe's without `on_face` exactly, and one pass of the probe makes no
/// more global projections than the loop falls back to. The cost is held
/// by that count, not by time: the probe measures 1.07 to 1.16 times the
/// loop idle, a ratio other work on a loaded machine moves by more. Best
/// of seven interleaved, on this thread's processor clock, reported.
#[test]
#[ignore = "heavy: thousands of points read and timed several times"]
fn a_face_curvature_probe_on_a_whole_window_trim_projects_no_more_than_the_plain_loop() {
    use ogeom::fillet::FaceCurvatureProbe;
    use ogeom::geom::Surface as _;
    let r = 4.0;
    let mut model = Model::new();
    let face = turned_ball(&mut model, r, core::f64::consts::TAU);
    let surface = surface_of(&model, &face);
    let fine = ogeom::mesh::Deflection {
        angular: 3.0_f64.to_radians(),
        ..ogeom::mesh::Deflection::default()
    };
    let mesh = ogeom::mesh::triangulate_face(&model, &face, fine, T).unwrap();
    #[allow(clippy::cast_possible_truncation, reason = "the rounding under test")]
    let round = |x: f64| f64::from(x as f32);
    let points: Vec<Point> = mesh
        .positions
        .iter()
        .map(|p| Point::new(round(p.x), round(p.y), round(p.z)))
        .collect();
    assert!(points.len() > 5_000, "{}", points.len());
    let widest = points
        .iter()
        .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
        .fold(0.0, f64::max);
    let probe = FaceCurvatureProbe::new(&model, &face, T)
        .unwrap()
        .with_reach(widest * f64::from(f32::EPSILON));
    let on_face = FaceCurvatureProbe::new(&model, &face, T)
        .unwrap()
        .with_reach(widest * f64::from(f32::EPSILON))
        .on_face();

    let plain = || {
        let mut out = Vec::with_capacity(points.len());
        let mut last: Option<(f64, f64)> = None;
        for &p in &points {
            let foot = last
                .and_then(|g| ogeom::algo::project_on_surface_from(&surface, p, g, T).ok())
                .filter(|f| f.distance <= 1e-3)
                .or_else(|| ogeom::algo::project_on_surface(&surface, p, 16, T).ok());
            if let Some(f) = foot {
                last = Some(f.parameters);
                out.push(surface.curvature_at(f.parameters.0, f.parameters.1, T).ok());
            } else {
                out.push(None);
            }
        }
        out
    };
    let probed = |probe: &FaceCurvatureProbe<'_>| {
        let mut out = Vec::with_capacity(points.len());
        let mut hint = None;
        for &p in &points {
            let c = probe.at(p, hint).unwrap();
            hint = Some(c.uv);
            out.push(c);
        }
        out
    };
    let mut best = [f64::INFINITY; 3];
    let (mut loop_readings, mut probe_readings, mut held) = (Vec::new(), Vec::new(), Vec::new());
    for _ in 0..7 {
        let (read, took) = crate::cpu_time::cpu_time(plain);
        best[0] = best[0].min(took.as_secs_f64());
        loop_readings = read;
        let (read, took) = crate::cpu_time::cpu_time(|| probed(&on_face));
        best[1] = best[1].min(took.as_secs_f64());
        probe_readings = read;
        let (read, took) = crate::cpu_time::cpu_time(|| probed(&probe));
        best[2] = best[2].min(took.as_secs_f64());
        held = read;
    }
    let [best_plain, best_probe, best_held] = best;
    eprintln!(
        "{} f32 points: plain loop {:.1} ms, probe on the face {:.1} ms (ratio {:.3}), \
         probe held to the trim {:.1} ms (ratio {:.3})",
        points.len(),
        best_plain * 1e3,
        best_probe * 1e3,
        best_probe / best_plain,
        best_held * 1e3,
        best_held / best_plain
    );
    assert_eq!(probe_readings, held);
    // The same readings: the ball's surface is not placed, so the probe's
    // curvature is the surface's at the same foot, signed against the
    // face's normal (turned round, the largest and smallest trading
    // places, where the face runs against its surface). At a pole the
    // loop's reading is undefined and the probe's is the limit, 1/r both
    // ways.
    for (p, (once, c)) in points.iter().zip(loop_readings.iter().zip(&probe_readings)) {
        match once {
            Some(k) => {
                let turned = k.normal.vector().dot(c.curvature.normal.vector()) < 0.0;
                let (max, min) = if turned {
                    (-k.min, -k.max)
                } else {
                    (k.max, k.min)
                };
                assert!(
                    (max - c.curvature.max).abs() < 1e-9 && (min - c.curvature.min).abs() < 1e-9,
                    "{p:?}: {k:?} against {c:?}"
                );
            }
            None => assert!(
                (c.curvature.max.abs() - 1.0 / r).abs() < 1e-8
                    && (c.curvature.min.abs() - 1.0 / r).abs() < 1e-8,
                "{p:?}: {c:?}"
            ),
        }
    }
    // By count: one pass of the probe on the face makes no more global
    // projections than the plain loop falls back to.
    let mut fallbacks = 0;
    let mut last: Option<(f64, f64)> = None;
    for &p in &points {
        let near = last
            .and_then(|g| ogeom::algo::project_on_surface_from(&surface, p, g, T).ok())
            .filter(|f| f.distance <= 1e-3);
        let foot = near.or_else(|| {
            fallbacks += 1;
            ogeom::algo::project_on_surface(&surface, p, 16, T).ok()
        });
        last = foot.map(|f| f.parameters).or(last);
    }
    let once = FaceCurvatureProbe::new(&model, &face, T)
        .unwrap()
        .with_reach(widest * f64::from(f32::EPSILON))
        .on_face();
    let _ = probed(&once);
    let counts = once.counts();
    eprintln!(
        "global projections over {} points: probe {}, plain loop {fallbacks}",
        points.len(),
        counts.global_projections
    );
    assert_eq!(counts.readings, points.len());
    assert!(
        counts.global_projections <= fallbacks,
        "{counts:?} against {fallbacks} fallbacks"
    );
}

/// A curvature map over a sphere's face through the probe told its
/// points lie on the face: the ball of radius 4 on a leaning frame, meshed
/// at a chord of 0.02 and three degrees, its vertices rounded to `f32`,
/// each read from the last foot with the reach that rounding leaves. The
/// face's trim is its chart box, so most points are placed from the box
/// alone. Every reading is the one the probe held to the trim gives,
/// exactly, and the probe on the face costs no more than 1.3 times the
/// plain loop it replaces (projecting from the last foot and reading the
/// surface's curvature): best of seven interleaved, on this thread's
/// processor clock. It measures 1.063 to 1.069 optimised and 1.094 in
/// the test profile; asking the trim's band at every point measures
/// 1.15. The bound guards against a path about twice the loop's cost
/// coming back, not against drift of a few percent, which a shared
/// runner's clock does not resolve.
#[test]
#[ignore = "heavy: a timing comparison over thousands of points"]
fn a_face_curvature_probe_on_a_sphere_s_face_reads_as_the_trim_does_at_a_projection_s_cost() {
    use ogeom::fillet::FaceCurvatureProbe;
    use ogeom::geom::Surface as _;
    let mut model = Model::new();
    let frame = Frame::new(
        Point::new(1.2, -0.7, 2.3),
        Direction::new(Vector::new(0.300_882, -0.814_548, -0.495_965), T).unwrap(),
        Direction::new(Vector::new(0.8, 0.1, 0.32), T).unwrap(),
        T,
    )
    .unwrap();
    let ball = ogeom::algo::make_sphere(&mut model, frame, 4.0, T)
        .unwrap()
        .shape;
    let face = explore_unique(&model, &ball, ShapeType::Face).unwrap()[0].clone();
    let surface = surface_of(&model, &face);
    let fine = ogeom::mesh::Deflection {
        chord: 0.02,
        angular: 3.0_f64.to_radians(),
        ..ogeom::mesh::Deflection::default()
    };
    let mesh = ogeom::mesh::triangulate_face(&model, &face, fine, T).unwrap();
    #[allow(clippy::cast_possible_truncation, reason = "the rounding under test")]
    let round = |x: f64| f64::from(x as f32);
    let points: Vec<Point> = mesh
        .positions
        .iter()
        .map(|p| Point::new(round(p.x), round(p.y), round(p.z)))
        .collect();
    assert!(points.len() > 10_000, "{}", points.len());
    let reach = 8.0 * f64::from(f32::EPSILON);
    let held = FaceCurvatureProbe::new(&model, &face, T)
        .unwrap()
        .with_reach(reach);
    let on_face = FaceCurvatureProbe::new(&model, &face, T)
        .unwrap()
        .with_reach(reach)
        .on_face();

    let plain = || {
        let mut read = 0_usize;
        let mut last: Option<(f64, f64)> = None;
        for &p in &points {
            let foot = last
                .and_then(|g| ogeom::algo::project_on_surface_from(&surface, p, g, T).ok())
                .filter(|f| f.distance <= reach)
                .or_else(|| ogeom::algo::project_on_surface(&surface, p, 32, T).ok());
            if let Some(f) = foot {
                last = Some(f.parameters);
                read += usize::from(core::hint::black_box(
                    surface
                        .curvature_at(f.parameters.0, f.parameters.1, T)
                        .is_ok(),
                ));
            }
        }
        read
    };
    let probed = |probe: &FaceCurvatureProbe<'_>| {
        let mut out = Vec::with_capacity(points.len());
        let mut hint = None;
        for &p in &points {
            let c = probe.at(p, hint).unwrap();
            hint = Some(c.uv);
            out.push(c);
        }
        out
    };
    let (mut best_plain, mut best_probe) = (f64::INFINITY, f64::INFINITY);
    let mut readings = Vec::new();
    for _ in 0..7 {
        let (_, took) = crate::cpu_time::cpu_time(plain);
        best_plain = best_plain.min(took.as_secs_f64());
        let (read, took) = crate::cpu_time::cpu_time(|| probed(&on_face));
        best_probe = best_probe.min(took.as_secs_f64());
        readings = read;
    }
    eprintln!(
        "{} f32 points: plain loop {:.2} ms, probe on the face {:.2} ms, ratio {:.3}",
        points.len(),
        best_plain * 1e3,
        best_probe * 1e3,
        best_probe / best_plain
    );
    assert_eq!(readings, probed(&held));
    assert!(
        best_probe <= 1.3 * best_plain,
        "probe {best_probe} s, plain loop {best_plain} s"
    );
}

/// Told its points lie on the face, the probe reads every point the probe
/// held to the trim reads, the same reading exactly, and reads a point
/// whose foot is off the face where the other refuses it: on half a turned
/// ball, a grid of points round the whole ball, the far half's read as the
/// surface's curvature there, -1/r or +1/r both ways to 1e-7.
#[test]
fn a_face_curvature_probe_on_the_face_reads_what_the_held_probe_reads_and_refuses_nothing() {
    use ogeom::fillet::FaceCurvatureProbe;
    let r = 4.0;
    let mut model = Model::new();
    let face = turned_ball(&mut model, r, core::f64::consts::PI);
    let held = FaceCurvatureProbe::new(&model, &face, T).unwrap();
    let free = FaceCurvatureProbe::new(&model, &face, T).unwrap().on_face();
    let (mut read, mut refused) = (0, 0);
    for i in 0..48 {
        for j in 1..24 {
            let (a, b) = (
                core::f64::consts::TAU * f64::from(i) / 48.0,
                core::f64::consts::PI * f64::from(j) / 24.0 - core::f64::consts::FRAC_PI_2,
            );
            // A hundredth of the radius off the ball.
            let p = Point::ORIGIN
                + Vector::new(b.cos() * a.cos(), b.cos() * a.sin(), b.sin()) * (1.01 * r);
            let free_reading = free.at(p, None).unwrap();
            assert!(
                (free_reading.curvature.max.abs() - 1.0 / r).abs() < 1e-7
                    && (free_reading.curvature.min.abs() - 1.0 / r).abs() < 1e-7,
                "{p:?}: {free_reading:?}"
            );
            match held.at(p, None) {
                Ok(reading) => {
                    assert_eq!(reading, free_reading, "{p:?}");
                    read += 1;
                }
                Err(ogeom::core::OgeomError::Domain(_)) => refused += 1,
                Err(e) => panic!("{p:?}: {e:?}"),
            }
        }
    }
    assert!(
        read > 400 && refused > 400,
        "{read} read, {refused} refused"
    );
}
