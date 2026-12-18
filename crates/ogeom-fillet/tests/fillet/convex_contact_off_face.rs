//! A convex round along one straight edge between planes whose ball would
//! touch a face beside it past where that face reaches is refused by name,
//! not built as a band cut off by the face beyond.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::FRAC_PI_4;
use ogeom_core::Tolerances;
use ogeom_fillet::{
    BlendRequest, BlendSection, FilletCorner, Overflow, RadiusLaw, RoundProfile, Setbacks,
};
use ogeom_geom::{Continuity, Curve3d as _, SurfaceGeometry, Transformable as _};
use ogeom_math::{Direction, Frame, Plane, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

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

/// A block 30 deep (y) and 20 tall (z), stepped down to a floor 10 over
/// its base from y = 15 on, swept 25 along x. The floor's edge on the end
/// face x = 0 runs from (0, 15, 10) to (0, 30, 10), convex; under it the
/// end face stands 10 tall.
fn stepped(m: &mut Model) -> Shape {
    swept_profile(
        m,
        &[
            (0.0, 0.0),
            (30.0, 0.0),
            (30.0, 10.0),
            (15.0, 10.0),
            (15.0, 20.0),
            (0.0, 20.0),
        ],
    )
}

/// The polygon of `(y, z)` points on the plane x = 0 swept 25 along x.
fn swept_profile(m: &mut Model, profile: &[(f64, f64)]) -> Shape {
    let points: Vec<Point> = profile
        .iter()
        .map(|&(y, z)| Point::new(0.0, y, z))
        .collect();
    let wire = ogeom_algo::make_polygon(m, &points, true, T).unwrap().shape;
    let plane = ogeom_geom::PlaneSurface::over(
        Plane::through(Point::ORIGIN, Direction::X),
        (-1000.0, 1000.0),
        (-1000.0, 1000.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    let swept = ogeom_algo::make_prism(m, &face, Vector::new(25.0, 0.0, 0.0), T)
        .unwrap()
        .shape;
    ogeom_algo::baked_shape(m, &swept, T).unwrap().shape
}

fn floor_side(m: &Model, s: &Shape) -> Shape {
    edge_between(
        m,
        s,
        Point::new(0.0, 15.0, 10.0),
        Point::new(0.0, 30.0, 10.0),
    )
}

/// The volume of `s`. Its faces are planes and cylinders, which the volume
/// integrates in closed form, so the chord asked for does not enter it.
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
        (fine - coarse).abs() < 1e-9,
        "a volume read from a mesh: {fine} at a fine chord, {coarse} at a coarse one"
    );
    fine
}

/// Up to the end face's height the round builds as the band along the
/// edge: the cylinder of radius `r` about the line a radius in from the
/// end face and under the floor, touching the end face at height
/// `10 - r` over the base, taking `(1 - pi / 4) r^2` off each of the
/// edge's 15 units.
#[test]
fn a_convex_round_within_its_side_face_builds_its_band() {
    for r in [6.0, 10.0] {
        let mut m = Model::new();
        let solid = stepped(&mut m);
        let edge = floor_side(&m, &solid);
        let before = volume(&m, &solid);
        let built = BlendRequest::new()
            .round([edge], r)
            .build(&mut m, &solid, T)
            .unwrap_or_else(|e| panic!("radius {r}: {e}"))
            .shape;
        assert!(ogeom_algo::check(&m, &built, T).unwrap().is_valid());
        let taken = before - volume(&m, &built);
        let want = (1.0 - FRAC_PI_4) * r * r * 15.0;
        assert!(
            (taken - want).abs() < 1e-9,
            "radius {r}: takes {taken}, not {want}"
        );
        let band = explore_unique(&m, &built, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find_map(|f| {
                let data = m.node(&f).unwrap().data().as_face().unwrap();
                let surface = m.geometry().surface(data.surface).unwrap().clone();
                match surface.transformed(&f.transform(m.datums()).unwrap(), T) {
                    Ok(SurfaceGeometry::Cylinder(c)) => Some((f, c.cylinder())),
                    _ => None,
                }
            });
        let (face, cylinder) = band.expect("the band");
        let axis = cylinder.axis();
        assert!((cylinder.radius() - r).abs() < 1e-9);
        assert!(axis.direction.vector().cross(Vector::Y).magnitude() < 1e-9);
        let off = axis.location - Point::new(r, 0.0, 10.0 - r);
        assert!(off.cross(Vector::Y).magnitude() < 1e-9, "axis at {axis:?}");
        let low = ogeom_algo::shape_bounds(&m, &face, T)
            .unwrap()
            .low()
            .unwrap();
        assert!(
            (low.z - (10.0 - r)).abs() < 1e-6 && low.z > -1e-6,
            "radius {r}: the band reaches down to {}",
            low.z
        );
    }
}

/// The refusal's words.
const OFF: &str = "would touch the plane of a face beside it only along a line past that \
                   face, outside the solid";

/// `request` built on `solid`, refused in [`OFF`]'s words.
fn refused_off(m: &mut Model, solid: &Shape, request: &BlendRequest, what: &str) {
    let refused = request
        .build(m, solid, T)
        .map(|_| ())
        .expect_err(what)
        .to_string();
    assert!(refused.contains(OFF), "{what}: {refused}");
}

/// Past the end face's height the ball would touch the end face's plane
/// at `10 - r` under the base, off the face all along the edge and outside
/// the block: the round is refused by name.
#[test]
fn a_convex_round_deeper_than_its_side_face_is_refused_by_name() {
    for r in [10.0 * (1.0 + 1e-3), 12.0] {
        let mut m = Model::new();
        let solid = stepped(&mut m);
        let edge = floor_side(&m, &solid);
        refused_off(
            &mut m,
            &solid,
            &BlendRequest::new().round([edge], r),
            &format!("radius {r}"),
        );
    }
}

/// Every request shape that builds a convex round reaches the same
/// refusal: two radii, a law of one radius, two equal distances, rolling
/// corners, a setback corner, and every overflow behaviour off.
#[test]
fn every_route_to_the_round_refuses_it() {
    let mut m = Model::new();
    let solid = stepped(&mut m);
    let edge = floor_side(&m, &solid);
    let floor = ogeom_topo::ancestors_of(&m, &solid, &edge, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let (o, n) = ogeom_algo::face_normal(&m, f, T).unwrap();
            n.dot(Vector::Z) > 0.5 && (o.z - 10.0).abs() < 1e-9
        })
        .expect("the floor");
    let far = edge_between(
        &m,
        &solid,
        Point::new(25.0, 0.0, 20.0),
        Point::new(25.0, 15.0, 20.0),
    );
    let corner = edge_between(
        &m,
        &solid,
        Point::new(0.0, 30.0, 0.0),
        Point::new(0.0, 30.0, 10.0),
    );
    // The far corner has three edges longer than the setback. The
    // 10-high corner by the floor would fail before reaching the engine.
    let vertex = explore_unique(&m, &solid, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| {
            m.node(v)
                .and_then(|n| n.data().as_vertex().map(|d| d.point))
                .is_some_and(|p| p.distance(Point::new(25.0, 0.0, 20.0)) < 1e-9)
        })
        .expect("the vertex");
    let mut setback_edges = ogeom_topo::ancestors_of(&m, &solid, &vertex, ShapeType::Edge).unwrap();
    setback_edges.push(edge.clone());
    let requests = [
        (
            "two radii",
            BlendRequest::new()
                .round([edge.clone()], 12.0)
                .round([far], 2.0),
        ),
        (
            "a law of one radius",
            BlendRequest::new().chain(
                [edge.clone()],
                BlendSection::RoundLaw(RadiusLaw::Linear {
                    start: 12.0,
                    end: 12.0,
                }),
            ),
        ),
        (
            "two equal distances",
            BlendRequest::new().edge(
                edge.clone(),
                BlendSection::RoundDistances {
                    face: floor,
                    on_face: 12.0,
                    on_other: 12.0,
                    profile: RoundProfile::Elliptical,
                },
            ),
        ),
        (
            "rolling corners",
            BlendRequest::new()
                .round([edge.clone(), corner], 12.0)
                .round_corner(FilletCorner::Rolling),
        ),
        (
            "a setback corner",
            BlendRequest::new().round(setback_edges, 12.0).setback(
                vertex,
                Setbacks {
                    per_edge: Vec::new(),
                    default: 13.0,
                    continuity: Continuity::G1,
                },
            ),
        ),
        (
            "every overflow behaviour off",
            BlendRequest::new()
                .round([edge], 12.0)
                .overflow(Overflow::none()),
        ),
    ];
    for (what, request) in requests {
        let mut m = m.clone();
        refused_off(&mut m, &solid, &request, what);
    }
}

/// Within the tolerance of the face's foot the ball still touches the
/// face: half a confusion past radius 10 the round builds.
#[test]
fn a_contact_within_tolerance_of_the_face_builds() {
    let mut m = Model::new();
    let solid = stepped(&mut m);
    let edge = floor_side(&m, &solid);
    let r = 10.0 + 0.5 * T.confusion();
    let built = BlendRequest::new()
        .round([edge], r)
        .build(&mut m, &solid, T)
        .unwrap_or_else(|e| panic!("radius {r}: {e}"))
        .shape;
    assert!(ogeom_algo::check(&m, &built, T).unwrap().is_valid());
}

/// The base rises 6 over the block's depth, so the end face under the
/// floor stands `10 - y / 5` tall at `y`. A round of radius 5 touches it at
/// height 5, on the face up to y = 25 and off it past there: part of the
/// line holds, so the round is not refused as one held on no face.
#[test]
fn a_contact_partly_off_its_face_is_not_refused_as_held_on_none() {
    let mut m = Model::new();
    let solid = swept_profile(
        &mut m,
        &[
            (0.0, 0.0),
            (30.0, 6.0),
            (30.0, 10.0),
            (15.0, 10.0),
            (15.0, 20.0),
            (0.0, 20.0),
        ],
    );
    let edge = floor_side(&m, &solid);
    let built = BlendRequest::new()
        .round([edge], 5.0)
        .build(&mut m, &solid, T)
        .unwrap_or_else(|e| panic!("{e}"));
    assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
    // At the intersection with the base, y / 5 = 5.
    edge_between(
        &m,
        &built.shape,
        Point::new(0.0, 15.0, 5.0),
        Point::new(0.0, 25.0, 5.0),
    );
}

/// A block standing on the floor 5 in from the end face: the floor is a
/// strip 5 wide, and a round of radius 8 touches the floor's plane at
/// x = 8, inside the block. The round runs into the block, which trim
/// through cuts it by: not refused as held on no face.
#[test]
fn a_contact_inside_a_block_on_the_face_is_not_refused() {
    let mut m = Model::new();
    let whole = ogeom_algo::make_box(
        &mut m,
        Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap(),
        (25.0, 30.0, 20.0),
        T,
    )
    .unwrap()
    .shape;
    let slot = ogeom_algo::make_box(
        &mut m,
        Frame::new(Point::new(-1.0, 15.0, 10.0), Direction::Z, Direction::X, T).unwrap(),
        (6.0, 16.0, 11.0),
        T,
    )
    .unwrap()
    .shape;
    let solid = ogeom_bool::cut(&mut m, &whole, &slot, T).unwrap().shape;
    let edge = floor_side(&m, &solid);
    let built = BlendRequest::new()
        .round([edge], 8.0)
        .build(&mut m, &solid, T)
        .unwrap_or_else(|e| panic!("{e}"));
    assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
}

/// The round meets the ellipse at one end, and the ellipse meets a bevel
/// at the other. The independent foot bevel removes the round's contact
/// at z = 10 - 9.75 = 0.25 along the entire end face.
#[test]
fn a_mixed_corner_loses_its_contact_to_a_free_bevel() {
    let mut m = Model::new();
    let solid = stepped(&mut m);
    let side = floor_side(&m, &solid);
    let foot = edge_between(
        &m,
        &solid,
        Point::new(0.0, 0.0, 0.0),
        Point::new(0.0, 30.0, 0.0),
    );
    let far = Point::new(25.0, 30.0, 10.0);
    let across = edge_between(&m, &solid, Point::new(0.0, 30.0, 10.0), far);
    let upright = edge_between(&m, &solid, far, Point::new(25.0, 30.0, 0.0));
    let floor = ogeom_topo::ancestors_of(&m, &solid, &across, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| ogeom_algo::face_normal(&m, f, T).unwrap().1.dot(Vector::Z) > 0.5)
        .expect("the floor");
    let request = BlendRequest::new()
        .chamfer([foot], 0.5)
        .round([side], 9.75)
        .edge(
            across,
            BlendSection::RoundDistances {
                face: floor,
                on_face: 0.5,
                on_other: 1.0,
                profile: RoundProfile::Elliptical,
            },
        )
        .chamfer([upright], 0.5);
    refused_off(&mut m, &solid, &request, "mixed corner above a bevel");
}

/// The face beside the edge ends on a bevel, or the base under it leans,
/// or a pocket is cut into it: none holds the ball, which touches the end
/// face's plane at `10 - 12 = -2`, under the base. Each is refused by name.
#[test]
fn a_bevel_a_leaning_base_or_a_pocket_does_not_hold_the_ball() {
    // The end face's foot bevelled 0.5 by 0.5.
    let mut m = Model::new();
    let solid = stepped(&mut m);
    let foot = edge_between(
        &m,
        &solid,
        Point::new(0.0, 0.0, 0.0),
        Point::new(0.0, 30.0, 0.0),
    );
    // At 9.75 the original end face holds the contact but the bevel
    // removes it. Read the face left by the bevel in the same request.
    let edge = floor_side(&m, &solid);
    refused_off(
        &mut m,
        &solid,
        &BlendRequest::new()
            .chamfer([foot.clone()], 0.5)
            .round([edge], 9.75),
        "bevel and round together",
    );
    let bevelled = BlendRequest::new()
        .chamfer([foot], 0.5)
        .build(&mut m, &solid, T)
        .unwrap()
        .shape;
    let edge = floor_side(&m, &bevelled);
    refused_off(
        &mut m,
        &bevelled,
        &BlendRequest::new().round([edge], 12.0),
        "a bevelled foot",
    );
    // The base leaning a degree, rising along x from 0.2 over the end
    // face's foot.
    let mut m = Model::new();
    let solid = stepped(&mut m);
    let (s, c) = 1f64.to_radians().sin_cos();
    let up = Vector::new(-s, 0.0, c);
    let below = ogeom_algo::make_box(
        &mut m,
        Frame::new(
            Point::new(-10.0 * c, -10.0, 0.2 - 10.0 * s) - up * 50.0,
            Direction::new(up, T).unwrap(),
            Direction::new(Vector::new(c, 0.0, s), T).unwrap(),
            T,
        )
        .unwrap(),
        (60.0, 50.0, 50.0),
        T,
    )
    .unwrap()
    .shape;
    let leaning = ogeom_bool::cut(&mut m, &solid, &below, T).unwrap().shape;
    let edge = floor_side(&m, &leaning);
    refused_off(
        &mut m,
        &leaning,
        &BlendRequest::new().round([edge], 12.0),
        "a leaning base",
    );
    // A pocket 2 deep in the end face, y 18 to 27, z 3 to 7.
    let mut m = Model::new();
    let solid = stepped(&mut m);
    let pocket = ogeom_algo::make_box(
        &mut m,
        Frame::new(Point::new(-1.0, 18.0, 3.0), Direction::Z, Direction::X, T).unwrap(),
        (3.0, 9.0, 4.0),
        T,
    )
    .unwrap()
    .shape;
    let pocketed = ogeom_bool::cut(&mut m, &solid, &pocket, T).unwrap().shape;
    let edge = floor_side(&m, &pocketed);
    refused_off(
        &mut m,
        &pocketed,
        &BlendRequest::new().round([edge], 12.0),
        "a pocketed side face",
    );
}

/// A plate 2 thick: its top edge's round past the plate's thickness is
/// refused as before, its ball touching the side under the plate.
#[test]
fn a_plate_edge_past_its_thickness_is_still_refused() {
    let mut m = Model::new();
    let frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap();
    let solid = ogeom_algo::make_box(&mut m, frame, (20.0, 20.0, 2.0), T)
        .unwrap()
        .shape;
    let edge = edge_between(
        &m,
        &solid,
        Point::new(0.0, 0.0, 2.0),
        Point::new(20.0, 0.0, 2.0),
    );
    let refused = BlendRequest::new()
        .round([edge], 3.0)
        .build(&mut m, &solid, T)
        .map(|_| ())
        .expect_err("a band off its side face")
        .to_string();
    assert!(refused.contains("does not reach so far"), "{refused}");
}

/// On the concave foot the ball rolls on the riser's top instead of
/// reaching past it. Its centre is 12 above the floor and 2 above the
/// top, so its contact with the floor is sqrt(12² - 2²) from the foot.
#[test]
fn a_concave_round_can_rest_on_the_risers_top() {
    let mut m = Model::new();
    let solid = stepped(&mut m);
    let foot = edge_between(
        &m,
        &solid,
        Point::new(0.0, 15.0, 10.0),
        Point::new(25.0, 15.0, 10.0),
    );
    let before = volume(&m, &solid);
    let r = 12.0_f64;
    let built = BlendRequest::new()
        .round([foot], r)
        .build(&mut m, &solid, T)
        .unwrap();
    assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
    let span = (r * r - 4.0).sqrt();
    // Rectangle less the circular sector and triangle, swept along x.
    let area = span * (r - 1.0) - 0.5 * r * r * (span / r).asin();
    let added = volume(&m, &built.shape) - before;
    assert!((added - 25.0 * area).abs() < T.confusion(), "added {added}");
}

/// A level law taking a 0.3 bevel off whole must give the round of the
/// restored square corner, not the band of the old bevel carried on.
#[test]
fn a_level_law_takes_a_bevel_off_whole() {
    let mut m = Model::new();
    let solid = stepped(&mut m);
    let edge = floor_side(&m, &solid);
    let before = volume(&m, &solid);
    let bevelled = BlendRequest::new()
        .chamfer([edge], 0.3)
        .build(&mut m, &solid, T)
        .unwrap()
        .shape;
    let beside = edge_between(
        &m,
        &bevelled,
        Point::new(0.0, 15.0, 9.7),
        Point::new(0.0, 30.0, 9.7),
    );
    let r = 2.0;
    let built = BlendRequest::new()
        .edge(
            beside,
            BlendSection::RoundLaw(RadiusLaw::Linear { start: r, end: r }),
        )
        .build(&mut m, &bevelled, T)
        .unwrap();
    assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
    let taken = before - volume(&m, &built.shape);
    assert!(
        (taken - 15.0 * (1.0 - FRAC_PI_4) * r * r).abs() < T.confusion(),
        "taken {taken}"
    );
}
