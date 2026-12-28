//! The seat reading confirmed by a build: `seat` answers only a size the
//! request builds at, `limit` reports the same seat, and both agree with
//! what builds beside holes, bosses, pockets and other blends.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::{OgeomError, Tolerances};
use ogeom_fillet::{BlendRequest, Chamfer, LIMIT_TOLERANCE, Vary};
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn frame(origin: Point) -> Frame {
    Frame::new(origin, Direction::Z, Direction::X, T).unwrap()
}

fn edge_near(m: &Model, s: &Shape, q: Point) -> Shape {
    let d = |e: &Shape| match ogeom_algo::placed_edge_curve(m, e, T).unwrap() {
        Some((c, (a, b))) => c.point_at(f64::midpoint(a, b), T).unwrap().distance(q),
        None => f64::INFINITY,
    };
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .min_by(|a, b| d(a).total_cmp(&d(b)))
        .unwrap()
}

fn block(m: &mut Model, size: (f64, f64, f64)) -> Shape {
    ogeom_algo::make_box(m, frame(Point::ORIGIN), size, T)
        .unwrap()
        .shape
}

/// `part` less a drum of `radius` through it along z at `(x, y)`.
fn holed(m: &mut Model, part: &Shape, x: f64, y: f64, radius: f64) -> Shape {
    let drum = ogeom_algo::make_cylinder(m, frame(Point::new(x, y, -1.0)), radius, 40.0, T)
        .unwrap()
        .shape;
    ogeom_bool::cut(m, part, &drum, T).unwrap().shape
}

/// The L-bracket: a base 20 x 20 x 5 and an upright 5 x 20 x 20, with a
/// hole of radius 1 through the base at `(9, 3)`.
fn bracket(m: &mut Model) -> Shape {
    let base = block(m, (20.0, 20.0, 5.0));
    let upright = block(m, (5.0, 20.0, 20.0));
    let l = ogeom_bool::fuse(m, &base, &upright, T).unwrap().shape;
    holed(m, &l, 9.0, 3.0, 1.0)
}

/// The bracket's front edge along the base's top, its re-entrant edge
/// and the upright's front edge, meeting at `(5, 0, 5)`.
fn corner_edges(m: &Model, l: &Shape) -> [Shape; 3] {
    [
        edge_near(m, l, Point::new(12.5, 0.0, 5.0)),
        edge_near(m, l, Point::new(5.0, 10.0, 5.0)),
        edge_near(m, l, Point::new(5.0, 0.0, 12.5)),
    ]
}

/// Whether `request` builds a valid solid on a copy of `m`.
fn builds(m: &Model, part: &Shape, request: &BlendRequest) -> bool {
    let mut copy = m.clone();
    request
        .build(&mut copy, part, T)
        .is_ok_and(|b| ogeom_algo::check(&copy, &b.shape, T).unwrap().is_valid())
}

/// The bracket's corner bevels read a seat of 5 off the faces' sides, the
/// whole height of the upright's front face less the base, but the front
/// edge's bevel meets the hole's wall at `y = 3 - 1 = 2`, and no bevel past
/// that builds. The seat is refused by name, not answered, and the limit
/// reads the hole: `2` to the reading's tolerance, its seat none. The
/// reading alone, unconfirmed, still answers 5.
#[test]
fn a_seat_no_build_holds_is_refused_by_name() {
    let mut m = Model::new();
    let l = bracket(&mut m);
    let at = |d: f64| BlendRequest::new().chamfer(corner_edges(&m, &l), d);
    let seat = at(1.0).seat(&m, &l, Vary::Scale, 8.0, T);
    assert!(
        matches!(&seat, Err(OgeomError::Construction(e)) if e.to_string().contains("builds neither")),
        "{seat:?}"
    );
    assert!(!builds(&m, &l, &at(5.0)));
    let reading = at(1.0).seat_reading(&m, &l, Vary::Scale, 8.0, T).unwrap();
    assert_eq!(reading, Some(5.0));
    let limit = at(1.0).limit(&m, &l, Vary::Scale, 8.0, T).unwrap();
    let size = limit.size.unwrap();
    assert!(
        (2.0 * (1.0 - 2.0 * LIMIT_TOLERANCE)..=2.0).contains(&size),
        "{limit:?}"
    );
    assert_eq!(limit.seat, None, "{limit:?}");
    assert!(builds(&m, &l, &at(size)));
}

/// A 20 x 20 x 10 box with a hole of radius 1.5 at `(1.2, 1.505)`, its wall
/// 0.005 from the front face and through the left face: the round of the
/// top front edge reads the seat 8 asked, which does not build; the seat
/// is refused by name, and the reading alone answers 8.
#[test]
fn a_round_beside_a_hole_at_its_end_reads_no_seat() {
    let mut m = Model::new();
    let b = block(&mut m, (20.0, 20.0, 10.0));
    let part = holed(&mut m, &b, 1.2, 1.505, 1.5);
    let edge = edge_near(&m, &part, Point::new(10.0, 0.0, 10.0));
    let round = |r: f64| BlendRequest::new().round([edge.clone()], r);
    let seat = round(1.0).seat(&m, &part, Vary::Scale, 8.0, T);
    assert!(matches!(seat, Err(OgeomError::Construction(_))), "{seat:?}");
    let reading = round(1.0).seat_reading(&m, &part, Vary::Scale, 8.0, T);
    assert_eq!(reading.unwrap(), Some(8.0));
    assert!(!builds(&m, &part, &round(8.0)));
}

/// The box with a hole of radius 1.5 whose wall stands 0.02 from the front
/// face under the top front edge: a bevel 1000 times as far down the
/// front as along the top. The seat on the solid is refused (the top is a
/// strip 0.02 wide there); read with the hole set aside it is the whole 8
/// asked, the bevel's leg on the top 0.008, short of the hole. The bevel
/// builds at it with the hole put back, so the seat answers 8, as does the
/// reading alone, the limit reports it, and the solid built is the box less the hole and the
/// bevel's prism, `20 x 20 x 10 - pi 1.5^2 10 - 8 x 0.008 / 2 x 20`.
#[test]
fn a_seat_read_with_a_hole_set_aside_builds_with_the_hole_kept() {
    let mut m = Model::new();
    let b = block(&mut m, (20.0, 20.0, 10.0));
    let part = holed(&mut m, &b, 10.0, 1.52, 1.5);
    let edge = edge_near(&m, &part, Point::new(10.0, 0.0, 10.0));
    let front = explore_unique(&m, &part, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let b = ogeom_algo::shape_bounds(&m, f, T).unwrap();
            b.low().unwrap().y.abs() < 1e-6 && b.high().unwrap().y.abs() < 1e-6
        })
        .unwrap();
    let bevel = |d: f64| {
        BlendRequest::new().edge(
            edge.clone(),
            Chamfer::Distances {
                face: front.clone(),
                on_face: d,
                on_other: 1e-3 * d,
            },
        )
    };
    let seat = bevel(1.0).seat(&m, &part, Vary::Scale, 8.0, T).unwrap();
    assert_eq!(seat, Some(8.0));
    let reading = bevel(1.0).seat_reading(&m, &part, Vary::Scale, 8.0, T);
    assert_eq!(reading.unwrap(), Some(8.0));
    let limit = bevel(1.0).limit(&m, &part, Vary::Scale, 8.0, T).unwrap();
    assert_eq!(limit.seat, Some(8.0), "{limit:?}");
    let built = bevel(8.0).build(&mut m, &part, T).unwrap();
    assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
    let deflection = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let got = ogeom_algo::volume_properties(&m, &built.shape, deflection, T)
        .unwrap()
        .mass;
    let want = 4000.0 - core::f64::consts::PI * 1.5 * 1.5 * 10.0 - 0.5 * 8.0 * 0.008 * 20.0;
    assert!((got - want).abs() <= 1e-6, "{got} against {want}");
}

/// The readings of `request` on `part`, scaled to `up_to`, agree with what
/// builds: the limit's seat is the seat's answer, a seat answered builds,
/// the limit's size builds and its refusal does not, the size stands at or
/// past the seat unless the sizes that build break below it, a seat
/// answered is the reading or just below it, and `largest` is the limit's
/// size.
fn agree(name: &str, m: &Model, part: &Shape, request: &dyn Fn(f64) -> BlendRequest, up_to: f64) {
    let seat = request(1.0).seat(m, part, Vary::Scale, up_to, T);
    let limit = request(1.0).limit(m, part, Vary::Scale, up_to, T).unwrap();
    let largest = request(1.0)
        .largest(m, part, Vary::Scale, up_to, T)
        .unwrap();
    assert_eq!(largest, limit.size, "{name}: {limit:?}");
    match seat {
        Ok(Some(s)) => {
            let reading = request(1.0)
                .seat_reading(m, part, Vary::Scale, up_to, T)
                .unwrap()
                .unwrap();
            assert!(
                (reading - s).abs() <= s * LIMIT_TOLERANCE,
                "{name}: seat {s} read {reading}"
            );
            assert_eq!(limit.seat, Some(s), "{name}: {limit:?}");
            assert!(builds(m, part, &request(s)), "{name}: seat {s}");
            let size = limit.size.unwrap();
            assert!(
                size >= s || limit.builds_again.is_some(),
                "{name}: seat {s} past {limit:?}"
            );
        }
        Ok(None) => assert_eq!(limit.seat, None, "{name}: {limit:?}"),
        Err(OgeomError::Construction(_) | OgeomError::NotDone(_)) => {
            assert_eq!(limit.seat, None, "{name}: {limit:?}");
        }
        Err(e) => panic!("{name}: {e:?}"),
    }
    if let Some(size) = limit.size {
        assert!(builds(m, part, &request(size)), "{name}: size {size}");
    }
    if let Some(refused) = limit.refused {
        assert!(
            !builds(m, part, &request(refused)),
            "{name}: refused {refused}"
        );
    }
}

/// Chamfers and rounds beside holes, a boss, a spherical pocket and an
/// earlier round, each read three ways and built: every reading agrees.
#[test]
#[ignore = "heavy: a limit and its builds per case"]
fn seats_limits_and_builds_agree_beside_features() {
    let front = Point::new(10.0, 0.0, 10.0);
    // The box with a hole far from its top front edge, near it, and
    // through its end.
    for (x, y, r) in [(10.0, 10.0, 1.5), (10.0, 1.7, 1.5), (1.2, 1.505, 1.5)] {
        let mut m = Model::new();
        let b = block(&mut m, (20.0, 20.0, 10.0));
        let part = holed(&mut m, &b, x, y, r);
        let edge = edge_near(&m, &part, front);
        let name = format!("hole at ({x}, {y})");
        agree(
            &format!("round, {name}"),
            &m,
            &part,
            &|d| BlendRequest::new().round([edge.clone()], d),
            8.0,
        );
        agree(
            &format!("chamfer, {name}"),
            &m,
            &part,
            &|d| BlendRequest::new().chamfer([edge.clone()], d),
            8.0,
        );
    }
    // The bracket's corner beside its hole.
    let mut m = Model::new();
    let l = bracket(&mut m);
    let edges = corner_edges(&m, &l);
    agree(
        "bracket chamfers",
        &m,
        &l,
        &|d| BlendRequest::new().chamfer(edges.clone(), d),
        8.0,
    );
    agree(
        "bracket rounds",
        &m,
        &l,
        &|d| BlendRequest::new().round(edges[..2].to_vec(), d),
        8.0,
    );
    // A boss of radius 2 on the box's top at (10, 4).
    let mut m = Model::new();
    let b = block(&mut m, (20.0, 20.0, 10.0));
    let drum = ogeom_algo::make_cylinder(&mut m, frame(Point::new(10.0, 4.0, 9.0)), 2.0, 4.0, T)
        .unwrap()
        .shape;
    let part = ogeom_bool::fuse(&mut m, &b, &drum, T).unwrap().shape;
    let edge = edge_near(&m, &part, front);
    agree(
        "round beside a boss",
        &m,
        &part,
        &|d| BlendRequest::new().round([edge.clone()], d),
        8.0,
    );
    agree(
        "chamfer beside a boss",
        &m,
        &part,
        &|d| BlendRequest::new().chamfer([edge.clone()], d),
        8.0,
    );
    // A spherical pocket of radius 1.5 opening on the top at (10, 3, 10.5).
    let mut m = Model::new();
    let b = block(&mut m, (20.0, 20.0, 10.0));
    let ball = ogeom_algo::make_sphere(&mut m, frame(Point::new(10.0, 3.0, 10.5)), 1.5, T)
        .unwrap()
        .shape;
    let part = ogeom_bool::cut(&mut m, &b, &ball, T).unwrap().shape;
    let edge = edge_near(&m, &part, front);
    agree(
        "round beside a pocket",
        &m,
        &part,
        &|d| BlendRequest::new().round([edge.clone()], d),
        8.0,
    );
    agree(
        "chamfer beside a pocket",
        &m,
        &part,
        &|d| BlendRequest::new().chamfer([edge.clone()], d),
        8.0,
    );
    // The box's top right edge rounded by 2 first: the top front edge
    // meets the round at its end.
    let mut m = Model::new();
    let b = block(&mut m, (20.0, 20.0, 10.0));
    let right = edge_near(&m, &b, Point::new(20.0, 10.0, 10.0));
    let part = BlendRequest::new()
        .round([right], 2.0)
        .build(&mut m, &b, T)
        .unwrap()
        .shape;
    let edge = edge_near(&m, &part, front);
    agree(
        "round beside a round",
        &m,
        &part,
        &|d| BlendRequest::new().round([edge.clone()], d),
        8.0,
    );
    agree(
        "chamfer beside a round",
        &m,
        &part,
        &|d| BlendRequest::new().chamfer([edge.clone()], d),
        8.0,
    );
}
