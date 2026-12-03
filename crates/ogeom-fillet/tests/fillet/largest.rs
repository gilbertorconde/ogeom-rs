//! The largest radius a round, and distance a chamfer, builds at, read
//! from the seat and confirmed by the build: every answer builds, and 5 %
//! past it is refused.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, Chamfer, Vary};
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

/// The edge of `s` passing nearest `p`, by 64 samples along each edge.
fn edge_near(m: &Model, s: &Shape, p: [f64; 3]) -> Shape {
    let q = Point::new(p[0], p[1], p[2]);
    let d = |e: &Shape| {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
        (0..=64)
            .map(|i| {
                c.point_at(a + (b - a) * f64::from(i) / 64.0, T)
                    .unwrap()
                    .distance(q)
            })
            .fold(f64::INFINITY, f64::min)
    };
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .min_by(|a, b| d(a).total_cmp(&d(b)))
        .unwrap()
}

fn plate(m: &mut Model) -> Shape {
    ogeom_algo::make_box(m, at(0.0, 0.0, 0.0), (20.0, 20.0, 2.0), T)
        .unwrap()
        .shape
}

/// Rounding `edges` at `r` builds a valid solid, and at `1.05 r` is
/// refused, each on a fresh copy of the model.
fn builds_at_and_refused_past(m: &Model, solid: &Shape, edges: &[Shape], r: f64) {
    let mut at = m.clone();
    let built = BlendRequest::new()
        .round(edges.iter().cloned(), r)
        .build(&mut at, solid, T)
        .unwrap_or_else(|e| panic!("rounding at the largest radius {r}: {e}"));
    let diagnosis = ogeom_algo::check(&at, &built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let mut past = m.clone();
    assert!(
        BlendRequest::new()
            .round(edges.iter().cloned(), 1.05 * r)
            .build(&mut past, solid, T)
            .is_err(),
        "rounding 5 % past the largest radius {r} builds"
    );
}

#[test]
fn a_plate_s_edge_rounds_at_most_its_thickness() {
    let mut m = Model::new();
    let plate = plate(&mut m);
    let edge = edge_near(&m, &plate, [10.0, 0.0, 2.0]);
    let r = BlendRequest::new()
        .round([edge.clone()], 1.0)
        .largest(&m, &plate, Vary::Scale, 10.0, T)
        .unwrap()
        .unwrap();
    assert!((2.0 - 1e-6..=2.0).contains(&r), "largest radius {r}");
    builds_at_and_refused_past(&m, &plate, &[edge], r);
}

/// Past the plate's 2 mm thickness (2.1) the bevel rolls over the side's
/// foot onto the floor as a notch (ADR 0001, amendment "M5b"): the plate
/// less the region past the bevel's plane, its section 2 x 0.1 + 2 x 2 / 2
/// along the 20. So the largest distance is not the seat's 2 but where the
/// notch's setbacks cross on the end faces, the bevel's plane through the
/// plate's far bottom edge: 20 + 2.
#[test]
fn a_plate_s_edge_chamfers_past_its_thickness_as_a_notch() {
    let mut m = Model::new();
    let plate = plate(&mut m);
    let edge = edge_near(&m, &plate, [10.0, 0.0, 2.0]);
    let side = |r: f64| vec![(edge.clone(), Chamfer::Symmetric(r))];
    let d = BlendRequest::new()
        .edge(edge.clone(), Chamfer::Symmetric(1.0))
        .largest(&m, &plate, Vary::Scale, 30.0, T)
        .unwrap()
        .unwrap();
    assert!(
        (22.0 * (1.0 - 1e-4)..=22.0).contains(&d),
        "largest distance {d}"
    );
    let mut at = m.clone();
    let built = side(d)
        .iter()
        .fold(BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut at, &plate, T)
        .unwrap();
    assert!(ogeom_algo::check(&at, &built.shape, T).unwrap().is_valid());
    let mut past = m.clone();
    assert!(
        side(1.05 * d)
            .iter()
            .fold(BlendRequest::new(), |r, (e, s)| r
                .edge(e.clone(), s.clone()))
            .build(&mut past, &plate, T)
            .is_err()
    );
    let mut past = m.clone();
    let notched = side(2.1)
        .iter()
        .fold(BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut past, &plate, T)
        .unwrap();
    assert!(
        ogeom_algo::check(&past, &notched.shape, T)
            .unwrap()
            .is_valid()
    );
    let got =
        ogeom_algo::volume_properties(&past, &notched.shape, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    let want = 20.0 * 20.0 * 2.0 - 20.0 * (2.0 * 0.1 + 2.0 * 2.0 / 2.0);
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}

#[test]
fn a_chamfer_s_distances_scale_until_the_bevel_passes_the_far_bottom_edge() {
    // Three along the top and one down the 2 mm side: the side's leg
    // reaches the bottom at a scale of 2, and the bevel notches on past
    // it until its plane passes the plate's far bottom edge, 20 across
    // and 2 down, at 20 / 3 + 2.
    let mut m = Model::new();
    let plate = plate(&mut m);
    let edge = edge_near(&m, &plate, [10.0, 0.0, 2.0]);
    let top = ogeom_topo::ancestors_of(&m, &plate, &edge, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| ogeom_algo::shape_bounds(&m, f, T).unwrap().low().unwrap().z > 1.0)
        .unwrap();
    let spec = Chamfer::Distances {
        face: top,
        on_face: 3.0,
        on_other: 1.0,
    };
    let s = BlendRequest::new()
        .edge(edge, spec)
        .largest(&m, &plate, Vary::Scale, 10.0, T)
        .unwrap()
        .unwrap();
    let exact = 20.0 / 3.0 + 2.0;
    assert!(
        (exact * (1.0 - 1e-4)..=exact).contains(&s),
        "largest scale {s} against {exact}"
    );
}

#[test]
fn a_plate_rounds_all_round_at_most_half_its_thickness() {
    // Every edge of a 2 mm plate: the bands either side of the wall meet
    // at a radius of 1.
    let mut m = Model::new();
    let plate = plate(&mut m);
    let all = explore_unique(&m, &plate, ShapeType::Edge).unwrap();
    let r = BlendRequest::new()
        .round(all.iter().cloned(), 1.0)
        .largest(&m, &plate, Vary::Scale, 10.0, T)
        .unwrap()
        .unwrap();
    assert!((1.0 - 1e-6..=1.0).contains(&r), "largest radius {r}");
    builds_at_and_refused_past(&m, &plate, &all, r);
}

#[test]
fn a_prism_built_plate_rounds_all_round_at_most_half_its_thickness() {
    // The same plate as a prism of a square: its top is its bottom placed
    // up the sweep, so a side's top and bottom edges have vertices of the
    // same nodes in different places, and are no corner mates.
    let mut m = Model::new();
    let wire = ogeom_algo::make_polygon(
        &mut m,
        &[
            Point::new(0.0, 0.0, 0.0),
            Point::new(20.0, 0.0, 0.0),
            Point::new(20.0, 20.0, 0.0),
            Point::new(0.0, 20.0, 0.0),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let plane = ogeom_geom::PlaneSurface::over(
        ogeom_math::Plane::through(Point::new(0.0, 0.0, 0.0), Direction::Z),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(&mut m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    let plate = ogeom_algo::make_prism(&mut m, &face, ogeom_math::Vector::new(0.0, 0.0, 2.0), T)
        .unwrap()
        .shape;
    let all = explore_unique(&m, &plate, ShapeType::Edge).unwrap();
    let r = BlendRequest::new()
        .round(all.iter().cloned(), 1.0)
        .largest(&m, &plate, Vary::Scale, 10.0, T)
        .unwrap()
        .unwrap();
    assert!((1.0 - 1e-6..=1.0).contains(&r), "largest radius {r}");
    builds_at_and_refused_past(&m, &plate, &all, r);
}

#[test]
fn a_cone_rim_rounds_at_most_where_its_wall_ends() {
    // A frustum of radii 6 and 5, 2 high: the wall's generator is √5
    // long, and the rim's faces turn by acos(1/√5), so the wall's contact
    // reaches the base at √5 / tan(acos(1/√5) / 2).
    let mut m = Model::new();
    let cone = ogeom_algo::make_cone(&mut m, Frame::WORLD, 6.0, 5.0, 2.0, T)
        .unwrap()
        .shape;
    let rim = edge_near(&m, &cone, [5.0, 0.0, 2.0]);
    let r = BlendRequest::new()
        .round([rim.clone()], 1.0)
        .largest(&m, &cone, Vary::Scale, 10.0, T)
        .unwrap()
        .unwrap();
    let exact = 5.0_f64.sqrt() / ((1.0 / 5.0_f64.sqrt()).acos() / 2.0).tan();
    // The band's build fails within a few ten-thousandths of the base rim,
    // short of the exact limit; the answer is what builds.
    assert!(
        (exact * (1.0 - 1e-4)..=exact).contains(&r),
        "largest radius {r} against {exact}"
    );
    builds_at_and_refused_past(&m, &cone, std::slice::from_ref(&rim), r);
}

#[test]
fn a_bore_rim_on_a_drum_rounds_at_most_where_its_wall_ends() {
    // A blind bore of radius 3 sunk into a drum of radius 10 to a floor 1
    // under its crown: the rim rides the drum, and the round's contact
    // walks down the bore's wall to the floor.
    let mut m = Model::new();
    let drum = ogeom_algo::make_cylinder(
        &mut m,
        Frame::new(Point::new(-15.0, 0.0, 0.0), Direction::X, Direction::Y, T).unwrap(),
        10.0,
        30.0,
        T,
    )
    .unwrap()
    .shape;
    let tool = ogeom_algo::make_cylinder(&mut m, at(0.0, 0.0, 9.0), 3.0, 5.0, T)
        .unwrap()
        .shape;
    let bored = ogeom_bool::cut(&mut m, &drum, &tool, T).unwrap().shape;
    let rim = edge_near(&m, &bored, [0.0, 3.0, 91.0_f64.sqrt()]);
    let r = BlendRequest::new()
        .round([rim.clone()], 1.0)
        .largest(&m, &bored, Vary::Scale, 10.0, T)
        .unwrap()
        .unwrap();
    // The wall stands between 0.54 and 1 deep, and the faces turn by more
    // than a right angle.
    assert!(r > 0.3 && r < 0.54, "largest radius {r}");
    let mut at = m.clone();
    let built = BlendRequest::new()
        .round([rim.clone()], r)
        .build(&mut at, &bored, T)
        .unwrap();
    assert!(ogeom_algo::check(&at, &built.shape, T).unwrap().is_valid());
}

#[test]
fn a_radius_up_to_less_than_the_seat_takes_answers_up_to() {
    let mut m = Model::new();
    let plate = plate(&mut m);
    let edge = edge_near(&m, &plate, [10.0, 0.0, 2.0]);
    assert_eq!(
        BlendRequest::new()
            .round([edge.clone()], 1.0)
            .largest(&m, &plate, Vary::Scale, 0.5, T)
            .unwrap(),
        Some(0.5)
    );
}
