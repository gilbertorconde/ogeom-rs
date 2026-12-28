//! Blends on a part whose only curved faces are features standing apart
//! from them: an L-bracket with holes through its base and its upright, or
//! a boss on its base. The features are taken off a copy, the blends built
//! there, and the features put back (ADR 0001, amendment "features standing
//! apart").
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;
use ogeom_core::{OgeomError, Tolerances};
use ogeom_fillet::{BlendRequest, BlendSection, Chamfer};
use ogeom_geom::{Curve3d as _, SurfaceGeometry};
use ogeom_math::{Axis, Direction, Frame, Point, Transform, Vector};
use ogeom_topo::{Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The radius of each hole.
const HOLE: f64 = 2.0;

fn edge_near(m: &Model, s: &Shape, q: Point) -> Shape {
    let d = |e: &Shape| {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
        c.point_at(f64::midpoint(a, b), T).unwrap().distance(q)
    };
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .min_by(|a, b| d(a).total_cmp(&d(b)))
        .unwrap()
}

fn volume(m: &Model, s: &Shape) -> f64 {
    let deflection = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    ogeom_algo::volume_properties(m, s, deflection, T)
        .unwrap()
        .mass
}

fn frame(origin: Point, z: Direction) -> Frame {
    let x = if z == Direction::X {
        Direction::Y
    } else {
        Direction::X
    };
    Frame::new(origin, z, x, T).unwrap()
}

/// What the bracket carries beside its corner.
#[derive(Clone, Copy)]
enum Features {
    None,
    /// A hole through the base at `(x, y)` and one through the upright
    /// along x at `(y, z) = (10, 14)`.
    Holes {
        x: f64,
        y: f64,
    },
    /// A pin hole of radius `r` through the base at `(x, y)`.
    Pin {
        x: f64,
        y: f64,
        r: f64,
    },
    /// A boss of radius `r` and height 3 on the base's top at `(x, y)`.
    Boss {
        x: f64,
        y: f64,
        r: f64,
    },
}

/// The L-bracket: a base 20 x 20 x 5 and an upright 5 x 20 x 20, with
/// `features`.
fn bracket(m: &mut Model, features: Features) -> Shape {
    let base = ogeom_algo::make_box(m, frame(Point::ORIGIN, Direction::Z), (20.0, 20.0, 5.0), T)
        .unwrap()
        .shape;
    let upright = ogeom_algo::make_box(m, frame(Point::ORIGIN, Direction::Z), (5.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let mut l = ogeom_bool::fuse(m, &base, &upright, T).unwrap().shape;
    let drum = |m: &mut Model, at: Point, z: Direction, r: f64, h: f64| {
        ogeom_algo::make_cylinder(m, frame(at, z), r, h, T)
            .unwrap()
            .shape
    };
    match features {
        Features::None => {}
        Features::Holes { x, y } => {
            let through_base = drum(m, Point::new(x, y, -1.0), Direction::Z, HOLE, 7.0);
            let through_upright = drum(m, Point::new(-1.0, 10.0, 14.0), Direction::X, HOLE, 7.0);
            l = ogeom_bool::cut(m, &l, &through_base, T).unwrap().shape;
            l = ogeom_bool::cut(m, &l, &through_upright, T).unwrap().shape;
        }
        Features::Pin { x, y, r } => {
            let pin = drum(m, Point::new(x, y, -1.0), Direction::Z, r, 7.0);
            l = ogeom_bool::cut(m, &l, &pin, T).unwrap().shape;
        }
        Features::Boss { x, y, r } => {
            let boss = drum(m, Point::new(x, y, 5.0), Direction::Z, r, 3.0);
            l = ogeom_bool::fuse(m, &l, &boss, T).unwrap().shape;
        }
    }
    l
}

/// The front edge along the base's top (convex) and the re-entrant edge
/// (concave), meeting at (5, 0, 5), and the upright's front edge (convex).
fn corner_edges(m: &Model, l: &Shape) -> [Shape; 3] {
    [
        edge_near(m, l, Point::new(12.5, 0.0, 5.0)),
        edge_near(m, l, Point::new(5.0, 10.0, 5.0)),
        edge_near(m, l, Point::new(5.0, 0.0, 12.5)),
    ]
}

/// Whether `s` has a face on a cylinder of `radius` about the line through
/// `through` along `along`.
fn has_drum(m: &Model, s: &Shape, radius: f64, through: Point, along: Vector) -> bool {
    explore_unique(m, s, ShapeType::Face)
        .unwrap()
        .iter()
        .any(|f| {
            let NodeData::Face(data) = m.node(f).unwrap().data() else {
                return false;
            };
            let Some(SurfaceGeometry::Cylinder(c)) = m.geometry().surface(data.surface) else {
                return false;
            };
            let placement = f.transform(m.datums()).unwrap();
            let axis = c.cylinder().axis();
            let (o, d) = (
                placement.apply(axis.location),
                placement.apply_vector(axis.direction.vector()),
            );
            let off = through - o;
            (c.cylinder().radius() - radius).abs() <= 1e-9
                && d.cross(along).magnitude() <= 1e-9
                && (off - d * off.dot(d)).magnitude() <= 1e-9
        })
}

/// The front edge and the re-entrant edge of a bracket with a hole through
/// its base and one through its upright, both clear of the corner, round
/// at one radius as the plain bracket's do: the convex band on the drum
/// about (x, r, 5 - r), the concave one on the drum about (5 + r, y,
/// 5 + r), each hole's wall still whole, and the volume the plain
/// bracket's rounded less the two holes'. Before, the holes alone made the
/// corner of both kinds refuse.
#[test]
fn a_corner_of_both_kinds_rounds_beside_holes_as_on_the_plain_bracket() {
    let r = 1.5;
    let rounded = |features: Features| {
        let mut m = Model::new();
        let l = bracket(&mut m, features);
        let [front, crease, _] = corner_edges(&m, &l);
        let built = BlendRequest::new()
            .round([front.clone(), crease], r)
            .build(&mut m, &l, T)
            .unwrap();
        assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
        // The front edge's band is named in the history and stands in the
        // result.
        let faces = explore_unique(&m, &built.shape, ShapeType::Face).unwrap();
        let bands = built.history.generated(&front);
        assert!(!bands.is_empty() && bands.iter().all(|b| faces.iter().any(|f| f.is_same(b))));
        (volume(&m, &built.shape), m, built.shape)
    };
    let (plain, _, _) = rounded(Features::None);
    let (holed, m, shape) = rounded(Features::Holes { x: 14.0, y: 10.0 });
    let holes = 2.0 * PI * HOLE * HOLE * 5.0;
    assert!(
        (plain - holes - holed).abs() <= 1e-3,
        "plain {plain} less the holes {holes} is not {holed}"
    );
    assert!(has_drum(
        &m,
        &shape,
        r,
        Point::new(10.0, r, 5.0 - r),
        Vector::X
    ));
    assert!(has_drum(
        &m,
        &shape,
        r,
        Point::new(5.0 + r, 10.0, 5.0 + r),
        Vector::Y
    ));
    assert!(has_drum(
        &m,
        &shape,
        HOLE,
        Point::new(14.0, 10.0, 0.0),
        Vector::Z
    ));
    assert!(has_drum(
        &m,
        &shape,
        HOLE,
        Point::new(0.0, 10.0, 14.0),
        Vector::X
    ));
}

/// Every route a request takes reaches the copy: bevels at the corner and
/// a round beside a bevel there build beside the holes as on the plain
/// bracket, each the plain bracket's less the holes.
#[test]
fn bevels_and_mixed_blends_build_beside_holes_as_on_the_plain_bracket() {
    let requests: [fn([Shape; 3]) -> BlendRequest; 2] = [
        |[front, crease, upright]| BlendRequest::new().chamfer([front, crease, upright], 1.0),
        |[front, crease, _]| {
            BlendRequest::new()
                .edge(crease, BlendSection::Round(2.0))
                .edge(front, Chamfer::Symmetric(1.0))
        },
    ];
    for (k, request) in requests.iter().enumerate() {
        let built = |features: Features| {
            let mut m = Model::new();
            let l = bracket(&mut m, features);
            let shape = request(corner_edges(&m, &l))
                .build(&mut m, &l, T)
                .unwrap_or_else(|e| panic!("request {k}: {e}"))
                .shape;
            assert!(ogeom_algo::check(&m, &shape, T).unwrap().is_valid());
            volume(&m, &shape)
        };
        let plain = built(Features::None);
        let holed = built(Features::Holes { x: 14.0, y: 10.0 });
        let holes = 2.0 * PI * HOLE * HOLE * 5.0;
        assert!(
            (plain - holes - holed).abs() <= 1e-3,
            "request {k}: plain {plain} less the holes {holes} is not {holed}"
        );
    }
}

/// A boss standing on the base clear of the corner is put back whole: the
/// corner rounded beside it is the plain bracket's with the boss added.
#[test]
fn a_corner_of_both_kinds_rounds_beside_a_boss() {
    let r = 1.5;
    let rounded = |features: Features| {
        let mut m = Model::new();
        let l = bracket(&mut m, features);
        let [front, crease, _] = corner_edges(&m, &l);
        let shape = BlendRequest::new()
            .round([front, crease], r)
            .build(&mut m, &l, T)
            .unwrap()
            .shape;
        assert!(ogeom_algo::check(&m, &shape, T).unwrap().is_valid());
        volume(&m, &shape)
    };
    let plain = rounded(Features::None);
    let bossed = rounded(Features::Boss {
        x: 14.0,
        y: 12.0,
        r: HOLE,
    });
    let boss = PI * HOLE * HOLE * 3.0;
    assert!(
        (plain + boss - bossed).abs() <= 1e-3,
        "plain {plain} with the boss {boss} is not {bossed}"
    );
}

/// A feature the corner's blends reach is not set aside: a hole whose
/// mouth the front band's contact crosses, a pin hole under the front band,
/// a hole the concave band's fill would rest across, a pin hole whose
/// mouth the fill would cap whole, and a boss of radius 0.4 at x = 5.8,
/// clear of the upright's wall at x = 5 and inside the fill's reach of
/// 6.5, which the fill would bury, are refused by name, not built over.
#[test]
fn features_the_blends_reach_are_refused_as_before() {
    let r = 1.5;
    for (what, features) in [
        (
            "a hole across the convex contact",
            Features::Holes { x: 14.0, y: 2.5 },
        ),
        (
            "a pin hole under the convex band",
            Features::Pin {
                x: 14.0,
                y: 0.75,
                r: 0.4,
            },
        ),
        (
            "a hole across the concave contact",
            Features::Holes { x: 7.5, y: 10.0 },
        ),
        (
            "a pin hole under the concave fill",
            Features::Pin {
                x: 5.8,
                y: 10.0,
                r: 0.4,
            },
        ),
        (
            "a boss in the concave fill",
            Features::Boss {
                x: 5.8,
                y: 10.0,
                r: 0.4,
            },
        ),
    ] {
        let mut m = Model::new();
        let l = bracket(&mut m, features);
        let [front, crease, _] = corner_edges(&m, &l);
        let built = BlendRequest::new()
            .round([front, crease], r)
            .build(&mut m, &l, T);
        assert!(
            matches!(built, Err(OgeomError::Construction(_))),
            "{what}: {:?}",
            built.map(|b| b.shape)
        );
    }
}

/// `l` turned by `angle` about `axis`, the turn baked into its geometry,
/// with the turn.
fn turned(m: &mut Model, l: &Shape, axis: Axis, angle: f64) -> (Shape, Transform) {
    let turn = Transform::rotation(axis, angle);
    let moved = ogeom_algo::transformed(m, l, turn).unwrap().shape;
    (ogeom_algo::baked_shape(m, &moved, T).unwrap().shape, turn)
}

/// A concave bevel whose fill would cap a pin hole's mouth, on a bracket
/// turned an eighth of a turn about its crease's foot: refused by name,
/// never built with the hole sealed under the fill.
#[test]
fn a_fill_over_a_pin_holes_mouth_on_a_turned_bracket_is_refused() {
    let mut m = Model::new();
    let l = bracket(
        &mut m,
        Features::Pin {
            x: 5.4,
            y: 10.0,
            r: 0.2,
        },
    );
    let axis = Axis {
        location: Point::new(5.0, 0.0, 5.0),
        direction: Direction::Y,
    };
    let (l, turn) = turned(&mut m, &l, axis, -PI / 4.0);
    let front = edge_near(&m, &l, turn.apply(Point::new(12.5, 0.0, 5.0)));
    let crease = edge_near(&m, &l, turn.apply(Point::new(5.0, 10.0, 5.0)));
    match BlendRequest::new()
        .chamfer([front, crease], 2.0)
        .build(&mut m, &l, T)
    {
        Err(OgeomError::Construction(_)) => {}
        Ok(built) => {
            let above = turn.apply(Point::new(5.4, 10.0, 6.5));
            let at = ogeom_algo::classify_in_solid_exact(&m, &built.shape, above, T).unwrap();
            panic!("built, the hole's line above its mouth {at:?}");
        }
        Err(e) => panic!("refused, not by name: {e}"),
    }
}

/// A convex bevel whose cut takes the ground under a thin boss, on a
/// bracket turned an eighth of a turn about the x axis: refused by name,
/// never built with the boss standing loose.
#[test]
fn a_cut_under_a_boss_on_a_turned_bracket_is_refused() {
    let mut m = Model::new();
    let l = bracket(
        &mut m,
        Features::Boss {
            x: 14.0,
            y: 0.4,
            r: 0.2,
        },
    );
    let axis = Axis {
        location: Point::new(0.0, 0.0, 5.0),
        direction: Direction::X,
    };
    let (l, turn) = turned(&mut m, &l, axis, -PI / 4.0);
    let front = edge_near(&m, &l, turn.apply(Point::new(12.5, 0.0, 5.0)));
    let crease = edge_near(&m, &l, turn.apply(Point::new(5.0, 10.0, 5.0)));
    match BlendRequest::new()
        .chamfer([front, crease], 2.0)
        .build(&mut m, &l, T)
    {
        Err(OgeomError::Construction(_)) => {}
        Ok(built) => panic!(
            "built a {:?} of {} solids",
            m.kind_of(&built.shape).unwrap(),
            explore_unique(&m, &built.shape, ShapeType::Solid)
                .unwrap()
                .len()
        ),
        Err(e) => panic!("refused, not by name: {e}"),
    }
}

/// A section across x and z of an L whose upright leans back on a bevel at
/// `x + z = 12`, run 20 along y: the concave bevel at the crease (5, y, 5)
/// lies on that plane too, facing the other way.
fn leaning_bracket(m: &mut Model) -> Shape {
    let points: Vec<Point> = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 5.0),
        (5.0, 5.0),
        (5.0, 20.0),
        (-8.0, 20.0),
        (0.0, 12.0),
    ]
    .iter()
    .map(|&(x, z)| Point::new(x, 0.0, z))
    .collect();
    let wire = ogeom_algo::make_polygon(m, &points, true, T).unwrap().shape;
    let plane = ogeom_geom::PlaneSurface::over(
        ogeom_math::Plane::through(Point::ORIGIN, Direction::Y),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    ogeom_algo::make_prism(m, &face, Vector::new(0.0, 20.0, 0.0), T)
        .unwrap()
        .shape
}

/// A concave bevel on the leaning bracket's crease, whose fill would cap a
/// pin hole's mouth: its face lies on the plane of the back bevel, which
/// must not hide it from the reading of what the blends reach. Refused by
/// name, never built with the hole sealed.
#[test]
fn a_fill_on_the_plane_of_another_face_over_a_pin_hole_is_refused() {
    let mut m = Model::new();
    let l = leaning_bracket(&mut m);
    let pin = ogeom_algo::make_cylinder(
        &mut m,
        frame(Point::new(5.8, 10.0, -1.0), Direction::Z),
        0.4,
        7.0,
        T,
    )
    .unwrap()
    .shape;
    let l = ogeom_bool::cut(&mut m, &l, &pin, T).unwrap().shape;
    let crease = edge_near(&m, &l, Point::new(5.0, 10.0, 5.0));
    match BlendRequest::new()
        .chamfer([crease], 2.0)
        .build(&mut m, &l, T)
    {
        Err(OgeomError::Construction(_)) => {}
        Ok(built) => {
            let above = Point::new(5.8, 10.0, 5.5);
            let at = ogeom_algo::classify_in_solid_exact(&m, &built.shape, above, T).unwrap();
            panic!("built, the hole's line above its mouth {at:?}");
        }
        Err(e) => panic!("refused, not by name: {e}"),
    }
}

/// The volume a round of radius `rho` takes from the rim of a hole of
/// radius `hole` through a planar face: the corner region between the wall and
/// the face less the quarter disc, `rho^2 (1 - pi/4)` across, swept round
/// the hole's axis at its centroid, `rho (10 - 3 pi) / (3 (4 - pi))` out
/// from the rim (Pappus).
fn rim_ring(hole: f64, rho: f64) -> f64 {
    let across = rho * rho * (1.0 - PI / 4.0);
    let centroid = hole + rho * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    2.0 * PI * centroid * across
}

/// The corner's rounds asked with a hole's top rim, at one radius: the
/// rounds engine takes the corner and the rim as groups standing apart,
/// the corner built with the holes set aside. The result is the corner's
/// rounds beside the holes less the ring the rim's round takes, in closed
/// form.
#[test]
fn a_corner_asked_with_a_holes_rim_rounds_as_groups_apart() {
    let r = 1.5;
    let corner = |with_rim: bool| {
        let mut m = Model::new();
        let l = bracket(&mut m, Features::Holes { x: 14.0, y: 10.0 });
        let [front, crease, _] = corner_edges(&m, &l);
        let mut edges = vec![front, crease];
        if with_rim {
            edges.push(edge_near(&m, &l, Point::new(14.0 + HOLE, 10.0, 5.0)));
        }
        let built = BlendRequest::new()
            .round(edges, r)
            .build(&mut m, &l, T)
            .unwrap();
        assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
        volume(&m, &built.shape)
    };
    let alone = corner(false);
    let with_rim = corner(true);
    let ring = rim_ring(HOLE, r);
    assert!(
        (alone - ring - with_rim).abs() <= 1e-3,
        "the corner's rounds {alone} less the rim's ring {ring} is not {with_rim}"
    );
}

/// A request asked of a bracket, given its corner's edges.
type Asked = fn(&Model, &Shape, [Shape; 3]) -> BlendRequest;

/// Each section that names a face reaches the copy through that face's
/// image: a bevel of two distances and one at an angle along the front
/// edge, each with a round of the crease, build beside the holes as on the
/// plain bracket, less the holes.
#[test]
fn sections_naming_a_face_build_beside_holes_as_on_the_plain_bracket() {
    let requests: [Asked; 2] = [
        |m, l, [front, crease, _]| {
            let face = top_face(m, l);
            BlendRequest::new()
                .edge(crease, BlendSection::Round(1.5))
                .edge(
                    front,
                    Chamfer::Distances {
                        face,
                        on_face: 1.0,
                        on_other: 0.6,
                    },
                )
        },
        |m, l, [front, crease, _]| {
            let face = top_face(m, l);
            BlendRequest::new()
                .edge(crease, BlendSection::Round(1.5))
                .edge(
                    front,
                    Chamfer::Angle {
                        face,
                        distance: 1.0,
                        angle: PI / 6.0,
                    },
                )
        },
    ];
    for (k, request) in requests.iter().enumerate() {
        let built = |features: Features| {
            let mut m = Model::new();
            let l = bracket(&mut m, features);
            let shape = request(&m, &l, corner_edges(&m, &l))
                .build(&mut m, &l, T)
                .unwrap_or_else(|e| panic!("request {k}: {e}"))
                .shape;
            assert!(ogeom_algo::check(&m, &shape, T).unwrap().is_valid());
            volume(&m, &shape)
        };
        let plain = built(Features::None);
        let holed = built(Features::Holes { x: 14.0, y: 10.0 });
        let holes = 2.0 * PI * HOLE * HOLE * 5.0;
        assert!(
            (plain - holes - holed).abs() <= 1e-3,
            "request {k}: plain {plain} less the holes {holes} is not {holed}"
        );
    }
}

/// The base's top face of a bracket: the face on z = 5 reaching x = 20.
fn top_face(m: &Model, l: &Shape) -> Shape {
    explore_unique(m, l, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let b = ogeom_algo::shape_bounds(m, f, T).unwrap();
            let (lo, hi) = (b.low().unwrap(), b.high().unwrap());
            (lo.z - 5.0).abs() < 1e-3 && (hi.z - 5.0).abs() < 1e-3 && hi.x > 19.0
        })
        .unwrap()
}

/// Every reading of a request agrees beside the holes: the corner's bevels
/// build, the checked reading builds the same solid, the partial reading
/// leaves no edge sharp, the largest scale reads at least the size asked,
/// and the seat is the plain bracket's. On the bracket placed elsewhere (its placement not baked in) the
/// build is the same solid moved.
#[test]
fn every_reading_of_a_request_beside_holes_agrees() {
    let request = |[front, crease, upright]: [Shape; 3]| {
        BlendRequest::new().chamfer([front, crease, upright], 1.0)
    };
    let mut m = Model::new();
    let l = bracket(&mut m, Features::Holes { x: 14.0, y: 10.0 });
    let asked = request(corner_edges(&m, &l));
    let built = asked.build(&mut m, &l, T).unwrap();
    let whole = volume(&m, &built.shape);
    let checked = asked.build_checked(&mut m, &l, T).unwrap();
    assert!((volume(&m, &checked.shape) - whole).abs() <= 1e-6);
    let (partial, refused) = asked.build_partial(&mut m, &l, T).unwrap();
    assert!(refused.is_empty(), "{} edges left sharp", refused.len());
    assert!((volume(&m, &partial.shape) - whole).abs() <= 1e-6);
    let largest = asked
        .largest(&m, &l, ogeom_fillet::Vary::Scale, 1.0, T)
        .unwrap()
        .unwrap();
    assert!(
        largest >= 1.0 - ogeom_fillet::LIMIT_TOLERANCE,
        "largest {largest}"
    );
    // The seat, read without building, is the plain bracket's: the holes
    // stand apart from every face the corner's bevels seat on.
    let seat = asked
        .seat(&m, &l, ogeom_fillet::Vary::Scale, 4.0, T)
        .unwrap();
    let plain = bracket(&mut m, Features::None);
    let plain_seat = request(corner_edges(&m, &plain))
        .seat(&m, &plain, ogeom_fillet::Vary::Scale, 4.0, T)
        .unwrap();
    assert_eq!(seat, plain_seat);

    let shift = Vector::new(3.0, -2.0, 7.0);
    let placed = ogeom_algo::transformed(&mut m, &l, Transform::translation(shift))
        .unwrap()
        .shape;
    let moved: [Shape; 3] = corner_edges(&m, &l).map(|e| {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(&m, &e, T).unwrap().unwrap();
        edge_near(
            &m,
            &placed,
            c.point_at(f64::midpoint(a, b), T).unwrap() + shift,
        )
    });
    let on_placed = request(moved).build(&mut m, &placed, T).unwrap();
    assert!(
        ogeom_algo::check(&m, &on_placed.shape, T)
            .unwrap()
            .is_valid()
    );
    assert!((volume(&m, &on_placed.shape) - whole).abs() <= 1e-3);
}

/// The corner's rounds and bevels on a bracket with holes turned an eighth
/// of a turn about the crease's foot, its turn baked into its geometry:
/// each builds as on the plain bracket turned so, less the holes.
#[test]
fn blends_beside_holes_on_a_turned_bracket_build_as_on_the_plain_one() {
    let axis = Axis {
        location: Point::new(5.0, 0.0, 5.0),
        direction: Direction::Y,
    };
    let requests: [fn([Shape; 2]) -> BlendRequest; 2] = [
        |[front, crease]| BlendRequest::new().round([front, crease], 1.5),
        |[front, crease]| BlendRequest::new().chamfer([front, crease], 1.0),
    ];
    for (k, request) in requests.iter().enumerate() {
        let built = |features: Features| {
            let mut m = Model::new();
            let l = bracket(&mut m, features);
            let (l, turn) = turned(&mut m, &l, axis, -PI / 4.0);
            let front = edge_near(&m, &l, turn.apply(Point::new(12.5, 0.0, 5.0)));
            let crease = edge_near(&m, &l, turn.apply(Point::new(5.0, 10.0, 5.0)));
            let shape = request([front, crease])
                .build(&mut m, &l, T)
                .unwrap_or_else(|e| panic!("request {k}: {e}"))
                .shape;
            assert!(ogeom_algo::check(&m, &shape, T).unwrap().is_valid());
            volume(&m, &shape)
        };
        let plain = built(Features::None);
        let holed = built(Features::Holes { x: 14.0, y: 10.0 });
        let holes = 2.0 * PI * HOLE * HOLE * 5.0;
        assert!(
            (plain - holes - holed).abs() <= 1e-3,
            "request {k}: plain {plain} less the holes {holes} is not {holed}"
        );
    }
}

/// On the leaning bracket the concave bevel at the crease lies on the
/// plane of the back bevel, facing the other way; asked with a round of the
/// front edge, the corner builds beside a pin hole far from both, as on the
/// leaning bracket without it, less the pin hole.
#[test]
fn a_fill_on_the_plane_of_another_face_builds_beside_a_far_pin_hole() {
    let built = |pin: bool| {
        let mut m = Model::new();
        let mut l = leaning_bracket(&mut m);
        if pin {
            let drum = ogeom_algo::make_cylinder(
                &mut m,
                frame(Point::new(15.0, 10.0, -1.0), Direction::Z),
                0.4,
                7.0,
                T,
            )
            .unwrap()
            .shape;
            l = ogeom_bool::cut(&mut m, &l, &drum, T).unwrap().shape;
        }
        let front = edge_near(&m, &l, Point::new(12.5, 0.0, 5.0));
        let crease = edge_near(&m, &l, Point::new(5.0, 10.0, 5.0));
        let shape = BlendRequest::new()
            .edge(crease, Chamfer::Symmetric(2.0))
            .edge(front, BlendSection::Round(1.5))
            .build(&mut m, &l, T)
            .unwrap()
            .shape;
        assert!(ogeom_algo::check(&m, &shape, T).unwrap().is_valid());
        volume(&m, &shape)
    };
    let plain = built(false);
    let pinned = built(true);
    let pin = PI * 0.4 * 0.4 * 5.0;
    assert!(
        (plain - pin - pinned).abs() <= 1e-3,
        "plain {plain} less the pin hole {pin} is not {pinned}"
    );
}

/// A ball at the base's convex front corner reads only the corner's own
/// faces: beside the holes it builds as on the plain bracket, less the
/// holes, without setting the holes aside.
#[test]
fn a_vertex_round_beside_holes_builds_as_on_the_plain_bracket() {
    let corner = |m: &Model, l: &Shape| {
        explore_unique(m, l, ShapeType::Vertex)
            .unwrap()
            .into_iter()
            .find(|v| {
                let NodeData::Vertex(data) = m.node(v).unwrap().data() else {
                    return false;
                };
                data.point.distance(Point::new(20.0, 0.0, 5.0)) < 1e-9
            })
            .unwrap()
    };
    let built = |features: Features| {
        let mut m = Model::new();
        let l = bracket(&mut m, features);
        let v = corner(&m, &l);
        let shape = ogeom_fillet::round_vertex(&mut m, &l, &v, 1.5, T)
            .unwrap()
            .shape;
        assert!(ogeom_algo::check(&m, &shape, T).unwrap().is_valid());
        volume(&m, &shape)
    };
    let plain = built(Features::None);
    let holed = built(Features::Holes { x: 14.0, y: 10.0 });
    let holes = 2.0 * PI * HOLE * HOLE * 5.0;
    assert!(
        (plain - holes - holed).abs() <= 1e-3,
        "plain {plain} less the holes {holes} is not {holed}"
    );
}

/// The vertex of `s` at `p`.
fn vertex_at(m: &Model, s: &Shape, p: Point) -> Shape {
    explore_unique(m, s, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| {
            let NodeData::Vertex(data) = m.node(v).unwrap().data() else {
                return false;
            };
            data.point.distance(p) < 1e-9
        })
        .unwrap()
}

/// The cube of side 20 at the origin, with a hole of radius 1.5 through
/// it along z at `(5, 15)` when `holed`.
fn cube(m: &mut Model, holed: bool) -> Shape {
    let block = ogeom_algo::make_box(m, frame(Point::ORIGIN, Direction::Z), (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    if !holed {
        return block;
    }
    let drum = ogeom_algo::make_cylinder(
        m,
        frame(Point::new(5.0, 15.0, -1.0), Direction::Z),
        1.5,
        22.0,
        T,
    )
    .unwrap()
    .shape;
    ogeom_bool::cut(m, &block, &drum, T).unwrap().shape
}

/// A boss of radius 0.4 and height 3 on the cube's top at `(19, 1)`,
/// inside the cell a ball of radius 4 at the corner `(20, 0, 20)` cuts
/// from (`x` and `z` in `[16, 20]`, `y` in `[0, 4]`). The cut would take
/// the top under the boss's foot and leave the boss a solid of its own:
/// the vertex round refuses by name. Without the boss it builds one solid.
#[test]
fn a_vertex_round_whose_cell_holds_a_boss_is_refused() {
    let mut m = Model::new();
    let plain = cube(&mut m, false);
    let boss = ogeom_algo::make_cylinder(
        &mut m,
        frame(Point::new(19.0, 1.0, 20.0), Direction::Z),
        0.4,
        3.0,
        T,
    )
    .unwrap()
    .shape;
    let bossed = ogeom_bool::fuse(&mut m, &plain, &boss, T).unwrap().shape;
    let corner = Point::new(20.0, 0.0, 20.0);

    let v = vertex_at(&m, &plain, corner);
    let rounded = ogeom_fillet::round_vertex(&mut m, &plain, &v, 4.0, T).unwrap();
    let solids = explore_unique(&m, &rounded.shape, ShapeType::Solid).unwrap();
    assert_eq!(solids.len(), 1);

    let v = vertex_at(&m, &bossed, corner);
    let got = ogeom_fillet::round_vertex(&mut m, &bossed, &v, 4.0, T);
    assert!(
        matches!(got, Err(OgeomError::Construction(_))),
        "{:?}",
        got.map(|b| explore_unique(&m, &b.shape, ShapeType::Solid)
            .unwrap()
            .len())
    );
}

/// A pocket cut by a ball of radius 0.65 at `(19.5, 4.6, 19.5)`, opening
/// on the cube's right and top faces beside the edge up `y` from the
/// corner `(20, 0, 20)`. Its sphere dips 0.05 past the far wall `y = 4`
/// of the cell a ball of radius 4 cuts at that corner, where the cut takes
/// some of it, while every edge of it stays outside the cell. The solid
/// lies outside the pocket's sphere, so the one cut takes only space the
/// pocket already leaves empty: the corner rounds as the plain cube's
/// does, less the pocket, the same solid as the plain cube rounded and
/// then cut by the pocket's ball.
#[test]
fn a_vertex_round_whose_cell_a_pocket_dips_into_rounds_less_the_pocket() {
    let mut m = Model::new();
    let plain = cube(&mut m, false);
    let ball = ogeom_algo::make_sphere(
        &mut m,
        frame(Point::new(19.5, 4.6, 19.5), Direction::Z),
        0.65,
        T,
    )
    .unwrap()
    .shape;
    let pocketed = ogeom_bool::cut(&mut m, &plain, &ball, T).unwrap().shape;
    assert!(ogeom_algo::check(&m, &pocketed, T).unwrap().is_valid());
    let corner = Point::new(20.0, 0.0, 20.0);

    let v = vertex_at(&m, &plain, corner);
    let rounded = ogeom_fillet::round_vertex(&mut m, &plain, &v, 4.0, T)
        .unwrap()
        .shape;
    let then_cut = ogeom_bool::cut(&mut m, &rounded, &ball, T).unwrap().shape;

    let v = vertex_at(&m, &pocketed, corner);
    let got = ogeom_fillet::round_vertex(&mut m, &pocketed, &v, 4.0, T)
        .unwrap()
        .shape;
    assert!(ogeom_algo::check(&m, &got, T).unwrap().is_valid());
    let (got, want) = (volume(&m, &got), volume(&m, &then_cut));
    assert!((got - want).abs() <= 1e-6, "{got} against {want}");
}

/// The cube of side 40 at the origin.
fn cube40(m: &mut Model) -> Shape {
    ogeom_algo::make_box(m, frame(Point::ORIGIN, Direction::Z), (40.0, 40.0, 40.0), T)
        .unwrap()
        .shape
}

/// A boss of radius 3 at `(29, 11)` on the top of the cube of side 40, its
/// foot rounded by 0.8. Its round's torus reaches 4.6 from the boss's axis
/// on its far side, but the round's face only from 3 to 3.8, on the
/// heights from the top up; the block `[32, 40] x [0, 8] x [32, 40]` a
/// ball of radius 8 rounds the corner `(40, 0, 40)` in stands `3 sqrt 2`
/// from the axis and meets the torus only at the top's height, where it
/// stands 3.8 from the axis. The corner rounds as on the plain cube,
/// taking `(1 - pi/6) 8^3`.
#[test]
fn a_vertex_round_builds_beside_a_boss_with_a_rounded_foot() {
    let mut m = Model::new();
    let block = cube40(&mut m);
    let drum = ogeom_algo::make_cylinder(
        &mut m,
        frame(Point::new(29.0, 11.0, 39.0), Direction::Z),
        3.0,
        4.0,
        T,
    )
    .unwrap()
    .shape;
    let bossed = ogeom_bool::fuse(&mut m, &block, &drum, T).unwrap().shape;
    let foot = explore_unique(&m, &bossed, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(&m, e, T).unwrap().unwrap();
            let p = c.point_at(f64::midpoint(a, b), T).unwrap();
            (p.z - 40.0).abs() < 1e-9 && ((p.x - 29.0).hypot(p.y - 11.0) - 3.0).abs() < 1e-9
        })
        .unwrap();
    let part = BlendRequest::new()
        .round([foot], 0.8)
        .build(&mut m, &bossed, T)
        .unwrap()
        .shape;
    let before = volume(&m, &part);
    let v = vertex_at(&m, &part, Point::new(40.0, 0.0, 40.0));
    let rounded = ogeom_fillet::round_vertex(&mut m, &part, &v, 8.0, T)
        .unwrap()
        .shape;
    assert!(ogeom_algo::check(&m, &rounded, T).unwrap().is_valid());
    let taken = (1.0 - PI / 6.0) * 512.0;
    let took = before - volume(&m, &rounded);
    assert!((took - taken).abs() <= 1e-6, "took {took} for {taken}");
}

/// Spherical pockets beside the corner `(40, 0, 40)` of the cube of side
/// 40, opening on its right face, and on its top too, each dipping into
/// the block `[32, 40] x [0, 8] x [32, 40]` a ball of radius 8 rounds the
/// corner in; and a void of radius 1 inside that block, centred 6.5 from
/// the ball's centre `(32, 8, 32)` towards the corner, so wholly inside the
/// ball. The solid lies outside each sphere, so the corner's one cut takes
/// from it only what the plain cube's does: each rounds as the plain cube
/// rounded and then cut by the same ball, and keeps its void, the void
/// leaving `64000 - (1 - pi/6) 8^3 - 4 pi/3`.
#[test]
fn a_vertex_round_builds_beside_pockets_and_a_void() {
    let towards = Vector::new(1.0, -1.0, 1.0) / 3.0_f64.sqrt();
    let void = Point::new(32.0, 8.0, 32.0) + towards * 6.5;
    for (centre, radius) in [
        (Point::new(37.5, 10.2, 36.5), 3.0),
        (Point::new(38.0, 9.8, 37.8), 2.6),
        (void, 1.0),
    ] {
        let mut m = Model::new();
        let plain = cube40(&mut m);
        let ball = ogeom_algo::make_sphere(&mut m, frame(centre, Direction::Z), radius, T)
            .unwrap()
            .shape;
        let part = ogeom_bool::cut(&mut m, &plain, &ball, T).unwrap().shape;
        let corner = Point::new(40.0, 0.0, 40.0);
        let v = vertex_at(&m, &plain, corner);
        let rounded = ogeom_fillet::round_vertex(&mut m, &plain, &v, 8.0, T)
            .unwrap()
            .shape;
        let then_cut = ogeom_bool::cut(&mut m, &rounded, &ball, T).unwrap().shape;
        let v = vertex_at(&m, &part, corner);
        let got = ogeom_fillet::round_vertex(&mut m, &part, &v, 8.0, T)
            .unwrap_or_else(|e| panic!("{centre:?} of radius {radius}: {e}"))
            .shape;
        assert!(ogeom_algo::check(&m, &got, T).unwrap().is_valid());
        let shells = |s: &Shape| explore_unique(&m, s, ShapeType::Shell).unwrap().len();
        assert_eq!(shells(&got), shells(&part), "{centre:?}");
        let (got, want) = (volume(&m, &got), volume(&m, &then_cut));
        assert!(
            (got - want).abs() <= 1e-6,
            "{centre:?} of radius {radius}: {got} against {want}"
        );
        if centre == void {
            let want = 64000.0 - (1.0 - PI / 6.0) * 512.0 - 4.0 * PI / 3.0;
            assert!((got - want).abs() <= 1e-6, "the void: {got} against {want}");
        }
    }
}

/// A void of radius 1 inside the ball of radius 8 that rounds the corner
/// `(40, 0, 40)` of the cube of side 40, centred 7 from the ball's centre
/// towards the corner: it touches the ball's sphere from inside, and the
/// cut would leave the ball's sphere and the void's meeting at one point.
/// The round refuses by name.
#[test]
fn a_vertex_round_refuses_a_void_touching_its_ball() {
    let towards = Vector::new(1.0, -1.0, 1.0) / 3.0_f64.sqrt();
    let centre = Point::new(32.0, 8.0, 32.0) + towards * 7.0;
    let mut m = Model::new();
    let plain = cube40(&mut m);
    let ball = ogeom_algo::make_sphere(&mut m, frame(centre, Direction::Z), 1.0, T)
        .unwrap()
        .shape;
    let part = ogeom_bool::cut(&mut m, &plain, &ball, T).unwrap().shape;
    let v = vertex_at(&m, &part, Point::new(40.0, 0.0, 40.0));
    let err = ogeom_fillet::round_vertex(&mut m, &part, &v, 8.0, T).unwrap_err();
    assert!(
        matches!(err, OgeomError::Construction(_))
            && err
                .to_string()
                .contains("lies inside the ball's corner cell"),
        "{err}"
    );
}

/// Holes and bosses beside the corner `(40, 0, 40)` of a cube of side 40,
/// each standing clear of the block `[32, 40] x [0, 8] x [32, 40]` a ball
/// of radius 8 rounds the corner in, though its box overlaps the block's:
/// a hole and a boss of radius 3 centred `3 sqrt 2` from the block's near
/// edge, and a hole of radius 2.5 centred `2 sqrt 2` from it. The corner rounds
/// as on the plain cube, taking `(1 - pi/6) 8^3` from each. A hole of
/// radius 3.2 centred 3 from the block's side runs into it, and the round
/// refuses by name.
#[test]
fn a_vertex_round_builds_beside_turned_features_clear_of_its_cell() {
    let corner = Point::new(40.0, 0.0, 40.0);
    let taken = (1.0 - PI / 6.0) * 512.0;
    for (x, y, radius, boss, clear) in [
        (29.0, 11.0, 3.0, false, true),
        (30.0, 10.0, 2.5, false, true),
        (29.0, 11.0, 3.0, true, true),
        (29.0, 5.0, 3.2, false, false),
    ] {
        let mut m = Model::new();
        let world = frame(Point::ORIGIN, Direction::Z);
        let block = ogeom_algo::make_box(&mut m, world, (40.0, 40.0, 40.0), T)
            .unwrap()
            .shape;
        let (from, height) = if boss { (39.0, 4.0) } else { (-1.0, 42.0) };
        let foot = frame(Point::new(x, y, from), Direction::Z);
        let drum = ogeom_algo::make_cylinder(&mut m, foot, radius, height, T)
            .unwrap()
            .shape;
        let part = if boss {
            ogeom_bool::fuse(&mut m, &block, &drum, T).unwrap().shape
        } else {
            ogeom_bool::cut(&mut m, &block, &drum, T).unwrap().shape
        };
        let before = volume(&m, &part);
        let v = vertex_at(&m, &part, corner);
        let got = ogeom_fillet::round_vertex(&mut m, &part, &v, 8.0, T);
        if !clear {
            assert!(
                matches!(&got, Err(OgeomError::Construction(e)) if e.to_string().contains("another feature")),
                "({x}, {y}) of radius {radius}: {:?}",
                got.map(|b| volume(&m, &b.shape))
            );
            continue;
        }
        let rounded = got.unwrap().shape;
        assert!(ogeom_algo::check(&m, &rounded, T).unwrap().is_valid());
        let after = volume(&m, &rounded);
        assert!(
            (before - after - taken).abs() <= 1e-6,
            "({x}, {y}) of radius {radius}, boss {boss}: took {} for {taken}",
            before - after
        );
    }
}

/// The setback corner at the cube's corner `(20, 0, 20)`, its bands of
/// radius 2 set back 5, beside a hole of radius 1.5 through the cube far
/// from it: built by `round_vertex_setback` and by
/// `round_vertex_setback_sharp` (the edge down `z` left sharp), as a
/// request with that setback builds it.
///
/// The oracle is in closed form, away from the corner: outside the cell
/// `[14, 20] x [0, 6] x [14, 20]` the cube keeps `8000 - 216`, less the
/// hole's `pi 1.5^2 20`, less each band's `(4 - pi)` a unit (a quarter
/// circle of radius 2 off a square) over the 14 of its edge outside the
/// cell. Inside the cell the corner is the one the cube `make_box` builds
/// closes, the hole far from it: the whole solid is that cube's, less the
/// hole.
#[test]
fn setback_corners_build_beside_a_far_hole_as_on_the_plain_cube() {
    let setbacks = ogeom_fillet::Setbacks {
        per_edge: Vec::new(),
        default: 5.0,
        continuity: ogeom_geom::Continuity::G1,
    };
    let corner = Point::new(20.0, 0.0, 20.0);
    let hole = PI * 1.5 * 1.5 * 20.0;
    for sharp in [false, true] {
        let built = |m: &mut Model, s: &Shape| {
            let v = vertex_at(m, s, corner);
            let down = edge_near(m, s, Point::new(20.0, 0.0, 10.0));
            let shape = if sharp {
                ogeom_fillet::round_vertex_setback_sharp(m, s, &v, &down, 2.0, &setbacks, T)
            } else {
                ogeom_fillet::round_vertex_setback(m, s, &v, 2.0, &setbacks, T)
            }
            .unwrap_or_else(|e| panic!("sharp {sharp}: {e}"))
            .shape;
            assert!(ogeom_algo::check(m, &shape, T).unwrap().is_valid());
            assert_eq!(
                explore_unique(m, &shape, ShapeType::Solid).unwrap().len(),
                1
            );
            shape
        };
        let mut m = Model::new();
        let holed = cube(&mut m, true);
        let holed = built(&mut m, &holed);
        let cell = ogeom_algo::make_box(
            &mut m,
            frame(Point::new(14.0, -1.0, 14.0), Direction::Z),
            (7.0, 7.0, 7.0),
            T,
        )
        .unwrap()
        .shape;
        let far = ogeom_bool::cut(&mut m, &holed, &cell, T).unwrap().shape;
        let bands = if sharp { 2.0 } else { 3.0 };
        let expected = 8000.0 - 216.0 - hole - bands * 14.0 * (4.0 - PI);
        let got = volume(&m, &far);
        assert!(
            (got - expected).abs() <= 1e-3,
            "sharp {sharp}: {got} outside the corner's cell, not {expected}"
        );
        let plain = cube(&mut m, false);
        let plain = built(&mut m, &plain);
        let (plain, holed) = (volume(&m, &plain), volume(&m, &holed));
        assert!(
            (plain - hole - holed).abs() <= 1e-3,
            "sharp {sharp}: plain {plain} less the hole {hole} is not {holed}"
        );
    }
    let mut m = Model::new();
    let s = cube(&mut m, true);
    let v = vertex_at(&m, &s, corner);
    let edges = [
        edge_near(&m, &s, Point::new(10.0, 0.0, 20.0)),
        edge_near(&m, &s, Point::new(20.0, 10.0, 20.0)),
        edge_near(&m, &s, Point::new(20.0, 0.0, 10.0)),
    ];
    let request = BlendRequest::new().round(edges, 2.0).setback(v, setbacks);
    let shape = request.build(&mut m, &s, T).unwrap().shape;
    assert!(ogeom_algo::check(&m, &shape, T).unwrap().is_valid());
}

/// A 20 x 20 x 10 box with a hole of radius 1.5 through it along z whose
/// wall stands `gap` from the front face, under the box's top front edge.
/// The bevel's seat is the plain box's, the whole 8 asked, read on the
/// solid itself at the wider gaps. At a gap of 0.005 that reading refuses
/// and the one with the hole set aside gives 8 too, but no bevel of the
/// edge builds, the hole put back or not, so the seat is refused as the
/// build is, and the limit reads no seat. Where the seat answers, the bevel
/// builds at it, and the limit reads the same seat.
#[test]
fn a_seat_read_with_a_feature_set_aside_answers_only_where_the_bevel_builds() {
    for gap in [0.005, 0.2, 1.0] {
        let mut m = Model::new();
        let block = ogeom_algo::make_box(
            &mut m,
            frame(Point::ORIGIN, Direction::Z),
            (20.0, 20.0, 10.0),
            T,
        )
        .unwrap()
        .shape;
        let drum = ogeom_algo::make_cylinder(
            &mut m,
            frame(Point::new(10.0, 1.5 + gap, -1.0), Direction::Z),
            1.5,
            12.0,
            T,
        )
        .unwrap()
        .shape;
        let holed = ogeom_bool::cut(&mut m, &block, &drum, T).unwrap().shape;
        let edge = edge_near(&m, &holed, Point::new(10.0, 0.0, 10.0));
        let bevel = |d: f64| BlendRequest::new().chamfer([edge.clone()], d);
        let seat = bevel(1.0).seat(&m, &holed, ogeom_fillet::Vary::Scale, 8.0, T);
        let limit = bevel(1.0)
            .limit(&m, &holed, ogeom_fillet::Vary::Scale, 8.0, T)
            .unwrap();
        if gap < 0.01 {
            assert!(
                matches!(seat, Err(OgeomError::Construction(_))),
                "gap {gap}: {seat:?}"
            );
            let built = bevel(1.0).build(&mut m.clone(), &holed, T);
            assert!(
                matches!(built, Err(OgeomError::Construction(_))),
                "gap {gap}"
            );
            assert_eq!(limit.seat, None, "gap {gap}");
            continue;
        }
        let seat = seat.unwrap().unwrap();
        assert!((seat - 8.0).abs() <= 1e-9, "gap {gap}: seat {seat}");
        assert_eq!(limit.seat, Some(seat), "gap {gap}");
        let built = bevel(seat).build(&mut m, &holed, T).unwrap();
        assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
    }
}

/// The corner `(40, 0, 40)` of the cube of side 40 rounded by a ball of
/// radius 8 about `(32, 8, 32)`: the cut's tool is the block
/// `[32, 40] x [0, 8] x [32, 40]` less the ball. A sphere of radius 0.2
/// touching a piece of the tool's boundary is refused by name: a wall's
/// plane (`x = 32`, `y = 8`, `z = 32`), the circle where the wall `x = 32`
/// crosses the ball, the line where the wall `x = 32` meets the face
/// `y = 0`, and the block's corner `(32, 0, 40)`. Each case touches its
/// piece and stands more than 0.03 clear of every other carrier.
#[test]
fn a_vertex_round_refuses_a_sphere_touching_its_tool() {
    for (name, on, along) in touching_offsets() {
        let centre = on + along * 0.2;
        let mut m = Model::new();
        let plain = cube40(&mut m);
        let ball = ogeom_algo::make_sphere(&mut m, frame(centre, Direction::Z), 0.2, T)
            .unwrap()
            .shape;
        let part = ogeom_bool::cut(&mut m, &plain, &ball, T).unwrap().shape;
        let v = vertex_at(&m, &part, Point::new(40.0, 0.0, 40.0));
        let built = ogeom_fillet::round_vertex(&mut m, &part, &v, 8.0, T);
        assert!(
            matches!(&built, Err(OgeomError::Construction(_)))
                && built
                    .as_ref()
                    .err()
                    .is_some_and(|e| e.to_string().contains("lies inside the ball's corner cell")),
            "{name}: {:?}",
            built.map(|_| ())
        );
    }
}

/// Each touching case: a point of its piece and the unit direction the
/// sphere's centre stands off it along, 0.2 from the point.
fn touching_offsets() -> Vec<(&'static str, Point, Vector)> {
    let r2 = core::f64::consts::FRAC_1_SQRT_2;
    let r3 = 1.0 / 3.0_f64.sqrt();
    vec![
        (
            "the wall x = 32",
            Point::new(32.0, 0.6, 39.4),
            Vector::new(-1.0, 0.0, 0.0),
        ),
        (
            "the wall y = 8",
            Point::new(39.4, 8.0, 39.4),
            Vector::new(0.0, 1.0, 0.0),
        ),
        (
            "the wall z = 32",
            Point::new(39.4, 0.6, 32.0),
            Vector::new(0.0, 0.0, -1.0),
        ),
        (
            "the circle of the wall x = 32 on the ball",
            Point::new(32.0, 8.0 - 8.0 * r2, 32.0 + 8.0 * r2),
            Vector::new(-1.0, -r2, r2) * r2,
        ),
        (
            "the line of the wall x = 32 and the face y = 0",
            Point::new(32.0, 0.0, 36.0),
            Vector::new(-r2, r2, 0.0),
        ),
        (
            "the corner (32, 0, 40)",
            Point::new(32.0, 0.0, 40.0),
            Vector::new(-r3, r3, -r3),
        ),
    ]
}

/// The volume of the ball of radius `s` about the origin lying past one
/// plane at `a` from its centre, past two such planes square to each other,
/// and past three (with `a` below `s`; past two, empty where the planes'
/// line misses the ball). The one is a cap. The others come from the
/// divergence theorem with the field `p / 3`: the volume is a third of
/// `s` times the area of the piece of the sphere, less each offset times
/// the area of the piece of its plane. A plane's piece is a disc's segment
/// or the disc past two chords. The sphere's piece, in units of `s^2`, is
/// by Gauss-Bonnet `2 pi` less the turn at each corner where two of its
/// circles meet, at angle `acos(-u v / sqrt((1 - u^2)(1 - v^2)))` for
/// offsets `u s` and `v s`, and less `u` times the angle each circle of
/// offset `u s` runs through.
mod past {
    use core::f64::consts::PI;

    pub fn one(s: f64, a: f64) -> f64 {
        PI * (s - a).powi(2) * (2.0 * s + a) / 3.0
    }

    /// The disc of radius `r` past the chord at `b`.
    fn segment(r: f64, b: f64) -> f64 {
        r * r * (b / r).acos() - b * (r * r - b * b).sqrt()
    }

    /// The disc of radius `r` past the chords at `b` and `c`.
    fn quarter(r: f64, b: f64, c: f64) -> f64 {
        r * r / 2.0 * ((c / r).acos() - (b / r).asin())
            - (c * (r * r - c * c).sqrt() + b * (r * r - b * b).sqrt()) / 2.0
            + b * c
    }

    fn turn(u: f64) -> f64 {
        (-u * u / (1.0 - u * u)).acos()
    }

    pub fn two(s: f64, a: f64) -> f64 {
        if 2.0 * a * a >= s * s {
            return 0.0;
        }
        let u = a / s;
        let sweep = 2.0 * (u / (1.0 - u * u).sqrt()).acos();
        let sphere = 2.0 * PI - 2.0 * turn(u) - 2.0 * u * sweep;
        let plane = segment((s * s - a * a).sqrt(), a);
        (s.powi(3) * sphere - 2.0 * a * plane) / 3.0
    }

    pub fn three(s: f64, a: f64) -> f64 {
        assert!(3.0 * a * a < s * s, "the corner lies in the ball");
        let u = a / s;
        let r = (1.0 - u * u).sqrt();
        let sweep = (u / r).acos() - (u / r).asin();
        let sphere = 2.0 * PI - 3.0 * turn(u) - 3.0 * u * sweep;
        let plane = quarter((s * s - a * a).sqrt(), a, a);
        (s.powi(3) * sphere - 3.0 * a * plane) / 3.0
    }
}

/// The spheres of [`a_vertex_round_refuses_a_sphere_touching_its_tool`]
/// moved 0.01 nearer their piece and 0.01 farther, so that each stands
/// 0.01 clear of touching it, on one side or the other. Each builds,
/// valid, keeping the part's shells and holding `64000 - (1 - pi/6) 8^3`
/// less what of the sphere lies in what the round keeps, or is refused by
/// name.
///
/// A void off a wall's plane by 0.21 lies wholly in what is kept. Off the
/// wall by 0.19 it reaches into the cut, and the round would open it: it is
/// refused for the shell it would lose, as are both off the circle, whose
/// spheres reach past the wall `x = 32` into the cut. A sphere off the line
/// `x = 32, y = 0` along the bisector of its two planes stands `a = d /
/// sqrt 2` from each, `d` its distance from the line: what is kept is the
/// sphere less the caps past each plane, with the piece past both added
/// back. One off the corner `(32, 0, 40)` along the diagonal stands `a = d /
/// sqrt 3` from each of its three planes: what is kept is the sphere less
/// three caps, with the three pieces past two planes added back and the
/// piece past all three taken off again. At 0.21 the sphere cuts the
/// corner's three edges and parts a tip off it, and is refused for the
/// second solid.
#[test]
fn spheres_clear_of_touching_the_tool_build_or_are_refused_by_name() {
    let s = 0.2;
    let rounded = 64000.0 - (1.0 - PI / 6.0) * 512.0;
    let sphere = 4.0 * PI * s * s * s / 3.0;
    let line = |d: f64| {
        let a = d * core::f64::consts::FRAC_1_SQRT_2;
        sphere - 2.0 * past::one(s, a) + past::two(s, a)
    };
    let corner = |d: f64| {
        let a = d / 3.0_f64.sqrt();
        sphere - 3.0 * past::one(s, a) + 3.0 * past::two(s, a) - past::three(s, a)
    };
    let kept = |name: &str, d: f64| -> Option<f64> {
        if name.starts_with("the wall") {
            (d > s).then_some(sphere)
        } else if name.starts_with("the line") {
            Some(line(d))
        } else if name.starts_with("the corner") {
            (d < s).then(|| corner(d))
        } else {
            None
        }
    };
    let at = Point::new(40.0, 0.0, 40.0);
    for (name, on, along) in touching_offsets() {
        for d in [0.19, 0.21] {
            let mut m = Model::new();
            let plain = cube40(&mut m);
            let centre = on + along * d;
            let ball = ogeom_algo::make_sphere(&mut m, frame(centre, Direction::Z), s, T)
                .unwrap()
                .shape;
            let part = ogeom_bool::cut(&mut m, &plain, &ball, T).unwrap().shape;
            let v = vertex_at(&m, &part, at);
            let built = ogeom_fillet::round_vertex(&mut m, &part, &v, 8.0, T);
            match (kept(name, d), built) {
                (Some(kept), Ok(built)) => {
                    let got = built.shape;
                    assert!(
                        ogeom_algo::check(&m, &got, T).unwrap().is_valid(),
                        "{name} {d}"
                    );
                    let shells = |s: &Shape| explore_unique(&m, s, ShapeType::Shell).unwrap().len();
                    assert_eq!(shells(&got), shells(&part), "{name} {d}");
                    let (got, want) = (volume(&m, &got), rounded - kept);
                    assert!(
                        (got - want).abs() <= 1e-6,
                        "{name} {d}: {got} against {want}"
                    );
                }
                (None, Err(OgeomError::Construction(e))) => assert!(
                    e.to_string().contains("another feature stands on"),
                    "{name} {d}: {e}"
                ),
                (want, got) => panic!(
                    "{name} {d}: {:?} for {want:?}",
                    got.map(|b| volume(&m, &b.shape))
                ),
            }
        }
    }
}
