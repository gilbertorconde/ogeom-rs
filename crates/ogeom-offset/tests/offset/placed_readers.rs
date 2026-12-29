//! An operation on inputs placed by a location, on their edges and on the
//! wire or face that holds them, builds what it builds from the same
//! inputs drawn where they stand: the helical sweep, the loft to a point,
//! the multisection pipe, the evolved sweep, bringing a profile onto a
//! spine, the four-sided filling, the wire offset, the ruled, smooth,
//! plain and skinned lofts, the pipe shell, the tapered prism and a face
//! given its pcurves all read edges where they are placed, by a rigid
//! motion and by one that mirrors and scales as well. A prism of a
//! mirrored profile measures the volume it encloses.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::cell::Cell;
use core::f64::consts::{FRAC_PI_2, PI, TAU};

use ogeom_core::Tolerances;
use ogeom_geom::{Curve, Curve3d as _, Transformable as _};
use ogeom_math::{Axis, Circle, Direction, Frame, Plane, Point, Transform, Vector};
use ogeom_offset::{Join, PipePlacement};
use ogeom_topo::{Filter, Location, Model, Shape, ShapeType, explore};

const T: Tolerances = Tolerances::millimetres();

/// A piece of a wire where it is drawn.
#[derive(Clone)]
enum Piece {
    Line(Point, Point),
    /// An arc about the z axis through a centre: its radius and angles.
    Arc(Point, f64, (f64, f64)),
}

fn curve_of(piece: &Piece) -> (Curve, (f64, f64)) {
    match piece {
        Piece::Line(a, b) => {
            let curve = Curve::Line(ogeom_geom::LineCurve::segment(*a, *b, T).unwrap());
            let domain = curve.domain();
            (curve, domain)
        }
        Piece::Arc(centre, r, range) => {
            let frame = Frame::new(*centre, Direction::Z, Direction::X, T).unwrap();
            let circle = Circle::new(frame, *r, T).unwrap();
            (ogeom_geom::CircleCurve::new(circle).into(), *range)
        }
    }
}

/// The straight pieces round `points`, closed back to the first.
fn polygon(points: &[Point]) -> Vec<Piece> {
    (0..points.len())
        .map(|i| Piece::Line(points[i], points[(i + 1) % points.len()]))
        .collect()
}

thread_local! {
    /// What the turn is taken after, on this test's thread: nothing, or
    /// [`mirror_that_scales`].
    static BEFORE_TURN: Cell<Transform> = const { Cell::new(Transform::IDENTITY) };
}

/// A mirror in a skew plane followed by a scale of 1.3.
fn mirror_that_scales() -> Transform {
    let mirror = Transform::plane_mirror(
        Point::new(0.3, 0.0, 0.0),
        Direction::new(Vector::new(1.0, 0.2, 0.1), T).unwrap(),
    );
    Transform::scaling(Point::new(0.2, -0.1, 0.4), 1.3, T).unwrap() * mirror
}

/// The placement: a turn about a skew axis, after [`BEFORE_TURN`], over a
/// shift.
fn placement() -> (Transform, Transform) {
    let outer = Transform::rotation(
        Axis {
            location: Point::new(1.0, 2.0, 3.0),
            direction: Direction::new(Vector::new(1.0, 2.0, -0.5), T).unwrap(),
        },
        1.1,
    );
    let before = BEFORE_TURN.with(Cell::get);
    (
        outer * before,
        Transform::translation(Vector::new(5.0, -3.0, 2.0)),
    )
}

fn motion() -> Transform {
    let (outer, inner) = placement();
    outer * inner
}

/// How an input is given: drawn where it stands, placed whole by the
/// motion, or its edges placed by the shift inside a wire or face placed
/// by the turn.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Given {
    Baked,
    Placed,
    Nested,
}

fn location(model: &mut Model, transform: Transform) -> Location {
    Location::of(model.add_datum(transform))
}

/// A wire of `pieces` with `motion` baked into its curves, or a lone edge;
/// each range carried with its curve's parameter, which a scale rescales.
fn drawn(model: &mut Model, pieces: &[Piece], motion: Transform, as_edge: bool) -> Shape {
    let curves: Vec<(Curve, (f64, f64))> = pieces
        .iter()
        .map(|p| {
            let (curve, range) = curve_of(p);
            let moved = curve.transformed(&motion, T).unwrap();
            let (from, to) = (curve.domain(), moved.domain());
            let range = (
                ogeom_geom::carried(range.0, from, to),
                ogeom_geom::carried(range.1, from, to),
            );
            (moved, range)
        })
        .collect();
    if as_edge {
        let (curve, range) = curves[0].clone();
        return ogeom_algo::make_edge(model, curve, range, T).unwrap().shape;
    }
    let first = curves[0].0.point_at(curves[0].1.0, T).unwrap();
    let start = ogeom_algo::make_vertex(model, first).shape;
    let mut from = start.clone();
    let mut edges = Vec::new();
    for (i, (curve, range)) in curves.iter().enumerate() {
        let end = curve.point_at(range.1, T).unwrap();
        let to = if i + 1 == curves.len() && end.distance(first) <= T.confusion() {
            start.clone()
        } else {
            ogeom_algo::make_vertex(model, end).shape
        };
        let edge = ogeom_algo::make_edge_between(model, curve.clone(), *range, &from, &to, T);
        edges.push(edge.unwrap().shape);
        from = to;
    }
    ogeom_algo::make_wire(model, &edges, T).unwrap().shape
}

/// The edges of a wire drawn at the origin, each placed by `inner`.
fn shifted_edges(model: &mut Model, pieces: &[Piece], inner: &Location) -> Vec<Shape> {
    let wire = drawn(model, pieces, Transform::IDENTITY, false);
    model
        .ordered_children_of(&wire)
        .unwrap()
        .iter()
        .map(|e| e.moved(inner))
        .collect()
}

fn wire(model: &mut Model, pieces: &[Piece], given: Given, as_edge: bool) -> Shape {
    match given {
        Given::Baked => drawn(model, pieces, motion(), as_edge),
        Given::Placed => {
            let at = location(model, motion());
            drawn(model, pieces, Transform::IDENTITY, as_edge).moved(&at)
        }
        Given::Nested => {
            let (outer, inner) = placement();
            let (outer, inner) = (location(model, outer), location(model, inner));
            if as_edge {
                let edge = drawn(model, pieces, Transform::IDENTITY, true);
                return edge.moved(&inner).moved(&outer);
            }
            let edges = shifted_edges(model, pieces, &inner);
            let wire = ogeom_algo::make_wire(model, &edges, T).unwrap().shape;
            wire.moved(&outer)
        }
    }
}

/// The plane through `origin` square to `normal`, carried by `motion`: a
/// mirror turns the side a ring runs counterclockwise about, so the plane
/// faces that side.
fn plane(origin: Point, normal: Vector, motion: Transform) -> Plane {
    let normal = if motion.preserves_handedness() {
        normal
    } else {
        -normal
    };
    let x = if normal.cross(Vector::new(1.0, 0.0, 0.0)).magnitude() > 0.5 {
        Vector::new(1.0, 0.0, 0.0)
    } else {
        Vector::new(0.0, 1.0, 0.0)
    };
    let frame = Frame::new(
        motion.apply(origin),
        Direction::new(motion.apply_vector(normal), T).unwrap(),
        Direction::new(motion.apply_vector(x), T).unwrap(),
        T,
    )
    .unwrap();
    Plane::new(frame)
}

/// A planar face bounded by `pieces` on the plane through `origin` square
/// to `normal`, with its pcurves on it where `charted`.
fn face(
    model: &mut Model,
    pieces: &[Piece],
    (origin, normal): (Point, Vector),
    given: Given,
    charted: bool,
) -> Shape {
    let on = |model: &mut Model, plane: Plane, edges: Vec<Shape>| {
        let surface: ogeom_geom::SurfaceGeometry =
            ogeom_geom::PlaneSurface::over(plane, (-100.0, 100.0), (-100.0, 100.0))
                .unwrap()
                .into();
        if charted {
            return ogeom_algo::make_face_with_pcurves(model, surface, &[edges], T)
                .unwrap()
                .shape;
        }
        let ring = ogeom_algo::make_wire(model, &edges, T).unwrap().shape;
        ogeom_algo::make_face(model, surface, &[ring], T)
            .unwrap()
            .shape
    };
    let (outer, inner) = placement();
    match given {
        Given::Baked => {
            let ring = drawn(model, pieces, motion(), false);
            let edges = model.ordered_children_of(&ring).unwrap();
            on(model, plane(origin, normal, motion()), edges)
        }
        Given::Placed => {
            let ring = drawn(model, pieces, Transform::IDENTITY, false);
            let edges = model.ordered_children_of(&ring).unwrap();
            let face = on(model, plane(origin, normal, Transform::IDENTITY), edges);
            let at = location(model, motion());
            face.moved(&at)
        }
        Given::Nested => {
            let at = location(model, inner);
            let edges = shifted_edges(model, pieces, &at);
            let face = on(model, plane(origin, normal, inner), edges);
            let at = location(model, outer);
            face.moved(&at)
        }
    }
}

/// Volume, area or length; the bounds; and the checker's verdict.
fn measured(model: &Model, shape: &Shape) -> (f64, Point, Point, bool) {
    let has = |kind| {
        !explore(model, shape, Filter::OfType(kind))
            .unwrap()
            .is_empty()
    };
    let deflection = ogeom_mesh::Deflection::default();
    let mass = if has(ShapeType::Solid) {
        ogeom_algo::volume_properties(model, shape, deflection, T)
    } else if has(ShapeType::Face) {
        ogeom_algo::surface_properties(model, shape, deflection, T)
    } else {
        ogeom_algo::linear_properties(model, shape, deflection, T)
    };
    let bound = ogeom_algo::tight_bounds(model, shape, T).unwrap();
    let valid = ogeom_algo::check(model, shape, T).unwrap().is_valid();
    (
        mass.unwrap().mass,
        bound.low().unwrap(),
        bound.high().unwrap(),
        valid,
    )
}

type Build = dyn Fn(&mut Model, Given) -> ogeom_core::OgeomResult<Shape>;

/// Build `case` from placed inputs, nested or whole, and from the same
/// inputs baked in place, and hold the results to one volume, area or
/// length, one bound and a clean check. Both are the same exact geometry,
/// apart from where the motion is applied, so they agree to rounding: a
/// part in a billion.
fn same_as_baked(case: &str, build: &Build) {
    let mut in_place = Model::new();
    let want = build(&mut in_place, Given::Baked).unwrap_or_else(|e| panic!("{case}, baked: {e}"));
    let (m0, low0, high0, valid0) = measured(&in_place, &want);
    assert!(valid0, "{case}: built in place, it checks clean");
    for given in [Given::Placed, Given::Nested] {
        let mut model = Model::new();
        let got = build(&mut model, given).unwrap_or_else(|e| panic!("{case} {given:?}: {e}"));
        let (m, low, high, valid) = measured(&model, &got);
        assert!(valid, "{case} {given:?}: it checks clean");
        assert!(
            (m - m0).abs() <= 1e-9 * m0.abs().max(1.0),
            "{case} {given:?}: {m} against {m0}"
        );
        let off = low.distance(low0).max(high.distance(high0));
        assert!(
            off <= 1e-9,
            "{case} {given:?}: the bounds stand {off} apart"
        );
    }
}

fn arc() -> Vec<Piece> {
    vec![Piece::Arc(Point::ORIGIN, 5.0, (0.0, FRAC_PI_2))]
}

/// A square of side `side` in the xz plane, `x` from `at`.
fn standing_square(at: f64, side: f64) -> Vec<Piece> {
    polygon(&[
        Point::new(at, 0.0, 0.0),
        Point::new(at + side, 0.0, 0.0),
        Point::new(at + side, 0.0, side),
        Point::new(at, 0.0, side),
    ])
}

/// A square of side `side` in the xy plane, centred on the z axis at `z`.
fn level_square(z: f64, side: f64) -> Vec<Piece> {
    let h = side / 2.0;
    polygon(&[
        Point::new(-h, -h, z),
        Point::new(h, -h, z),
        Point::new(h, h, z),
        Point::new(-h, h, z),
    ])
}

fn up() -> (Point, Vector) {
    (Point::ORIGIN, Vector::new(0.0, 0.0, 1.0))
}

fn across(x: f64) -> (Point, Vector) {
    (Point::new(x, 0.0, 0.0), Vector::new(0.0, 1.0, 0.0))
}

#[test]
fn profiles_and_paths_are_read_where_they_are_placed() {
    every_case();
}

#[test]
fn profiles_and_paths_placed_by_a_mirror_that_scales_are_read_where_they_are_placed() {
    BEFORE_TURN.with(|before| before.set(mirror_that_scales()));
    every_case();
}

/// Whether [`placement`] scales.
fn scaled() -> bool {
    (motion().scale_factor().abs() - 1.0).abs() > 1e-12
}

fn every_case() {
    same_as_baked("a face given its pcurves", &|m, given| {
        Ok(face(m, &level_square(0.0, 2.0), up(), given, true))
    });
    same_as_baked("a helical sweep", &|m, given| {
        let profile = face(m, &standing_square(2.0, 1.0), across(2.0), given, false);
        let axis = Axis {
            location: motion().apply(Point::ORIGIN),
            direction: Direction::new(motion().apply_vector(Vector::new(0.0, 0.0, 1.0)), T)
                .unwrap(),
        };
        ogeom_offset::make_helical_sweep(m, &profile, axis, 3.0, 1.5, false, 0.0, T)
            .map(|b| b.shape)
    });
    same_as_baked("a loft to a point", &|m, given| {
        let section = wire(m, &level_square(0.0, 2.0), given, false);
        let apex = Point::new(0.0, 0.0, 3.0);
        let apex = if given == Given::Baked {
            ogeom_algo::make_vertex(m, motion().apply(apex)).shape
        } else {
            let at = location(m, motion());
            ogeom_algo::make_vertex(m, apex).shape.moved(&at)
        };
        ogeom_offset::make_loft(m, &section, &apex, T).map(|b| b.shape)
    });
    same_as_baked("a multisection pipe", &|m, given| {
        let spine = wire(m, &arc(), given, true);
        let start = polygon(&[
            Point::new(4.5, 0.0, -0.5),
            Point::new(5.5, 0.0, -0.5),
            Point::new(5.5, 0.0, 0.5),
            Point::new(4.5, 0.0, 0.5),
        ]);
        let end = polygon(&[
            Point::new(0.0, 4.75, -0.25),
            Point::new(0.0, 5.25, -0.25),
            Point::new(0.0, 5.25, 0.25),
            Point::new(0.0, 4.75, 0.25),
        ]);
        let sections = [wire(m, &start, given, false), wire(m, &end, given, false)];
        ogeom_offset::make_pipe_sections(m, &sections, &spine, false, 1e-3, T).map(|b| b.shape)
    });
    let evolved = |m: &mut Model, given: Given| {
        let spine = wire(m, &level_square(0.0, 10.0), given, false);
        let profile = polygon(&[
            Point::new(-5.0, -6.5, 0.0),
            Point::new(-5.0, -5.5, 0.0),
            Point::new(-5.0, -5.5, 1.0),
            Point::new(-5.0, -6.5, 1.0),
        ]);
        let profile = wire(m, &profile, given, false);
        ogeom_offset::make_evolved(m, &spine, &profile, T).map(|b| b.shape)
    };
    if scaled() {
        // The profile ring is charted on a face, which takes an edge on
        // its own curve's parameter only: placed with a scale, it is
        // refused by name.
        for given in [Given::Placed, Given::Nested] {
            let refused = evolved(&mut Model::new(), given).unwrap_err().to_string();
            assert!(
                refused.contains("placed with a scale"),
                "an evolved sweep {given:?}: {refused}"
            );
        }
    } else {
        same_as_baked("an evolved sweep", &evolved);
    }
    same_as_baked("a profile brought onto a spine", &|m, given| {
        let spine = wire(m, &arc(), given, false);
        let profile = face(m, &level_square(0.0, 1.0), up(), given, false);
        let placement = PipePlacement {
            contact: true,
            correction: true,
        };
        ogeom_offset::place_on_spine(m, &profile, &spine, placement, T).map(|b| b.shape)
    });
    same_as_baked("a filling", &|m, given| {
        let sides = polygon(&[
            Point::ORIGIN,
            Point::new(4.0, 0.0, 0.5),
            Point::new(4.0, 4.0, 0.0),
            Point::new(0.0, 4.0, 1.0),
        ]);
        let ring = wire(m, &sides, given, false);
        let edges: [Shape; 4] = model_edges(m, &ring).try_into().unwrap();
        ogeom_offset::make_filling(m, &edges, 16, 1e-3, T).map(|b| b.shape)
    });
    same_as_baked("a wire offset", &|m, given| {
        let ring = vec![
            Piece::Line(Point::ORIGIN, Point::new(4.0, 0.0, 0.0)),
            Piece::Arc(Point::new(4.0, 2.0, 0.0), 2.0, (-FRAC_PI_2, FRAC_PI_2)),
            Piece::Line(Point::new(4.0, 4.0, 0.0), Point::new(0.0, 4.0, 0.0)),
            Piece::Line(Point::new(0.0, 4.0, 0.0), Point::ORIGIN),
        ];
        let ring = wire(m, &ring, given, false);
        ogeom_offset::offset_wire(m, &ring, 0.5, Join::Arc, T).map(|b| b.shape)
    });
    same_as_baked("a ruled loft", &|m, given| {
        let a = wire(m, &level_square(0.0, 2.0), given, false);
        let b = wire(m, &level_square(2.0, 1.0), given, false);
        ogeom_offset::make_loft_solid(m, &[a, b], &[], true, T).map(|b| b.shape)
    });
    same_as_baked("a smooth loft", &|m, given| {
        let a = wire(m, &level_square(0.0, 2.0), given, false);
        let b = wire(m, &level_square(2.0, 1.0), given, false);
        let c = wire(m, &level_square(4.0, 1.5), given, false);
        ogeom_offset::make_loft_solid(m, &[a, b, c], &[], false, T).map(|b| b.shape)
    });
    same_as_baked("a plain loft", &|m, given| {
        let a = wire(m, &level_square(0.0, 2.0), given, false);
        let b = wire(m, &level_square(2.0, 1.0), given, false);
        ogeom_offset::make_loft(m, &a, &b, T).map(|b| b.shape)
    });
    same_as_baked("a plain loft of circles", &|m, given| {
        let (a, b) = (ring(m, 0.0, 2.0, given), ring(m, 3.0, 1.0, given));
        ogeom_offset::make_loft(m, &a, &b, T).map(|b| b.shape)
    });
    same_as_baked("a skinned loft", &|m, given| {
        let sections = [
            ring(m, 0.0, 2.0, given),
            ring(m, 3.0, 1.0, given),
            ring(m, 5.0, 1.5, given),
        ];
        ogeom_offset::make_loft_skinned(m, &sections, 1e-3, T).map(|b| b.shape)
    });
    same_as_baked("a pipe shell of a face", &|m, given| {
        let profile = face(m, &level_square(0.0, 1.0), up(), given, false);
        let line = Piece::Line(Point::ORIGIN, Point::new(0.0, 0.0, 4.0));
        let spine = wire(m, &[line], given, true);
        ogeom_offset::make_pipe_shell(m, &profile, &spine, false, 1e-3, T).map(|b| b.shape)
    });
    same_as_baked("a pipe shell of a wire round an arc", &|m, given| {
        let square = polygon(&[
            Point::new(4.5, 0.0, -0.5),
            Point::new(5.5, 0.0, -0.5),
            Point::new(5.5, 0.0, 0.5),
            Point::new(4.5, 0.0, 0.5),
        ]);
        let profile = wire(m, &square, given, false);
        let spine = wire(m, &arc(), given, true);
        ogeom_offset::make_pipe_shell(m, &profile, &spine, false, 1e-3, T).map(|b| b.shape)
    });
    same_as_baked("a tapered prism", &|m, given| {
        let profile = face(m, &level_square(0.0, 2.0), up(), given, false);
        let travel = motion().apply_vector(Vector::new(0.0, 0.0, 3.0));
        ogeom_algo::make_prism_tapered(m, &profile, travel, 0.1, T).map(|b| b.shape)
    });
}

/// A circle of `radius` about the z axis at `z`, as a wire.
fn ring(m: &mut Model, z: f64, radius: f64, given: Given) -> Shape {
    let circle = Piece::Arc(Point::new(0.0, 0.0, z), radius, (0.0, TAU));
    wire(m, &[circle], given, false)
}

fn model_edges(model: &Model, wire: &Shape) -> Vec<Shape> {
    model.ordered_children_of(wire).unwrap()
}

#[test]
fn a_skinned_loft_closes_on_the_placed_apex() {
    let mut model = Model::new();
    let ring = |model: &mut Model, radius, z| {
        let circle = Piece::Arc(
            Point::new(0.0, 0.0, z),
            radius,
            (0.0, core::f64::consts::TAU),
        );
        drawn(model, &[circle], Transform::IDENTITY, false)
    };
    let tip = Point::new(1.0, -1.0, 10.0);
    let mut sections = [
        ring(&mut model, 4.0, 0.0),
        ring(&mut model, 3.0, 4.0),
        ogeom_algo::make_vertex(&mut model, tip).shape,
    ];
    let baked = ogeom_offset::make_loft_skinned(&mut model, &sections, 1e-3, T).unwrap();
    let local = Point::new(0.0, 0.0, 8.0);
    let at = location(&mut model, Transform::translation(tip - local));
    sections[2] = ogeom_algo::make_vertex(&mut model, local).shape.moved(&at);
    let placed = ogeom_offset::make_loft_skinned(&mut model, &sections, 1e-3, T).unwrap();

    let vertices = ogeom_topo::explore_unique(&model, &placed.shape, ShapeType::Vertex).unwrap();
    assert!(vertices.iter().any(|v| {
        let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
        v.transform(model.datums()).unwrap().apply(p).distance(tip) <= T.confusion()
    }));
    assert!(
        placed
            .history
            .generated(&sections[2])
            .contains(&placed.shape)
    );
    let properties = |shape: &Shape| {
        assert!(ogeom_algo::check(&model, shape, T).unwrap().is_valid());
        ogeom_algo::volume_properties(&model, shape, ogeom_mesh::Deflection::default(), T).unwrap()
    };
    // Identical skin inputs in space: only rounding separates the volumes,
    // and the centres must coincide within the model's point tolerance.
    let (got, want) = (properties(&placed.shape), properties(&baked.shape));
    assert!((got.mass - want.mass).abs() <= 1e-9 * want.mass);
    assert!(got.centre.distance(want.centre) <= T.confusion());
}

#[test]
fn a_prism_of_a_mirrored_profile_holds_its_volume() {
    // A 2 by 2 square mirrored in a skew plane, swept 3 along its normal:
    // 12, whichever way the mirror turns its faces.
    let mut model = Model::new();
    let square = face(
        &mut model,
        &level_square(0.0, 2.0),
        up(),
        Given::Baked,
        true,
    );
    let mirror = Transform::plane_mirror(
        Point::ORIGIN,
        Direction::new(Vector::new(1.0, 0.3, 0.2), T).unwrap(),
    );
    let mirrored = ogeom_algo::transformed(&mut model, &square, mirror)
        .unwrap()
        .shape;
    let travel = (mirror * motion()).apply_vector(Vector::new(0.0, 0.0, 3.0));
    let prism = ogeom_algo::make_prism(&mut model, &mirrored, travel, T)
        .unwrap()
        .shape;
    let (volume, _, _, valid) = measured(&model, &prism);
    assert!(valid, "the mirrored prism checks clean");
    // The exact integral, to rounding.
    assert!((volume - 12.0).abs() <= 1e-9 * 12.0, "volume {volume}");
}

#[test]
fn a_pipe_keeps_both_placements_of_a_hole() {
    use ogeom_algo::{Containment, classify_in_solid_exact};

    let mut model = Model::new();
    let outer = drawn(
        &mut model,
        &level_square(0.0, 8.0),
        Transform::IDENTITY,
        false,
    );
    let hole = drawn(
        &mut model,
        &level_square(0.0, 1.0),
        Transform::IDENTITY,
        false,
    )
    .reversed();
    let [left, right] =
        [-2.0, 2.0].map(|x| model.placed(&hole, Transform::translation(Vector::X * x)));
    let plane = Plane::through(Point::ORIGIN, Direction::Z);
    let profile = ogeom_algo::make_face(
        &mut model,
        ogeom_geom::PlaneSurface::new(plane).into(),
        &[outer, left, right],
        T,
    )
    .unwrap()
    .shape;
    let spine = drawn(
        &mut model,
        &[Piece::Line(Point::ORIGIN, Point::new(0.0, 0.0, 5.0))],
        Transform::IDENTITY,
        true,
    );
    let pipe = ogeom_offset::make_pipe_shell(&mut model, &profile, &spine, false, 1e-3, T).unwrap();
    // Counting one bore twice gives the right volume but shifts the centre.
    let props = ogeom_algo::volume_properties(&model, &pipe.shape, Default::default(), T).unwrap();
    assert!(props.centre.distance(Point::new(0.0, 0.0, 2.5)) < T.confusion());
    for (x, side) in [
        (-2.0, Containment::Out),
        (0.0, Containment::In),
        (2.0, Containment::Out),
    ] {
        let p = Point::new(x, 0.0, 2.5);
        assert_eq!(
            classify_in_solid_exact(&model, &pipe.shape, p, T).unwrap(),
            side
        );
    }
    for edge in explore(&model, &profile, Filter::OfType(ShapeType::Edge)).unwrap() {
        assert!(
            pipe.history
                .generated(&edge)
                .iter()
                .any(|f| model.kind_of(f).unwrap() == ShapeType::Face)
        );
    }
}

/// A circle of radius two about (4, 3, z). Both the scale about the seam
/// and the half turn about the arcs' common chord fix every vertex. Only
/// the interiors of the edges distinguish the placed and stored curves.
fn pipe_ring(model: &mut Model, split: bool, placed: bool, z: f64) -> Shape {
    let centre = Point::new(4.0, 3.0, z);
    let spans = if split {
        &[(PI / 3.0, 5.0 * PI / 3.0), (5.0 * PI / 3.0, TAU + PI / 3.0)][..]
    } else {
        &[(0.0, TAU)][..]
    };
    if !placed {
        let pieces: Vec<_> = spans.iter().map(|&s| Piece::Arc(centre, 2.0, s)).collect();
        return drawn(model, &pieces, Transform::IDENTITY, false);
    }
    let (curve, placement) = if split {
        let origin = Point::new(2.0, 0.0, 0.0);
        let frame = Frame::new(origin, -Direction::Z, -Direction::X, T).unwrap();
        let axis = Axis {
            location: Point::new(1.0, 0.0, 0.0),
            direction: Direction::Y,
        };
        (
            ogeom_geom::CircleCurve::new(Circle::new(frame, 2.0, T).unwrap()).into(),
            Transform::rotation(axis, PI),
        )
    } else {
        let unit = Piece::Arc(Point::new(1.0, 0.0, 0.0), 1.0, spans[0]);
        let scale = Transform::scaling(Point::new(2.0, 0.0, 0.0), 2.0, T).unwrap();
        (curve_of(&unit).0, scale)
    };
    let id = model.geometry_mut().add_curve(curve);
    let at = location(model, placement);
    let vertices: Vec<_> = spans
        .iter()
        .map(|&(a, _)| {
            ogeom_algo::make_vertex(model, Point::new(2.0 * a.cos(), 2.0 * a.sin(), 0.0)).shape
        })
        .collect();
    let mut edges = Vec::new();
    for (i, &span) in spans.iter().enumerate() {
        let data = ogeom_topo::EdgeData::on_curve_in(id, at.clone(), span, T);
        let ends = [vertices[i].clone(), vertices[(i + 1) % spans.len()].clone()];
        edges.push(model.add_edge(data, &ends).unwrap());
    }
    let ring = ogeom_algo::make_wire(model, &edges, T).unwrap().shape;
    ring.moved(&location(model, Transform::translation(centre.to_vector())))
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Pipe {
    Exact,
    Binormal,
    TwoLegs,
    Sections,
    Taper,
}

#[test]
fn pipes_compose_the_curve_location_with_the_profile_occurrence() {
    use ogeom_offset::{PipeEvolution, PipeLaw};
    // A micron for a fitted wall, the model's confusion for exact ones.
    const FIT: f64 = 1e-3;
    let start = Point::new(4.0, 3.0, 0.0);
    let bend = Point::new(14.0, 3.0, 0.0);
    for (route, split, bent) in [
        (Pipe::Exact, false, false),
        (Pipe::Exact, true, true),
        (Pipe::Binormal, false, true),
        (Pipe::Binormal, true, false),
        (Pipe::TwoLegs, false, false),
        (Pipe::TwoLegs, true, false),
        (Pipe::Sections, false, false),
        (Pipe::Sections, true, false),
        (Pipe::Taper, false, false),
        (Pipe::Taper, true, false),
    ] {
        let end = if bent { bend } else { start } + Vector::Z * 10.0;
        let length = if bent { 10.0 * FRAC_PI_2 } else { 10.0 };
        let top = if route == Pipe::Taper { 1.0 } else { 2.0 };
        let reach = if matches!(route, Pipe::Exact | Pipe::Taper) {
            T.confusion()
        } else {
            FIT
        };
        let mut baked = None;
        for placed in [false, true] {
            let m = &mut Model::new();
            let ring = pipe_ring(m, split, placed, 0.0);
            assert!(ogeom_algo::check(m, &ring, T).unwrap().is_valid());
            assert!(ogeom_algo::is_wire_closed(m, &ring, T).unwrap());
            let spine = if bent {
                let frame = Frame::new(bend, Direction::Y, -Direction::X, T).unwrap();
                let arc = ogeom_geom::CircleCurve::new(Circle::new(frame, 10.0, T).unwrap());
                ogeom_algo::make_edge(m, arc.into(), (0.0, FRAC_PI_2), T)
                    .unwrap()
                    .shape
            } else if route == Pipe::TwoLegs {
                ogeom_algo::make_polygon(m, &[start, start + Vector::Z * 4.0, end], false, T)
                    .unwrap()
                    .shape
            } else {
                drawn(m, &[Piece::Line(start, end)], Transform::IDENTITY, true)
            };
            let built = match route {
                Pipe::Exact | Pipe::TwoLegs => {
                    ogeom_offset::make_pipe_shell(m, &ring, &spine, false, FIT, T)
                }
                Pipe::Binormal => ogeom_offset::make_pipe_shell_law(
                    m,
                    &ring,
                    &spine,
                    PipeLaw::Binormal(Direction::Y),
                    FIT,
                    T,
                ),
                Pipe::Sections => {
                    let far = pipe_ring(m, split, placed, 10.0);
                    ogeom_offset::make_pipe_sections(m, &[ring.clone(), far], &spine, false, FIT, T)
                }
                Pipe::Taper => ogeom_offset::make_pipe_shell_evolving(
                    m,
                    &ring,
                    &spine,
                    &PipeLaw::RotationMinimizing,
                    PipeEvolution {
                        scale: 0.5,
                        twist: 0.0,
                    },
                    FIT,
                    T,
                ),
            }
            .unwrap();
            let shape = &built.shape;
            let case = format!("{route:?}, split={split}, bent={bent}, placed={placed}");
            assert!(ogeom_algo::check(m, shape, T).unwrap().is_valid(), "{case}");
            // A hundredth of a millimetre gives interior wall samples
            // between the arc ends. Test the nodes, not the chords.
            let d = ogeom_mesh::Deflection::with_chord(0.01).unwrap();
            let v = ogeom_algo::volume_properties(m, shape, d, T).unwrap();
            let area = ogeom_algo::surface_properties(m, shape, d, T).unwrap().mass;
            let volume = PI * length * (4.0 + 2.0 * top + top * top) / 3.0;
            let surface = PI * ((2.0 + top) * length.hypot(2.0 - top) + 4.0 + top * top);
            // Moving a radius of two by reach changes its disc area by
            // about reach in relative terms, its perimeter by half as much.
            assert!((v.mass / volume - 1.0).abs() <= reach, "{case}: {v:?}");
            assert!((area / surface - 1.0).abs() <= reach, "{case}: {area}");
            if let Some(centre) = baked {
                assert!(v.centre.distance(centre) <= reach, "{case}: {:?}", v.centre);
            } else {
                baked = Some(v.centre);
            }
            let faces = explore(m, shape, Filter::OfType(ShapeType::Face)).unwrap();
            for edge in m.ordered_children_of(&ring).unwrap() {
                let mut ends = [false; 2];
                for face in &faces {
                    if !built
                        .history
                        .generated(&edge)
                        .iter()
                        .any(|g| g.is_same(face))
                    {
                        continue;
                    }
                    let mesh = ogeom_mesh::triangulate(m, face, d, T).unwrap();
                    for p in mesh.positions {
                        let radius = if bent {
                            ((p.x - bend.x).hypot(p.z) - 10.0).hypot(p.y - bend.y)
                        } else {
                            (p.x - start.x).hypot(p.y - start.y)
                        };
                        let expected = 2.0 + (top - 2.0) * p.z / 10.0;
                        assert!((radius - expected).abs() <= reach, "{case}: {p:?}");
                        ends[0] |= p.z.abs() <= T.confusion();
                        let far = if bent { p.x - end.x } else { p.z - end.z };
                        ends[1] |= far.abs() <= T.confusion();
                    }
                }
                assert_eq!(
                    ends,
                    [true, true],
                    "{case}: the edge's walls reach both circles"
                );
            }
        }
    }
}
