//! `check` names a wire that runs against its face: an outer wire keeping
//! the region on its right, an inside-out trim, or a hole keeping it on its
//! left. Read in the face's chart, so placement, mirroring and scale do not
//! change the answer, and silent wherever the area's bound does not decide.

#![allow(clippy::unwrap_used, reason = "test code")]

use core::f64::consts::{PI, TAU};

use ogeom_algo::{check, make_edge_between, make_face_on, make_wire};
use ogeom_core::Tolerances;
use ogeom_geom::{BSplineCurve, CircleCurve, Curve, LineCurve, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Axis, Circle, Direction, Frame, KnotVector, Plane, Point, Transform, Vector};
use ogeom_topo::{Model, Shape, VertexData};

const T: Tolerances = Tolerances::millimetres();

const OUTER: &str = "runs against the face";
const HOLE: &str = "runs the way an outer wire does";

/// One stretch of a wire on `z = 0`, walked from its start to its end.
#[derive(Clone)]
enum Piece {
    Line((f64, f64), (f64, f64)),
    /// A circle about `centre` from one angle to the other; the edge runs
    /// counterclockwise about `+z` and is walked reversed where the angles
    /// fall.
    Arc {
        centre: (f64, f64),
        radius: f64,
        from: f64,
        to: f64,
    },
    /// A spline through weighted control points (`x`, `y`, weight), its
    /// edge built along the net and walked reversed when `back`.
    Spline {
        net: Vec<(f64, f64, f64)>,
        back: bool,
    },
}

impl Piece {
    fn ends(&self) -> (Point, Point) {
        let at = |(x, y): (f64, f64)| Point::new(x, y, 0.0);
        match self {
            Self::Line(a, b) => (at(*a), at(*b)),
            Self::Arc {
                centre,
                radius,
                from,
                to,
            } => {
                let on = |t: f64| at((centre.0 + radius * t.cos(), centre.1 + radius * t.sin()));
                (on(*from), on(*to))
            }
            Self::Spline { net, back } => {
                let (first, last) = (net[0], net[net.len() - 1]);
                let (a, b) = (at((first.0, first.1)), at((last.0, last.1)));
                if *back { (b, a) } else { (a, b) }
            }
        }
    }

    fn turned(&self) -> Self {
        match self.clone() {
            Self::Line(a, b) => Self::Line(b, a),
            Self::Arc {
                centre,
                radius,
                from,
                to,
            } => Self::Arc {
                centre,
                radius,
                from: to,
                to: from,
            },
            Self::Spline { net, back } => Self::Spline { net, back: !back },
        }
    }
}

/// The same wire walked the other way round.
fn backwards(wire: &[Piece]) -> Vec<Piece> {
    wire.iter().rev().map(Piece::turned).collect()
}

/// A wire walking `pieces` in turn, a vertex at each joint.
fn wire(model: &mut Model, pieces: &[Piece]) -> Shape {
    let joints: Vec<Shape> = pieces
        .iter()
        .map(|p| model.add_vertex(VertexData::new_in(p.ends().0, T)))
        .collect();
    let mut edges = Vec::with_capacity(pieces.len());
    for (k, piece) in pieces.iter().enumerate() {
        let (start, end) = (&joints[k], &joints[(k + 1) % joints.len()]);
        let (curve, range, back): (Curve, _, _) = match piece {
            Piece::Line(_, _) => {
                let (a, b) = piece.ends();
                (
                    LineCurve::segment(a, b, T).unwrap().into(),
                    (0.0, a.distance(b)),
                    false,
                )
            }
            Piece::Arc {
                centre,
                radius,
                from,
                to,
            } => {
                let frame = Frame::new(
                    Point::new(centre.0, centre.1, 0.0),
                    Direction::Z,
                    Direction::X,
                    T,
                )
                .unwrap();
                let circle = Circle::new(frame, *radius, T).unwrap();
                (
                    Curve::Circle(CircleCurve::new(circle)),
                    (from.min(*to), from.max(*to)),
                    to < from,
                )
            }
            Piece::Spline { net, back } => {
                let knots = KnotVector::clamped_uniform(net.len() - 1, net.len()).unwrap();
                let control = net
                    .iter()
                    .map(|&(x, y, w)| ogeom_math::Weighted::new(Point::new(x, y, 0.0), w, T))
                    .collect::<Result<Vec<_>, _>>()
                    .unwrap();
                (
                    Curve::BSpline(BSplineCurve::rational(knots, control).unwrap()),
                    (0.0, 1.0),
                    *back,
                )
            }
        };
        let (from, to) = if back { (end, start) } else { (start, end) };
        let edge = make_edge_between(model, curve, range, from, to, T)
            .unwrap()
            .shape;
        edges.push(if back { edge.reversed() } else { edge });
    }
    make_wire(model, &edges, T).unwrap().shape
}

/// A face on the plane through `frame` bounded by `wires` as walked, none
/// turned to fit its role, with pcurves from its edges.
fn face_on(model: &mut Model, frame: Frame, wires: &[Vec<Piece>]) -> Shape {
    let wires: Vec<Shape> = wires.iter().map(|w| wire(model, w)).collect();
    let plane = SurfaceGeometry::from(PlaneSurface::new(Plane::new(frame)));
    let id = model.geometry_mut().add_surface(plane);
    let face = make_face_on(model, id, &wires, T).unwrap().shape;
    ogeom_algo::build::trimmed_where_bare(model, &face, T).unwrap();
    face
}

/// The problems `check` finds on `shape` whose words hold `words`.
fn named(model: &Model, shape: &Shape, words: &str) -> usize {
    let found = check(model, shape, T).unwrap();
    found
        .problems
        .iter()
        .filter(|p| p.what.contains(words))
        .count()
}

fn square(x0: f64, y0: f64, side: f64) -> Vec<Piece> {
    let at = [(0.0, 0.0), (side, 0.0), (side, side), (0.0, side)].map(|(x, y)| (x0 + x, y0 + y));
    (0..4)
        .map(|i| Piece::Line(at[i], at[(i + 1) % 4]))
        .collect()
}

/// Each loop counterclockwise about `+z`: four segments, a half disc of
/// an arc and its diameter, a full circle, a polynomial and a rational
/// spline over a segment.
fn loops() -> Vec<(&'static str, Vec<Piece>)> {
    let hump = |w: f64| Piece::Spline {
        net: vec![
            (10.0, 0.0, 1.0),
            (10.0, 8.0, w),
            (0.0, 8.0, 1.0),
            (0.0, 0.0, 1.0),
        ],
        back: false,
    };
    vec![
        ("segments", square(0.0, 0.0, 10.0)),
        (
            "arc",
            vec![
                Piece::Line((-5.0, 0.0), (5.0, 0.0)),
                Piece::Arc {
                    centre: (0.0, 0.0),
                    radius: 5.0,
                    from: 0.0,
                    to: PI,
                },
            ],
        ),
        (
            "circle",
            vec![Piece::Arc {
                centre: (0.0, 0.0),
                radius: 5.0,
                from: 0.0,
                to: TAU,
            }],
        ),
        (
            "polynomial spline",
            vec![Piece::Line((0.0, 0.0), (10.0, 0.0)), hump(1.0)],
        ),
        (
            "rational spline",
            vec![Piece::Line((0.0, 0.0), (10.0, 0.0)), hump(3.0)],
        ),
    ]
}

#[test]
fn a_cap_is_named_inside_out_only_where_its_loop_runs_against_it() {
    let down = Frame::new(
        Point::ORIGIN,
        Direction::new(Vector::new(0.0, 0.0, -1.0), T).unwrap(),
        Direction::X,
        T,
    )
    .unwrap();
    for (name, ccw) in loops() {
        for (walk, pieces, up_ok) in [("ccw", ccw.clone(), true), ("cw", backwards(&ccw), false)] {
            for (normal, frame, ok) in [("+z", Frame::WORLD, up_ok), ("-z", down, !up_ok)] {
                let mut model = Model::new();
                let face = face_on(&mut model, frame, std::slice::from_ref(&pieces));
                for (used, handle) in [("forward", face.clone()), ("reversed", face.reversed())] {
                    let at =
                        format!("{name} walked {walk} on a plane facing {normal}, used {used}");
                    assert_eq!(named(&model, &handle, OUTER), usize::from(!ok), "{at}");
                    if ok {
                        let found = check(&model, &handle, T).unwrap();
                        assert!(found.is_valid(), "{at}: {found}");
                    }
                }
            }
        }
    }
}

#[test]
fn a_placed_mirrored_or_scaled_cap_reads_as_it_does_unplaced() {
    let turn = Transform::rotation(
        Axis {
            location: Point::new(1.0, 2.0, 3.0),
            direction: Direction::new(Vector::new(1.0, 1.0, 0.5), T).unwrap(),
        },
        0.7,
    );
    let mirror = Transform::plane_mirror(
        Point::new(3.0, 0.0, 0.0),
        Direction::new(Vector::new(1.0, 0.2, 0.3), T).unwrap(),
    );
    let placements = [
        ("turned", turn),
        ("mirrored", mirror),
        (
            "grown",
            Transform::scaling(Point::new(1.0, 1.0, 0.0), 1e3, T).unwrap(),
        ),
        (
            "shrunk",
            Transform::scaling(Point::ORIGIN, 1e-3, T).unwrap(),
        ),
        (
            "point-mirrored",
            Transform::point_mirror(Point::new(0.0, 5.0, 1.0)),
        ),
        (
            "mirrored and grown",
            Transform::scaling(Point::ORIGIN, 25.4, T).unwrap() * mirror,
        ),
    ];
    for (name, ccw) in loops() {
        for (walk, pieces, ok) in [("ccw", ccw.clone(), true), ("cw", backwards(&ccw), false)] {
            let mut model = Model::new();
            let face = face_on(&mut model, Frame::WORLD, &[pieces]);
            for (how, placement) in &placements {
                let placed = model.placed(&face, *placement);
                let at = format!("{name} walked {walk}, {how}");
                assert_eq!(named(&model, &placed, OUTER), usize::from(!ok), "{at}");
                assert_eq!(
                    named(&model, &placed.reversed(), OUTER),
                    usize::from(!ok),
                    "{at}, used reversed"
                );
            }
        }
    }
}

#[test]
fn a_face_with_holes_names_each_wire_that_runs_against_it() {
    let outer = square(0.0, 0.0, 10.0);
    let disc = vec![Piece::Arc {
        centre: (7.0, 7.0),
        radius: 1.5,
        from: TAU,
        to: 0.0,
    }];
    let window = backwards(&square(1.0, 1.0, 3.0));
    let read = |wires: &[Vec<Piece>]| {
        let mut model = Model::new();
        let face = face_on(&mut model, Frame::WORLD, wires);
        let wound = named(&model, &face, "wound the way its outer wire is");
        (
            named(&model, &face, OUTER),
            named(&model, &face, HOLE),
            wound,
        )
    };
    // Valid in either storage order: the outer wire is the one enclosing
    // the most.
    assert_eq!(
        read(&[outer.clone(), disc.clone(), window.clone()]),
        (0, 0, 0)
    );
    assert_eq!(
        read(&[disc.clone(), window.clone(), outer.clone()]),
        (0, 0, 0)
    );
    // Every wire turned: the outer wire and both holes run against the face.
    assert_eq!(
        read(&[backwards(&outer), backwards(&disc), backwards(&window)]),
        (1, 2, 0)
    );
    // One hole turned is wound like the outer wire, and named once for it.
    assert_eq!(
        read(&[outer.clone(), backwards(&disc), window.clone()]),
        (0, 0, 1)
    );
    // The outer wire alone turned: it runs against the face, and the holes
    // are wound like it.
    assert_eq!(read(&[backwards(&outer), disc, window]), (1, 0, 2));
}

#[test]
fn a_sliver_narrower_than_its_tolerance_is_not_read() {
    // Triangles over a ten-unit base walked clockwise: one a thousandth
    // high is inside out; one a billionth high is narrower than its
    // tolerance, and which way it runs says nothing.
    let triangle = |height: f64| {
        let at = [(0.0, 0.0), (5.0, height), (10.0, 0.0)];
        (0..3)
            .map(|i| Piece::Line(at[i], at[(i + 1) % 3]))
            .collect::<Vec<_>>()
    };
    for (height, named_out) in [(1e-3, 1), (1e-9, 0)] {
        let mut model = Model::new();
        let face = face_on(&mut model, Frame::WORLD, &[triangle(height)]);
        assert_eq!(named(&model, &face, OUTER), named_out, "{height} high");
    }
}

#[test]
fn a_spline_patch_s_face_is_read_in_the_patch_s_chart() {
    use ogeom_geom::{BSplineSurface, Surface as _};
    use ogeom_math::bspline::ControlGrid;
    // A flat bilinear patch over the ten-unit square, its chart the unit
    // square and not a wrapping one: the wire running counterclockwise
    // about the patch's normal bounds a face, the other runs against it.
    let corners = [
        Point::new(-1.0, -1.0, 0.0),
        Point::new(-1.0, 11.0, 0.0),
        Point::new(11.0, -1.0, 0.0),
        Point::new(11.0, 11.0, 0.0),
    ];
    let grid = ControlGrid::new(corners.to_vec(), 2, 2).unwrap();
    let linear = KnotVector::clamped_uniform(1, 2).unwrap();
    let patch = BSplineSurface::new(linear.clone(), linear, &grid, T).unwrap();
    let up = patch.normal_at(0.5, 0.5, T).unwrap().vector().z > 0.0;
    let ccw = square(0.0, 0.0, 10.0);
    for (walk, pieces, about_up) in [("ccw", ccw.clone(), true), ("cw", backwards(&ccw), false)] {
        let mut model = Model::new();
        let wire = wire(&mut model, &pieces);
        let id = model
            .geometry_mut()
            .add_surface(SurfaceGeometry::BSpline(patch.clone()));
        let face = make_face_on(&mut model, id, &[wire], T).unwrap().shape;
        ogeom_algo::trimmed_or_fitted_where_bare(&mut model, &face, T).unwrap();
        let ok = about_up == up;
        assert_eq!(named(&model, &face, OUTER), usize::from(!ok), "{walk}");
    }
}

#[test]
fn a_hole_s_spline_is_read_by_a_rule_exact_for_it() {
    // A cubic loop from the origin out along `x` and back along `y`, its
    // middle controls ten out on each axis, bounds a teardrop of area
    // 15: twice that is 30, where one midpoint per span reads 56.25. Walked
    // clockwise it is the hole of a square of side 5, area 25, which is
    // the outer wire only by the exact reading.
    let teardrop = Piece::Spline {
        net: vec![
            (0.0, 0.0, 1.0),
            (10.0, 0.0, 1.0),
            (0.0, 10.0, 1.0),
            (0.0, 0.0, 1.0),
        ],
        back: true,
    };
    let mut model = Model::new();
    let face = face_on(
        &mut model,
        Frame::WORLD,
        &[square(-0.3, -0.3, 5.0), vec![teardrop]],
    );
    assert_eq!(named(&model, &face, OUTER), 0);
    assert_eq!(named(&model, &face, HOLE), 0);
    let found = check(&model, &face, T).unwrap();
    assert!(found.is_valid(), "{found}");
}

#[test]
fn a_sliver_on_a_patch_is_read_through_the_patch_s_stretch() {
    use ogeom_geom::BSplineSurface;
    use ogeom_math::bspline::ControlGrid;
    // A flat patch over the square [-1, 11] squared whose chart runs a
    // thousand times longer: lengths shrink a thousandfold from the chart
    // into the world, so the tolerance spans a thousand times more of the
    // chart. A clockwise triangle over a ten-unit base a thousandth high
    // is inside out; one a hundred-millionth high is narrower than its
    // tolerance, though in the chart it is a thousand times higher.
    let corners = [
        Point::new(-1.0, -1.0, 0.0),
        Point::new(-1.0, 11.0, 0.0),
        Point::new(11.0, -1.0, 0.0),
        Point::new(11.0, 11.0, 0.0),
    ];
    let grid = ControlGrid::new(corners.to_vec(), 2, 2).unwrap();
    let long = KnotVector::new(vec![0.0, 0.0, 12e3, 12e3], 1).unwrap();
    let patch = BSplineSurface::new(long.clone(), long, &grid, T).unwrap();
    let triangle = |height: f64| {
        let at = [(0.0, 0.0), (5.0, -height), (10.0, 0.0)];
        (0..3)
            .map(|i| Piece::Line(at[i], at[(i + 1) % 3]))
            .collect::<Vec<_>>()
    };
    for (height, named_out) in [(1e-3, 1), (1e-8, 0)] {
        let mut model = Model::new();
        let wire = wire(&mut model, &backwards(&triangle(height)));
        let id = model
            .geometry_mut()
            .add_surface(SurfaceGeometry::BSpline(patch.clone()));
        let face = make_face_on(&mut model, id, &[wire], T).unwrap().shape;
        ogeom_algo::trimmed_or_fitted_where_bare(&mut model, &face, T).unwrap();
        assert_eq!(named(&model, &face, OUTER), named_out, "{height} high");
    }
}

#[test]
fn a_sliver_where_a_patch_stretches_least_is_read_by_the_least_stretch() {
    use ogeom_geom::BSplineSurface;
    use ogeom_math::bspline::ControlGrid;
    // A flat patch whose chart runs evenly one way and quadratically the
    // other, `x(t) = t / 1000 + t^2 / 24` over [0, 12]: it stretches a
    // thousandfold less at one end than in the middle of its derivatives'
    // range. A clockwise triangle there, ten units along the even way and a
    // ten-thousandth across, is inside out. One a hundred-millionth across
    // is narrower than its tolerance, though it would not be at the middle
    // stretch.
    let (rate, end) = (1e-3, 12.0);
    let across = [0.0, rate * end * 0.5, rate * end + end * end / 24.0];
    let quadratic = KnotVector::new(vec![0.0, 0.0, 0.0, end, end, end], 2).unwrap();
    let even = KnotVector::new(vec![-1.0, -1.0, 11.0, 11.0], 1).unwrap();
    for along_u in [true, false] {
        let patch = if along_u {
            let net = across.map(|x| [Point::new(x, -1.0, 0.0), Point::new(x, 11.0, 0.0)]);
            let grid = ControlGrid::new(net.concat(), 3, 2).unwrap();
            BSplineSurface::new(quadratic.clone(), even.clone(), &grid, T).unwrap()
        } else {
            let net = [-1.0, 11.0].map(|x| across.map(|y| Point::new(x, y, 0.0)));
            let grid = ControlGrid::new(net.concat(), 2, 3).unwrap();
            BSplineSurface::new(even.clone(), quadratic.clone(), &grid, T).unwrap()
        };
        for (height, named_out) in [(1e-4, 1), (1e-8, 0)] {
            // Clockwise about `z`, its base a hundred-thousandth inside the
            // patch's edge.
            let near = 1e-5;
            let mut at = [(near, 0.0), (near, 10.0), (near + height, 5.0)];
            if !along_u {
                at = [(0.0, near), (5.0, near + height), (10.0, near)];
            }
            let triangle: Vec<Piece> = (0..3)
                .map(|i| Piece::Line(at[i], at[(i + 1) % 3]))
                .collect();
            let mut model = Model::new();
            let wire = wire(&mut model, &triangle);
            let id = model
                .geometry_mut()
                .add_surface(SurfaceGeometry::BSpline(patch.clone()));
            let face = make_face_on(&mut model, id, &[wire], T).unwrap().shape;
            ogeom_algo::trimmed_or_fitted_where_bare(&mut model, &face, T).unwrap();
            assert_eq!(
                named(&model, &face, OUTER),
                named_out,
                "{height} across, along u: {along_u}"
            );
        }
    }
}

#[test]
fn a_wire_whose_joints_open_within_a_vertex_s_tolerance_is_not_read() {
    // A triangle over a ten-unit base a tenth high, counterclockwise by its
    // vertices, its corner at (10, 0) held to half a unit: the edges into
    // and out of it end 0.3 above and below it. Its pcurves and the
    // joint's chord then run clockwise, by less than the chord can sweep.
    let mut model = Model::new();
    let at = |x: f64, y: f64| Point::new(x, y, 0.0);
    let corner = |model: &mut Model, p: Point, tolerance: f64| {
        model.add_vertex(VertexData::with_tolerance(p, tolerance).unwrap())
    };
    let a = corner(&mut model, at(0.0, 0.0), T.confusion());
    let b = corner(&mut model, at(10.0, 0.0), 0.5);
    let c = corner(&mut model, at(5.0, 0.1), T.confusion());
    let mut edges = Vec::new();
    for (from, to, p, q) in [
        (&a, &b, at(0.0, 0.0), at(10.0, 0.3)),
        (&b, &c, at(10.0, -0.3), at(5.0, 0.1)),
        (&c, &a, at(5.0, 0.1), at(0.0, 0.0)),
    ] {
        let line = LineCurve::segment(p, q, T).unwrap();
        let edge = make_edge_between(&mut model, line.into(), (0.0, p.distance(q)), from, to, T)
            .unwrap()
            .shape;
        edges.push(edge);
    }
    let wire = make_wire(&mut model, &edges, T).unwrap().shape;
    let plane = SurfaceGeometry::from(PlaneSurface::new(Plane::new(Frame::WORLD)));
    let id = model.geometry_mut().add_surface(plane);
    let face = make_face_on(&mut model, id, &[wire], T).unwrap().shape;
    ogeom_algo::build::trimmed_where_bare(&mut model, &face, T).unwrap();
    assert_eq!(named(&model, &face, OUTER), 0);
}

#[test]
fn a_face_on_a_wrapping_chart_is_not_read() {
    // A cylinder's band with its wire walked the other way: on a chart
    // that closes, a wire may close by a period and its area says nothing
    // of which way it runs.
    let mut model = Model::new();
    let solid = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 2.0, 5.0, T)
        .unwrap()
        .shape;
    for face in ogeom_topo::explore_unique(&model, &solid, ogeom_topo::ShapeType::Face).unwrap() {
        let data = model.node(&face).unwrap().data().as_face().unwrap().clone();
        if !matches!(
            model.geometry().surface(data.surface),
            Some(SurfaceGeometry::Cylinder(_))
        ) {
            continue;
        }
        let wires: Vec<Shape> = model
            .children_of(&face)
            .unwrap()
            .iter()
            .map(Shape::reversed)
            .collect();
        let turned = make_face_on(&mut model, data.surface, &wires, T)
            .unwrap()
            .shape;
        assert_eq!(named(&model, &turned, OUTER), 0);
        assert_eq!(named(&model, &turned, HOLE), 0);
    }
}

/// A sweep of a profile under a placement.
type Sweep = fn(&mut Model, &Shape, Transform) -> ogeom_algo::Built;

/// A prism 3 along the placement's image of `+z`, and a quarter turn about
/// its image of the `y` axis.
fn sweeps() -> [(&'static str, Sweep); 2] {
    [
        ("prism", |model, profile, t| {
            let travel = t.apply_vector(Vector::new(0.0, 0.0, 3.0));
            ogeom_algo::make_prism(model, profile, travel, T).unwrap()
        }),
        ("revolution", |model, profile, t| {
            let axis = Axis {
                location: t.apply(Point::ORIGIN),
                direction: t.apply_direction(Direction::Y, T).unwrap(),
            };
            ogeom_algo::make_revolution(model, profile, axis, 0.5 * PI, T).unwrap()
        }),
    ]
}

/// The square `[1, 3] x [0, 2]` on `z = 0`, holed by a circle of radius
/// 0.4 about `(2, 1)`.
fn holed_square(model: &mut Model) -> Shape {
    let hole = Piece::Arc {
        centre: (2.0, 1.0),
        radius: 0.4,
        from: TAU,
        to: 0.0,
    };
    face_on(model, Frame::WORLD, &[square(1.0, 0.0, 2.0), vec![hole]])
}

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom_algo::volume_properties(model, shape, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

#[test]
fn a_prism_or_a_revolution_of_a_mirrored_profile_keeps_its_caps_trims() {
    // The holed square, mirrored in a skew plane through the origin, alone
    // and scaled by 2, then swept: the caps' rings run as the caps use
    // them, and the volumes are the profile's area, 4 - 0.16 pi times the
    // scale's square, times 3 or the quarter turn its centre at 2 times the
    // scale sweeps.
    let skew = Transform::plane_mirror(
        Point::ORIGIN,
        Direction::new(Vector::new(1.0, 0.3, 0.2), T).unwrap(),
    );
    let doubled = skew * Transform::scaling(Point::ORIGIN, 2.0, T).unwrap();
    for (mirror, k) in [(skew, 1.0), (doubled, 2.0)] {
        let area = (4.0 - 0.16 * PI) * k * k;
        for ((name, sweep), want) in sweeps().into_iter().zip([area * 3.0 * k, area * PI * k]) {
            let mut model = Model::new();
            let face = holed_square(&mut model);
            let mirrored = ogeom_algo::transformed(&mut model, &face, mirror)
                .unwrap()
                .shape;
            let built = sweep(&mut model, &mirrored, mirror);
            let found = check(&model, &built.shape, T).unwrap();
            assert!(found.is_valid(), "{name} at {k}: {found}");
            let volume = volume(&model, &built.shape);
            assert!(
                (volume - want).abs() <= 1e-6 * want,
                "{name} at {k}: {volume} against {want}"
            );
        }
    }
}

/// What a sweep's history says of each piece of its profile: whether what
/// it was modified into is in the result, and the kinds of what it
/// generated, each marked where it is not in the result.
fn images(model: &Model, built: &ogeom_algo::Built, profile: &Shape) -> Vec<String> {
    use ogeom_topo::{Filter, ShapeType, explore, explore_unique};
    let held: Vec<Shape> = explore(model, &built.shape, Filter::All)
        .unwrap()
        .into_iter()
        .collect();
    let read = |shapes: &[Shape]| {
        let mut kinds: Vec<String> = shapes
            .iter()
            .map(|s| {
                let kind = model.kind_of(s).unwrap();
                let at = held.iter().any(|h| h.is_same(s));
                format!("{kind:?}{}", if at { "" } else { " (not in the result)" })
            })
            .collect();
        kinds.sort();
        kinds.join(", ")
    };
    let mut out = Vec::new();
    for kind in [
        ShapeType::Shell,
        ShapeType::Face,
        ShapeType::Wire,
        ShapeType::Edge,
        ShapeType::Vertex,
    ] {
        for piece in explore_unique(model, profile, kind).unwrap() {
            let modified = built.history.modified(&piece);
            let generated = read(built.history.generated(&piece));
            out.push(if modified.is_empty() {
                format!("{kind:?}: generates [{generated}]")
            } else {
                let held = modified.iter().all(|m| held.iter().any(|h| h.is_same(m)));
                format!("{kind:?}: becomes one in the result {held}, generates [{generated}]")
            });
        }
    }
    out.sort();
    out
}

#[test]
fn a_mirrored_profile_s_history_names_what_the_unmirrored_one_does() {
    // Each kind of profile, swept unplaced and placed by a mirror: every
    // piece generates shapes of the same kinds, all in the result, and a
    // piece the bake rebuilds is modified only into a shape of the result.
    let mirror = Transform::plane_mirror(Point::ORIGIN, Direction::X);
    for kind in ["face", "shell", "wire", "edge"] {
        for (name, sweep) in sweeps() {
            let read = |t: Transform| {
                let mut model = Model::new();
                let face = holed_square(&mut model);
                let profile = match kind {
                    "face" => face,
                    "shell" => ogeom_algo::make_shell(&mut model, &[face]).unwrap().shape,
                    "wire" => model.ordered_children_of(&face).unwrap()[0].clone(),
                    _ => ogeom_topo::explore_unique(&model, &face, ogeom_topo::ShapeType::Edge)
                        .unwrap()[0]
                        .clone(),
                };
                let placed = model.placed(&profile, t);
                let built = sweep(&mut model, &placed, t);
                images(&model, &built, &placed)
                    .into_iter()
                    .map(|line| line.replace("becomes one in the result true, ", ""))
                    .collect::<Vec<_>>()
            };
            assert_eq!(read(mirror), read(Transform::IDENTITY), "{kind} {name}");
        }
    }
}
