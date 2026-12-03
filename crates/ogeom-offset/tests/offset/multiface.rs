//! The offset sweeps of a profile of several planar faces, against closed
//! forms and each face swept alone: faces apart sweep into separate
//! solids, and an edge two faces share sweeps walls both solids hold, once
//! from each side.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::TAU;

use ogeom_algo::{Built, make_compound, make_edge_between, make_face, make_shell, make_wire};
use ogeom_core::{FastMap, Tolerances};
use ogeom_geom::{LineCurve, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Axis, Direction, Frame, Plane, Point, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{Filter, Model, Shape, ShapeType, explore, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// Corners of one plane joined by edges that each pair of corners holds
/// once, however many faces walk it.
struct Sketch {
    frame: Frame,
    corners: Vec<Point>,
    vertices: Vec<Shape>,
    edges: FastMap<(usize, usize), Shape>,
}

impl Sketch {
    fn new(model: &mut Model, frame: Frame, corners: &[(f64, f64)]) -> Self {
        let corners: Vec<Point> = corners
            .iter()
            .map(|&(u, v)| frame.origin() + frame.x().vector() * u + frame.y().vector() * v)
            .collect();
        let vertices = corners
            .iter()
            .map(|&p| ogeom_algo::make_vertex(model, p).shape)
            .collect();
        Self {
            frame,
            corners,
            vertices,
            edges: FastMap::default(),
        }
    }

    fn edge(&mut self, model: &mut Model, a: usize, b: usize) -> Shape {
        if let Some(edge) = self.edges.get(&(a, b)) {
            return edge.clone();
        }
        if let Some(edge) = self.edges.get(&(b, a)) {
            return edge.reversed();
        }
        let (from, to) = (self.corners[a], self.corners[b]);
        let length = (to - from).magnitude();
        let line = LineCurve::over(
            Axis {
                location: from,
                direction: Direction::new(to - from, T).unwrap(),
            },
            0.0,
            length,
        )
        .unwrap();
        let edge = make_edge_between(
            model,
            line.into(),
            (0.0, length),
            &self.vertices[a],
            &self.vertices[b],
            T,
        )
        .unwrap()
        .shape;
        self.edges.insert((a, b), edge.clone());
        edge
    }

    fn face(&mut self, model: &mut Model, ring: &[usize]) -> Shape {
        let edges: Vec<Shape> = (0..ring.len())
            .map(|i| self.edge(model, ring[i], ring[(i + 1) % ring.len()]))
            .collect();
        let wire = make_wire(model, &edges, T).unwrap().shape;
        let surface: SurfaceGeometry =
            PlaneSurface::over(Plane::new(self.frame), (-50.0, 50.0), (-50.0, 50.0))
                .unwrap()
                .into();
        make_face(model, surface, &[wire], T).unwrap().shape
    }

    fn shared(&self, a: usize, b: usize) -> Shape {
        self.edges
            .get(&(a, b))
            .or_else(|| self.edges.get(&(b, a)))
            .unwrap()
            .clone()
    }
}

/// The xz plane, faces on it facing -y.
fn xz() -> Frame {
    Frame::new(Point::ORIGIN, -Direction::Y, Direction::X, T).unwrap()
}

/// Two unit squares on the xz plane, z from 0 to 1: x from `a` to `a + 1`
/// and from `b` to `b + 1`. With `b = a + 1` they share the edge x = b.
fn two_squares(model: &mut Model, a: f64, b: f64) -> (Sketch, Shape, Shape) {
    let mut corners = vec![(a, 0.0), (a + 1.0, 0.0), (a + 1.0, 1.0), (a, 1.0)];
    let shared = (b - a - 1.0).abs() < 1e-12;
    if shared {
        corners.extend([(b + 1.0, 0.0), (b + 1.0, 1.0)]);
    } else {
        corners.extend([(b, 0.0), (b + 1.0, 0.0), (b + 1.0, 1.0), (b, 1.0)]);
    }
    let mut sketch = Sketch::new(model, xz(), &corners);
    let left = sketch.face(model, &[0, 1, 2, 3]);
    let right = if shared {
        sketch.face(model, &[1, 4, 5, 2])
    } else {
        sketch.face(model, &[4, 5, 6, 7])
    };
    (sketch, left, right)
}

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom_algo::volume_properties(model, shape, Deflection::for_tolerances(T), T)
        .unwrap()
        .mass
}

fn assert_valid(model: &Model, shape: &Shape) {
    let diagnosis = ogeom_algo::check(model, shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
}

/// The solid `face` generated.
fn solid_of(model: &Model, built: &Built, face: &Shape) -> Shape {
    built
        .history
        .generated(face)
        .iter()
        .find(|s| model.kind_of(s).unwrap() == ShapeType::Solid)
        .unwrap()
        .clone()
}

/// The faces among what `edge` generated.
fn walls_of(model: &Model, built: &Built, edge: &Shape) -> Vec<Shape> {
    built
        .history
        .generated(edge)
        .iter()
        .filter(|s| model.kind_of(s).unwrap() == ShapeType::Face)
        .cloned()
        .collect()
}

/// Checks a sweep of two faces apart: a compound of two valid solids, each
/// of the volume `want` gives for its face, and each face's solid as the
/// same call on that face alone gives.
fn check_apart(
    model: &mut Model,
    built: &Built,
    faces: [&Shape; 2],
    want: [f64; 2],
    bound: f64,
    alone: impl Fn(&mut Model, &Shape) -> Built,
    name: &str,
) {
    assert_eq!(model.kind_of(&built.shape).unwrap(), ShapeType::Compound);
    assert_valid(model, &built.shape);
    assert_eq!(
        explore(model, &built.shape, Filter::OfType(ShapeType::Solid))
            .unwrap()
            .len(),
        2
    );
    for (face, want) in faces.into_iter().zip(want) {
        let solid = solid_of(model, built, face);
        assert_valid(model, &solid);
        let v = volume(model, &solid);
        let single = alone(model, face);
        let v_alone = volume(model, &single.shape);
        eprintln!("{name}, apart: {v} (alone {v_alone}) against {want}");
        assert!((v - want).abs() <= bound * want, "{v} against {want}");
        assert!(
            (v - v_alone).abs() <= 1e-9 * want,
            "{v} against {v_alone} alone"
        );
    }
}

/// Checks a sweep of two faces sharing `shared`: one valid compsolid of
/// two solids of the volumes `want` gives, the walls the shared edge swept
/// held by both solids from opposite sides and by no third face, and every
/// profile edge generating walls.
#[allow(clippy::too_many_arguments)]
fn check_shared(
    model: &Model,
    built: &Built,
    sketch: &Sketch,
    faces: [&Shape; 2],
    shared: &Shape,
    want: [f64; 2],
    bound: f64,
    name: &str,
) {
    assert_eq!(model.kind_of(&built.shape).unwrap(), ShapeType::CompSolid);
    assert_valid(model, &built.shape);
    let solids = [
        solid_of(model, built, faces[0]),
        solid_of(model, built, faces[1]),
    ];
    for (solid, want) in solids.iter().zip(want) {
        assert_valid(model, solid);
        let v = volume(model, solid);
        eprintln!("{name}, shared edge: {v} against {want}");
        assert!((v - want).abs() <= bound * want, "{v} against {want}");
    }
    let walls = walls_of(model, built, shared);
    assert!(!walls.is_empty());
    for wall in &walls {
        let held: Vec<Vec<Shape>> = solids
            .iter()
            .map(|s| {
                explore(model, s, Filter::OfType(ShapeType::Face))
                    .unwrap()
                    .into_iter()
                    .filter(|f| f.node() == wall.node())
                    .collect()
            })
            .collect();
        assert_eq!((held[0].len(), held[1].len()), (1, 1), "a shared wall");
        assert_ne!(held[0][0].orientation(), held[1][0].orientation());
    }
    // No doubled wall: the faces of the two solids less the shared walls.
    let count = |s: &Shape| explore_unique(model, s, ShapeType::Face).unwrap().len();
    assert_eq!(
        count(&built.shape),
        count(&solids[0]) + count(&solids[1]) - walls.len()
    );
    for edge in sketch.edges.values() {
        assert!(
            !walls_of(model, built, edge).is_empty(),
            "an edge sweeps no wall"
        );
    }
}

/// A helical sweep's volume for a profile in a plane through the axis: by
/// Pappus, its area times the length its centroid runs round the axis,
/// 2 pi r per turn (the advance along the axis lies in the profile's own
/// plane and sweeps nothing).
fn helical_pappus(area: f64, centroid_radius: f64, turns: f64) -> f64 {
    area * TAU * centroid_radius * turns
}

#[test]
fn a_helical_sweep_takes_faces_apart_and_faces_sharing_an_edge() {
    let axis = Axis {
        location: Point::ORIGIN,
        direction: Direction::Z,
    };
    let (pitch, turns) = (3.0, 1.5);
    let sweep = |model: &mut Model, profile: &Shape| {
        ogeom_offset::make_helical_sweep(model, profile, axis, pitch, turns, false, 0.0, T).unwrap()
    };
    // The walls are fitted to a hundred confusions of the screw images.
    let bound = 1e-5;

    let mut model = Model::new();
    let (_, a, b) = two_squares(&mut model, 3.0, 6.0);
    let profile = make_compound(&mut model, &[a.clone(), b.clone()])
        .unwrap()
        .shape;
    let built = sweep(&mut model, &profile);
    check_apart(
        &mut model,
        &built,
        [&a, &b],
        [
            helical_pappus(1.0, 3.5, turns),
            helical_pappus(1.0, 6.5, turns),
        ],
        bound,
        sweep,
        "helical sweep",
    );

    let mut model = Model::new();
    let (sketch, a, b) = two_squares(&mut model, 3.0, 4.0);
    let profile = make_shell(&mut model, &[a.clone(), b.clone()])
        .unwrap()
        .shape;
    let built = sweep(&mut model, &profile);
    check_shared(
        &model,
        &built,
        &sketch,
        [&a, &b],
        &sketch.shared(1, 2),
        [
            helical_pappus(1.0, 3.5, turns),
            helical_pappus(1.0, 4.5, turns),
        ],
        bound,
        "helical sweep",
    );

    // One face meets another a turn on: x 3..4 at z 0..1, and the same
    // band lifted to z 2.5..3.5, which a turn (pitch 3) carries to
    // z 5.5..6.5 and the first to 3..4, through it.
    let mut model = Model::new();
    let (_, a, _) = two_squares(&mut model, 3.0, 9.0);
    let (_, c, _) = two_squares(&mut model, 3.0, 9.0);
    let lifted = ogeom_algo::transformed(
        &mut model,
        &c,
        ogeom_math::Transform::translation(Vector::new(0.0, 0.0, 2.5)),
    )
    .unwrap()
    .shape;
    let profile = make_compound(&mut model, &[a, lifted]).unwrap().shape;
    let err =
        ogeom_offset::make_helical_sweep(&mut model, &profile, axis, pitch, turns, false, 0.0, T)
            .unwrap_err()
            .to_string();
    assert!(err.contains("turn(s) on"), "{err}");
}

/// A unit square on the xz plane with its lower left corner at (`x`, `z`).
fn unit_square(model: &mut Model, x: f64, z: f64) -> Shape {
    let mut sketch = Sketch::new(
        model,
        xz(),
        &[(x, z), (x + 1.0, z), (x + 1.0, z + 1.0), (x, z + 1.0)],
    );
    sketch.face(model, &[0, 1, 2, 3])
}

#[test]
fn a_helical_sweep_stacks_faces_at_different_radii_past_the_pitch() {
    // x 5..6 at z 0..1 and x 10..11 at z 2..3: the profile spans 3 along
    // the axis against a pitch of 2.5, but the two bands of radius never
    // meet, so each face clears the other's turns.
    let axis = Axis {
        location: Point::ORIGIN,
        direction: Direction::Z,
    };
    let (pitch, turns) = (2.5, 2.0);
    let mut model = Model::new();
    let a = unit_square(&mut model, 5.0, 0.0);
    let b = unit_square(&mut model, 10.0, 2.0);
    let profile = make_compound(&mut model, &[a.clone(), b.clone()])
        .unwrap()
        .shape;
    let sweep = |model: &mut Model, profile: &Shape| {
        ogeom_offset::make_helical_sweep(model, profile, axis, pitch, turns, false, 0.0, T).unwrap()
    };
    let built = sweep(&mut model, &profile);
    check_apart(
        &mut model,
        &built,
        [&a, &b],
        [
            helical_pappus(1.0, 5.5, turns),
            helical_pappus(1.0, 10.5, turns),
        ],
        1e-5,
        sweep,
        "helical sweep stacked past the pitch",
    );
    let got = volume(&model, &built.shape);
    let want = helical_pappus(1.0, 5.5, turns) + helical_pappus(1.0, 10.5, turns);
    eprintln!("stacked helical sweep: volume {got} against Pappus {want}");
    assert!((got - want).abs() <= 1e-4 * want, "{got} against {want}");

    // The same bands two turns apart along the axis under a taper of 5 a
    // turn: one turn on, the inner face stands at x 10..11, z 2.5..3.5,
    // over the outer one. Refused, naming the faces.
    let mut model = Model::new();
    let a = unit_square(&mut model, 5.0, 0.0);
    let b = unit_square(&mut model, 10.0, 2.0);
    let profile = make_compound(&mut model, &[a, b]).unwrap().shape;
    let err =
        ogeom_offset::make_helical_sweep(&mut model, &profile, axis, pitch, turns, false, 5.0, T)
            .unwrap_err()
            .to_string();
    assert!(
        err.contains("face 1 of the profile meets face 0 1 turn(s) on"),
        "{err}"
    );
}

#[test]
fn a_pipe_shell_takes_faces_apart_and_faces_sharing_an_edge() {
    // Down a quarter turn of radius 10 about the line x = -10 along z,
    // setting off along +y from the origin: each section turns about that
    // line, so by Pappus a face's solid is its area times pi / 2 times its
    // centroid's distance from the line.
    let pipe = |model: &mut Model, profile: &Shape| {
        let frame = Frame::new(Point::new(-10.0, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap();
        let arc = ogeom_algo::make_edge(
            model,
            ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, 10.0, T).unwrap()).into(),
            (0.0, core::f64::consts::FRAC_PI_2),
            T,
        )
        .unwrap()
        .shape;
        let spine = make_wire(model, &[arc], T).unwrap().shape;
        ogeom_offset::make_pipe_shell_with(
            model,
            profile,
            &spine,
            &ogeom_offset::PipeLaw::RotationMinimizing,
            ogeom_offset::PipeCorners::Mitre,
            1e-4,
            T,
        )
        .unwrap()
    };
    let quarter = |r: f64| core::f64::consts::FRAC_PI_2 * r;
    let bound = 1e-6;

    let mut model = Model::new();
    let (_, a, b) = two_squares(&mut model, 3.0, 6.0);
    let profile = make_compound(&mut model, &[a.clone(), b.clone()])
        .unwrap()
        .shape;
    let built = pipe(&mut model, &profile);
    check_apart(
        &mut model,
        &built,
        [&a, &b],
        [quarter(13.5), quarter(16.5)],
        bound,
        pipe,
        "pipe shell",
    );

    let mut model = Model::new();
    let (sketch, a, b) = two_squares(&mut model, 3.0, 4.0);
    let profile = make_shell(&mut model, &[a.clone(), b.clone()])
        .unwrap()
        .shape;
    let built = pipe(&mut model, &profile);
    check_shared(
        &model,
        &built,
        &sketch,
        [&a, &b],
        &sketch.shared(1, 2),
        [quarter(13.5), quarter(14.5)],
        bound,
        "pipe shell",
    );
}

#[test]
fn a_revolution_up_to_a_face_takes_faces_apart_and_faces_sharing_an_edge() {
    // About the z axis up to the plane through it at an angle of one
    // radian from the profile's: every point turns by one radian, so by
    // Pappus a face's solid is its area times its centroid's distance
    // from the axis.
    let axis = Axis {
        location: Point::ORIGIN,
        direction: Direction::Z,
    };
    let turned = |model: &mut Model, profile: &Shape| {
        let (s, c) = 1.0_f64.sin_cos();
        let frame = Frame::new(
            Point::ORIGIN,
            Direction::new(Vector::new(-s, c, 0.0), T).unwrap(),
            Direction::Z,
            T,
        )
        .unwrap();
        let surface: SurfaceGeometry =
            PlaneSurface::over(Plane::new(frame), (-50.0, 50.0), (-50.0, 50.0))
                .unwrap()
                .into();
        let limit = ogeom_algo::make_natural_face(model, surface).unwrap().shape;
        ogeom_offset::make_revolution_until(model, profile, axis, &limit, T).unwrap()
    };
    let bound = 1e-6;

    let mut model = Model::new();
    let (_, a, b) = two_squares(&mut model, 3.0, 6.0);
    let profile = make_compound(&mut model, &[a.clone(), b.clone()])
        .unwrap()
        .shape;
    let built = turned(&mut model, &profile);
    check_apart(
        &mut model,
        &built,
        [&a, &b],
        [3.5, 6.5],
        bound,
        turned,
        "revolution up to a face",
    );

    let mut model = Model::new();
    let (sketch, a, b) = two_squares(&mut model, 3.0, 4.0);
    let profile = make_shell(&mut model, &[a.clone(), b.clone()])
        .unwrap()
        .shape;
    let built = turned(&mut model, &profile);
    check_shared(
        &model,
        &built,
        &sketch,
        [&a, &b],
        &sketch.shared(1, 2),
        [3.5, 4.5],
        bound,
        "revolution up to a face",
    );
}

#[test]
fn a_tapered_prism_takes_faces_apart_and_refuses_faces_sharing_an_edge() {
    // Unit squares 2 along y with a taper of 0.05: the section at height z
    // is the square grown by z tan(0.05) on every side, so the volume is
    // the integral of (1 + 2 z t)^2, h + 2 t h^2 + 4 t^2 h^3 / 3.
    let (h, taper) = (2.0_f64, 0.05_f64);
    let t = taper.tan();
    let want = h + 2.0 * t * h * h + 4.0 * t * t * h * h * h / 3.0;
    let tapered = |model: &mut Model, profile: &Shape| {
        ogeom_algo::make_prism_tapered(model, profile, Vector::new(0.0, h, 0.0), taper, T).unwrap()
    };

    let mut model = Model::new();
    let (_, a, b) = two_squares(&mut model, 3.0, 6.0);
    let profile = make_compound(&mut model, &[a.clone(), b.clone()])
        .unwrap()
        .shape;
    let built = tapered(&mut model, &profile);
    check_apart(
        &mut model,
        &built,
        [&a, &b],
        [want, want],
        1e-9,
        tapered,
        "tapered prism",
    );
    for edge in explore_unique(&model, &profile, ShapeType::Edge).unwrap() {
        assert_eq!(walls_of(&model, &built, &edge).len(), 1);
    }

    let mut model = Model::new();
    let (_, a, b) = two_squares(&mut model, 3.0, 4.0);
    let profile = make_shell(&mut model, &[a, b]).unwrap().shape;
    let err =
        ogeom_algo::make_prism_tapered(&mut model, &profile, Vector::new(0.0, h, 0.0), taper, T)
            .unwrap_err()
            .to_string();
    assert!(err.contains("share an edge"), "{err}");
}

/// The planar face over x and z in [-20, 20] of the plane y = 3 + k x.
fn leaning_stop(model: &mut Model, k: f64) -> Shape {
    let corners = [(-20.0, -20.0), (20.0, -20.0), (20.0, 20.0), (-20.0, 20.0)]
        .map(|(x, z)| Point::new(x, 3.0 + k * x, z));
    let wire = ogeom_algo::make_polygon(model, &corners, true, T)
        .unwrap()
        .shape;
    let normal = Direction::new(Vector::new(-k, 1.0, 0.0), T).unwrap();
    let frame = Frame::new(corners[0], normal, Direction::Z, T).unwrap();
    let surface: SurfaceGeometry =
        PlaneSurface::over(Plane::new(frame), (-100.0, 100.0), (-100.0, 100.0))
            .unwrap()
            .into();
    make_face(model, surface, &[wire], T).unwrap().shape
}

#[test]
fn a_prism_up_to_a_face_takes_faces_apart_and_faces_sharing_an_edge() {
    // Along +y up to the plane y = 3 + x / 5: a unit square over x from a
    // to a + 1 holds the integral of 3 + x / 5, 3 + (a + 1/2) / 5.
    let until = |model: &mut Model, profile: &Shape| {
        let stop = leaning_stop(model, 0.2);
        ogeom_offset::make_prism_until(model, profile, Direction::Y, &[stop], 0.0, T).unwrap()
    };
    let want = |a: f64| 3.0 + (a + 0.5) / 5.0;

    let mut model = Model::new();
    let (_, a, b) = two_squares(&mut model, 3.0, 6.0);
    let profile = make_compound(&mut model, &[a.clone(), b.clone()])
        .unwrap()
        .shape;
    let built = until(&mut model, &profile);
    check_apart(
        &mut model,
        &built,
        [&a, &b],
        [want(3.0), want(6.0)],
        1e-9,
        until,
        "prism up to a face",
    );

    let mut model = Model::new();
    let (sketch, a, b) = two_squares(&mut model, 3.0, 4.0);
    let profile = make_shell(&mut model, &[a.clone(), b.clone()])
        .unwrap()
        .shape;
    let built = until(&mut model, &profile);
    check_shared(
        &model,
        &built,
        &sketch,
        [&a, &b],
        &sketch.shared(1, 2),
        [want(3.0), want(4.0)],
        1e-9,
        "prism up to a face",
    );
}

#[test]
fn a_tapered_prism_up_to_a_face_takes_faces_apart_and_refuses_faces_sharing_an_edge() {
    // Up to the plane y = 3 with a taper of 0.05: the tapered prism 3
    // high, h + 2 t h^2 + 4 t^2 h^3 / 3.
    let (h, taper) = (3.0_f64, 0.05_f64);
    let t = taper.tan();
    let want = h + 2.0 * t * h * h + 4.0 * t * t * h * h * h / 3.0;
    let until = |model: &mut Model, profile: &Shape| {
        let stop = leaning_stop(model, 0.0);
        ogeom_offset::make_prism_until_tapered(model, profile, Direction::Y, taper, &[stop], 0.0, T)
            .unwrap()
    };

    let mut model = Model::new();
    let (_, a, b) = two_squares(&mut model, 3.0, 6.0);
    let profile = make_compound(&mut model, &[a.clone(), b.clone()])
        .unwrap()
        .shape;
    let built = until(&mut model, &profile);
    check_apart(
        &mut model,
        &built,
        [&a, &b],
        [want, want],
        1e-9,
        until,
        "tapered prism up to a face",
    );

    let mut model = Model::new();
    let (_, a, b) = two_squares(&mut model, 3.0, 4.0);
    let profile = make_shell(&mut model, &[a, b]).unwrap().shape;
    let stop = leaning_stop(&mut model, 0.0);
    let err = ogeom_offset::make_prism_until_tapered(
        &mut model,
        &profile,
        Direction::Y,
        taper,
        &[stop],
        0.0,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(err.contains("share an edge"), "{err}");
}

/// A rectangle on the xy plane, x from `x0` to `x1` and y from 0 to 3.
fn xy_rect(model: &mut Model, x0: f64, x1: f64) -> Shape {
    let frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap();
    let mut sketch = Sketch::new(model, frame, &[(x0, 0.0), (x1, 0.0), (x1, 3.0), (x0, 3.0)]);
    sketch.face(model, &[0, 1, 2, 3])
}

/// `f` integrated over `a..b` by Simpson's rule on `n` (even) panels.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let mut sum = f(a) + f(b);
    for k in 1..n {
        sum += f(a + h * f64::from(k)) * if k % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

#[test]
fn a_revolution_up_to_a_face_turns_faces_on_both_sides_of_the_axis() {
    // x 2..4 and x -4..-2 on the xy plane, about the y axis, up to the
    // plane x = -1. A point at radius r on the right starts at x = r and
    // stops where r cos t = -1, after acos(-1 / r); on the left it starts
    // at x = -r and stops after acos(1 / r). Each turns less than half a
    // turn, and their angles never meet. By Pappus over strips of radius:
    // volume = 3 ∫ r t(r) dr.
    let axis = Axis {
        location: Point::ORIGIN,
        direction: Direction::Y,
    };
    let turned = |model: &mut Model, profile: &Shape| {
        let frame = Frame::new(Point::new(-1.0, 0.0, 0.0), Direction::X, Direction::Y, T).unwrap();
        let surface: SurfaceGeometry =
            PlaneSurface::over(Plane::new(frame), (-50.0, 50.0), (-50.0, 50.0))
                .unwrap()
                .into();
        let limit = ogeom_algo::make_natural_face(model, surface).unwrap().shape;
        ogeom_offset::make_revolution_until(model, profile, axis, &limit, T).unwrap()
    };
    let right_want = 3.0 * simpson(|r| r * (-1.0 / r).acos(), 2.0, 4.0, 2000);
    let left_want = 3.0 * simpson(|r| r * (1.0 / r).acos(), 2.0, 4.0, 2000);
    let mut model = Model::new();
    let right = xy_rect(&mut model, 2.0, 4.0);
    let left = xy_rect(&mut model, -4.0, -2.0);
    let profile = make_compound(&mut model, &[right.clone(), left.clone()])
        .unwrap()
        .shape;
    let built = turned(&mut model, &profile);
    check_apart(
        &mut model,
        &built,
        [&right, &left],
        [right_want, left_want],
        1e-4,
        turned,
        "revolution up to a face, both sides",
    );
    let got = volume(&model, &built.shape);
    let want = right_want + left_want;
    eprintln!("revolution up to a face, both sides: {got} against {want}");
    assert!((got - want).abs() <= 1e-4 * want, "{got} against {want}");
    // Each profile edge still generates the walls it turned.
    for face in [&right, &left] {
        for edge in explore_unique(&model, face, ShapeType::Edge).unwrap() {
            assert!(
                !walls_of(&model, &built, &edge).is_empty(),
                "an edge turns no wall"
            );
        }
    }
}
