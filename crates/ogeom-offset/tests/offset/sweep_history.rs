//! Each sweep's history, against the sweep's own definition: a face a
//! profile edge is recorded as generating is one whose every sampled point
//! lies on the path that edge sweeps out, and every such face is recorded.
//! The paths are written here from each operation's documented motion (a
//! screw, a translation turned at a mitre, a revolution), not read from
//! the construction.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::History;
use ogeom_algo::sweep::roles;
use ogeom_core::{Role, Tolerances};
use ogeom_geom::{PlaneSurface, SurfaceGeometry};
use ogeom_math::{Axis, Direction, Plane, Point, Transform, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A motion of the profile: where its point `p` stands at sweep parameter
/// `s`. Affine in `p` for each `s`, so a straight profile edge stays a
/// segment.
type Motion = Box<dyn Fn(f64, Point) -> Point>;

/// One run of the sweep: a motion over a parameter range.
struct Run {
    motion: Motion,
    range: (f64, f64),
}

/// The distance from `p` to segment `a`-`b`.
fn to_segment(p: Point, a: Point, b: Point) -> f64 {
    let d = b - a;
    let t = ((p - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
    p.distance(a + d * t)
}

/// The distance from `p` to the surface the segment `a`-`b` sweeps under
/// `runs`: a dense scan of each run's parameter, then a golden-section
/// search about every scanned dip.
fn to_swept(p: Point, a: Point, b: Point, runs: &[Run]) -> f64 {
    let mut best = f64::INFINITY;
    for run in runs {
        let at = |s: f64| to_segment(p, (run.motion)(s, a), (run.motion)(s, b));
        let n = 240;
        let (lo, hi) = run.range;
        let step = (hi - lo) / f64::from(n);
        let scan: Vec<f64> = (0..=n).map(|k| at(lo + step * f64::from(k))).collect();
        for k in 0..=n as usize {
            let dips =
                (k == 0 || scan[k] <= scan[k - 1]) && (k == n as usize || scan[k] <= scan[k + 1]);
            if !dips {
                continue;
            }
            #[allow(clippy::cast_precision_loss)]
            let centre = lo + step * k as f64;
            let (mut x0, mut x1) = ((centre - step).max(lo), (centre + step).min(hi));
            let g = 0.5 * (5.0_f64.sqrt() - 1.0);
            for _ in 0..80 {
                let (c, d) = (x1 - g * (x1 - x0), x0 + g * (x1 - x0));
                if at(c) < at(d) {
                    x1 = d;
                } else {
                    x0 = c;
                }
            }
            best = best.min(at(0.5 * (x0 + x1))).min(scan[k]);
        }
    }
    best
}

/// A plane face through the corners, in order.
fn polygon_face(model: &mut Model, corners: &[Point]) -> Shape {
    let wire = ogeom_algo::make_polygon(model, corners, true, T)
        .unwrap()
        .shape;
    let plane = ogeom_algo::find_plane(model, &wire, T).unwrap().unwrap();
    let surface: SurfaceGeometry = PlaneSurface::new(plane).into();
    ogeom_algo::make_face(model, surface, &[wire], T)
        .unwrap()
        .shape
}

/// A straight wire through the points.
fn path(model: &mut Model, points: &[Point]) -> Shape {
    ogeom_algo::make_polygon(model, points, false, T)
        .unwrap()
        .shape
}

/// The two ends of a straight profile edge, placed.
fn ends_of(model: &Model, edge: &Shape) -> (Point, Point) {
    let (curve, range) = ogeom_algo::placed_edge_curve(model, edge, T)
        .unwrap()
        .unwrap();
    use ogeom_geom::Curve3d as _;
    (
        curve.point_at(range.0, T).unwrap(),
        curve.point_at(range.1, T).unwrap(),
    )
}

/// Points of `face`: its mesh's nodes, and each triangle's centre carried
/// onto the face's surface, so a face meshed by its corners alone still
/// shows its inside.
fn samples(model: &Model, face: &Shape) -> Vec<Point> {
    let deflection = ogeom_mesh::Deflection {
        chord: 1e-2,
        ..ogeom_mesh::Deflection::default()
    };
    let mesh = ogeom_mesh::triangulate(model, face, deflection, T).unwrap();
    let data = model.node(face).unwrap().data().as_face().unwrap();
    let surface = model.geometry().surface(data.surface).unwrap();
    let placement = face.transform(model.datums()).unwrap();
    let inverse = placement.inverse().unwrap();
    let mut out = mesh.positions.clone();
    for tri in &mesh.triangles {
        let [a, b, c] = tri.map(|i| mesh.positions[i as usize]);
        let centre = Point::new(
            (a.x + b.x + c.x) / 3.0,
            (a.y + b.y + c.y) / 3.0,
            (a.z + b.z + c.z) / 3.0,
        );
        let foot = ogeom_algo::project_on_surface(surface, inverse.apply(centre), 16, T).unwrap();
        out.push(placement.apply(foot.point));
    }
    // At most a few dozen, spread over the mesh's order.
    let step = out.len().div_ceil(48).max(1);
    out.into_iter().step_by(step).collect()
}

/// The role a shape's provenance gives it, and the entities it names.
fn role_of(model: &Model, shape: &Shape) -> Option<(Role, Vec<ogeom_core::EntityId>)> {
    model
        .provenance_of(shape)
        .and_then(|p| p.role().map(|r| (r, p.inputs().to_vec())))
}

/// What a sweep's history was measured to do.
struct Measured {
    /// The farthest a sampled point of a recorded wall stands off its
    /// edge's swept surface.
    worst_on: f64,
    /// The nearest any face not recorded for an edge comes to lying
    /// wholly on that edge's swept surface: its farthest sample from it.
    least_off: f64,
}

/// Checks the history of a sweep whose result is `shape`:
///
/// - each profile edge generates exactly the faces of `shape` whose every
///   sample lies within `bound` of its swept surface (`runs`), and at
///   least one;
/// - every face of `shape` is traced from the profile, one of its edges,
///   or `others`;
/// - the faces carrying [`roles::SWEEP_BOTTOM`] and [`roles::SWEEP_TOP`]
///   name `bottom_from` and `top_from` and lie in `bottom_plane` and
///   `top_plane`.
#[allow(clippy::too_many_arguments)]
fn check_sweep(
    model: &Model,
    shape: &Shape,
    history: &History,
    profile: &Shape,
    others: Option<&[&Shape]>,
    runs: &[Run],
    bound: f64,
    caps: &[(Role, &Shape, Option<Plane>)],
) -> Measured {
    let edges = explore_unique(model, profile, ShapeType::Edge).unwrap();
    let faces = explore_unique(model, shape, ShapeType::Face).unwrap();
    let mut measured = Measured {
        worst_on: 0.0,
        least_off: f64::INFINITY,
    };
    let face_samples: Vec<Vec<Point>> = faces.iter().map(|f| samples(model, f)).collect();
    for edge in &edges {
        let (a, b) = ends_of(model, edge);
        let generated = history.generated(edge);
        let mut walls = 0;
        for (face, points) in faces.iter().zip(&face_samples) {
            let off = points
                .iter()
                .map(|p| to_swept(*p, a, b, runs))
                .fold(0.0, f64::max);
            let recorded = generated.iter().any(|g| g.is_same(face));
            if recorded {
                walls += 1;
                measured.worst_on = measured.worst_on.max(off);
                if off > bound {
                    let others: Vec<f64> = edges
                        .iter()
                        .map(|o| {
                            let (a, b) = ends_of(model, o);
                            points
                                .iter()
                                .map(|p| to_swept(*p, a, b, runs))
                                .fold(0.0, f64::max)
                        })
                        .collect();
                    let median = {
                        let mut d: Vec<f64> =
                            points.iter().map(|p| to_swept(*p, a, b, runs)).collect();
                        d.sort_by(f64::total_cmp);
                        d[d.len() / 2]
                    };
                    panic!(
                        "a recorded wall stands {off} off its edge's swept surface (median {median}); against each edge {others:?}"
                    );
                }
            } else {
                measured.least_off = measured.least_off.min(off);
                assert!(
                    off > bound,
                    "a face lying on an edge's swept surface (within {off}) is not recorded: {:?}, role {:?}",
                    ogeom_algo::shape_bounds(model, face, T).unwrap(),
                    role_of(model, face)
                );
            }
        }
        assert!(walls > 0, "an edge generates no face");
    }
    // Every face is reached from some input.
    let mut inputs: Vec<&Shape> = vec![profile];
    inputs.extend(edges.iter());
    let vertices = explore_unique(model, profile, ShapeType::Vertex).unwrap();
    inputs.extend(vertices.iter());
    inputs.extend(others.unwrap_or_default().iter().copied());
    for face in faces.iter().filter(|_| others.is_some()) {
        let reached = inputs.iter().any(|i| {
            history.generated(i).iter().any(|g| g.is_same(face))
                || history.modified(i).iter().any(|g| g.is_same(face))
        });
        assert!(
            reached,
            "a face of the sweep is traced from no input: {:?}, role {:?}",
            ogeom_algo::shape_bounds(model, face, T).unwrap(),
            role_of(model, face)
        );
    }
    // The caps.
    for (role, from, plane) in caps {
        let with_role: Vec<(&Shape, &Vec<Point>)> = faces
            .iter()
            .zip(&face_samples)
            .filter(|(f, _)| role_of(model, f).is_some_and(|(r, _)| r == *role))
            .collect();
        assert!(!with_role.is_empty(), "no face carries the role {role:?}");
        for (face, points) in with_role {
            let (_, named) = role_of(model, face).unwrap();
            assert_eq!(
                named,
                model.identity_of(from).into_iter().collect::<Vec<_>>()
            );
            if let Some(plane) = plane {
                let off = points
                    .iter()
                    .map(|p| plane.distance_to(*p))
                    .fold(0.0, f64::max);
                assert!(off <= bound, "a cap stands {off} off its plane");
            }
        }
    }
    measured
}

/// A square of side `2 * half` about `centre`, in the plane of `u` and
/// `v`.
fn square_corners(centre: Point, u: Vector, v: Vector, half: f64) -> Vec<Point> {
    [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
        .iter()
        .map(|(a, b)| centre + u * (a * half) + v * (b * half))
        .collect()
}

#[test]
fn a_helical_sweep_traces_each_wall_to_its_edge() {
    let mut model = Model::new();
    // A unit square in the XZ plane, clear of the z axis, screwed one and
    // a half turns at a pitch of three.
    let corners = [
        Point::new(2.0, 0.0, 0.0),
        Point::new(3.0, 0.0, 0.0),
        Point::new(3.0, 0.0, 1.0),
        Point::new(2.0, 0.0, 1.0),
    ];
    let profile = polygon_face(&mut model, &corners);
    let axis = Axis::new(Point::ORIGIN, Direction::Z);
    let (pitch, turns) = (3.0, 1.5);
    let built =
        ogeom_offset::make_helical_sweep(&mut model, &profile, axis, pitch, turns, false, 0.0, T)
            .unwrap();
    let total = core::f64::consts::TAU * turns;
    let screw = move |s: f64, p: Point| -> Point {
        Transform::translation(Vector::new(0.0, 0.0, pitch * s / core::f64::consts::TAU))
            .apply(Transform::rotation(axis, s).apply(p))
    };
    let runs = [Run {
        motion: Box::new(screw),
        range: (0.0, total),
    }];
    let start = Plane::through(Point::ORIGIN, Direction::Y);
    let end = {
        let n = Vector::new(-total.sin(), total.cos(), 0.0);
        Plane::through(screw(total, Point::ORIGIN), Direction::new(n, T).unwrap())
    };
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[]),
        &runs,
        1e-3,
        &[
            (roles::SWEEP_BOTTOM, &profile, Some(start)),
            (roles::SWEEP_TOP, &profile, Some(end)),
        ],
    );
    eprintln!(
        "helical: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

/// A run carrying the profile by `turn` and then along `dir` from `from`
/// (the point the profile's own `centre` is carried to), over `range`.
fn leg(turn: Transform, centre: Point, from: Point, dir: Vector, range: (f64, f64)) -> Run {
    Run {
        motion: Box::new(move |s, p| from + dir * s + (turn.apply(p) - turn.apply(centre))),
        range,
    }
}

/// A run turning the profile, already carried by `before`, about `axis`
/// through up to `angle`.
fn turn_run(before: Transform, axis: Axis, angle: f64) -> Run {
    Run {
        motion: Box::new(move |s, p| Transform::rotation(axis, s).apply(before.apply(p))),
        range: (0.0, angle),
    }
}

/// A square of half-width a half in the XY plane about the origin: the
/// section of the pipes below, square to a spine starting up the z axis.
fn xy_square(model: &mut Model) -> Shape {
    let corners = square_corners(
        Point::ORIGIN,
        Vector::new(1.0, 0.0, 0.0),
        Vector::new(0.0, 1.0, 0.0),
        0.5,
    );
    polygon_face(model, &corners)
}

#[test]
fn a_mitred_pipe_traces_each_piece_of_a_wall_to_its_edge() {
    // Up the z axis, then along x: under the rotation-minimizing frame the
    // section turns a quarter turn about y at the corner, and each wall is
    // its leg's prism run on to the plane halving the corner.
    let mut model = Model::new();
    let profile = xy_square(&mut model);
    let (up, along) = (3.0, 2.0);
    let corner = Point::new(0.0, 0.0, up);
    let spine = path(
        &mut model,
        &[Point::ORIGIN, corner, Point::new(along, 0.0, up)],
    );
    let built = ogeom_offset::make_pipe_shell_with(
        &mut model,
        &profile,
        &spine,
        &ogeom_offset::PipeLaw::RotationMinimizing,
        ogeom_offset::PipeCorners::Mitre,
        1e-4,
        T,
    )
    .unwrap();
    let quarter = Transform::rotation(
        Axis::new(Point::ORIGIN, Direction::Y),
        core::f64::consts::FRAC_PI_2,
    );
    let runs = [
        leg(
            Transform::IDENTITY,
            Point::ORIGIN,
            Point::ORIGIN,
            Vector::new(0.0, 0.0, 1.0),
            (0.0, up + 1.0),
        ),
        leg(
            quarter,
            Point::ORIGIN,
            corner,
            Vector::new(1.0, 0.0, 0.0),
            (-1.0, along),
        ),
    ];
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[&spine]),
        &runs,
        1e-6,
        &[
            (
                roles::SWEEP_BOTTOM,
                &profile,
                Some(Plane::through(Point::ORIGIN, Direction::Z)),
            ),
            (
                roles::SWEEP_TOP,
                &profile,
                Some(Plane::through(Point::new(along, 0.0, up), Direction::X)),
            ),
        ],
    );
    // Each side wall is two pieces, one down either leg; the walls in the
    // plane of the turn are one face each, their legs' prisms meeting in
    // one plane.
    let edges = explore_unique(&model, &profile, ShapeType::Edge).unwrap();
    let mut counts: Vec<usize> = edges
        .iter()
        .map(|e| {
            built
                .history
                .generated(e)
                .iter()
                .filter(|g| model.kind_of(g).unwrap() == ShapeType::Face)
                .count()
        })
        .collect();
    counts.sort_unstable();
    eprintln!(
        "mitred pipe: walls per edge {counts:?}, recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn a_round_cornered_pipe_traces_its_corner_to_the_edges() {
    // As above, with the corner rounded: each leg ends square at the corner
    // and the section's half outside the turn revolves about the corner's
    // axis, a line along y through the corner offset outward... the axis
    // stands at the corner itself for a section turned about its centre.
    let mut model = Model::new();
    let profile = xy_square(&mut model);
    let (up, along) = (3.0, 2.0);
    let corner = Point::new(0.0, 0.0, up);
    let spine = path(
        &mut model,
        &[Point::ORIGIN, corner, Point::new(along, 0.0, up)],
    );
    let built = ogeom_offset::make_pipe_shell_with(
        &mut model,
        &profile,
        &spine,
        &ogeom_offset::PipeLaw::RotationMinimizing,
        ogeom_offset::PipeCorners::Round,
        1e-4,
        T,
    )
    .unwrap();
    let quarter = Transform::rotation(
        Axis::new(Point::ORIGIN, Direction::Y),
        core::f64::consts::FRAC_PI_2,
    );
    let lift = Transform::translation(corner.to_vector());
    let runs = [
        leg(
            Transform::IDENTITY,
            Point::ORIGIN,
            Point::ORIGIN,
            Vector::new(0.0, 0.0, 1.0),
            (0.0, up),
        ),
        turn_run(
            lift,
            Axis::new(corner, Direction::Y),
            core::f64::consts::FRAC_PI_2,
        ),
        leg(
            quarter,
            Point::ORIGIN,
            corner,
            Vector::new(1.0, 0.0, 0.0),
            (0.0, along),
        ),
    ];
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[&spine]),
        &runs,
        1e-6,
        &[
            (
                roles::SWEEP_BOTTOM,
                &profile,
                Some(Plane::through(Point::ORIGIN, Direction::Z)),
            ),
            (
                roles::SWEEP_TOP,
                &profile,
                Some(Plane::through(Point::new(along, 0.0, up), Direction::X)),
            ),
        ],
    );
    eprintln!(
        "round-cornered pipe: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn a_pipe_round_a_closed_spine_traces_every_wall() {
    // A square loop in the XY plane started halfway along its first side,
    // the section square to it: no caps, each wall mitred at four corners,
    // the section a quarter turn further round about z down each leg.
    let mut model = Model::new();
    let c = Point::new(2.0, 0.0, 0.0);
    let corners = square_corners(
        c,
        Vector::new(0.0, 1.0, 0.0),
        Vector::new(0.0, 0.0, 1.0),
        0.5,
    );
    let profile = polygon_face(&mut model, &corners);
    let loop_points = [
        c,
        Point::new(4.0, 0.0, 0.0),
        Point::new(4.0, 4.0, 0.0),
        Point::new(0.0, 4.0, 0.0),
        Point::ORIGIN,
        c,
    ];
    let spine = ogeom_algo::make_polygon(&mut model, &loop_points[..5], true, T)
        .unwrap()
        .shape;
    let built = ogeom_offset::make_pipe_shell_with(
        &mut model,
        &profile,
        &spine,
        &ogeom_offset::PipeLaw::RotationMinimizing,
        ogeom_offset::PipeCorners::Mitre,
        1e-4,
        T,
    )
    .unwrap();
    let dirs = [
        Vector::new(1.0, 0.0, 0.0),
        Vector::new(0.0, 1.0, 0.0),
        Vector::new(-1.0, 0.0, 0.0),
        Vector::new(0.0, -1.0, 0.0),
        Vector::new(1.0, 0.0, 0.0),
    ];
    let runs: Vec<Run> = (0..5)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let turn = Transform::rotation(
                Axis::new(c, Direction::Z),
                core::f64::consts::FRAC_PI_2 * k as f64,
            );
            let length = loop_points[k].distance(loop_points[k + 1]);
            leg(turn, c, loop_points[k], dirs[k], (-1.0, length + 1.0))
        })
        .collect();
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[&spine]),
        &runs,
        1e-6,
        &[],
    );
    eprintln!(
        "closed pipe: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn a_pipe_under_scale_and_twist_laws_traces_each_wall() {
    // Straight up the z axis, the section shrinking to half and turning a
    // quarter turn counter-clockwise about the travel, both linearly in the
    // length run.
    let mut model = Model::new();
    let profile = xy_square(&mut model);
    let length = 4.0;
    let spine = path(&mut model, &[Point::ORIGIN, Point::new(0.0, 0.0, length)]);
    let laws = ogeom_offset::PipeLaws {
        scale: ogeom_offset::SpineLaw::Linear(0.5),
        twist: ogeom_offset::SpineLaw::Linear(core::f64::consts::FRAC_PI_2),
        ..ogeom_offset::PipeLaws::default()
    };
    let tolerance = 1e-4;
    let built = ogeom_offset::make_pipe_shell_laws(
        &mut model,
        &profile,
        &spine,
        &ogeom_offset::PipeLaw::RotationMinimizing,
        &laws,
        ogeom_offset::PipeCorners::Mitre,
        tolerance,
        T,
    )
    .unwrap();
    let runs = [Run {
        motion: Box::new(move |s, p| {
            let share = s / length;
            let scaled = Point::new(p.x * (1.0 - 0.5 * share), p.y * (1.0 - 0.5 * share), 0.0);
            let turned = Transform::rotation(
                Axis::new(Point::ORIGIN, Direction::Z),
                core::f64::consts::FRAC_PI_2 * share,
            )
            .apply(scaled);
            turned + Vector::new(0.0, 0.0, s)
        }),
        range: (0.0, length),
    }];
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[&spine]),
        &runs,
        tolerance * 2.0,
        &[
            (
                roles::SWEEP_BOTTOM,
                &profile,
                Some(Plane::through(Point::ORIGIN, Direction::Z)),
            ),
            (
                roles::SWEEP_TOP,
                &profile,
                Some(Plane::through(Point::new(0.0, 0.0, length), Direction::Z)),
            ),
        ],
    );
    eprintln!(
        "law pipe: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn a_revolution_up_to_a_face_traces_its_walls_through_the_common() {
    // The unit square of the XZ plane clear of the z axis, turned about it
    // until it meets the plane through the axis at sixty degrees: that
    // plane's face is the far cap.
    let mut model = Model::new();
    let corners = [
        Point::new(2.0, 0.0, 0.0),
        Point::new(3.0, 0.0, 0.0),
        Point::new(3.0, 0.0, 1.0),
        Point::new(2.0, 0.0, 1.0),
    ];
    let profile = polygon_face(&mut model, &corners);
    let stop = core::f64::consts::FRAC_PI_3;
    let radial = Vector::new(stop.cos(), stop.sin(), 0.0);
    let limit = polygon_face(
        &mut model,
        &[
            Point::ORIGIN + radial * 1.0 - Vector::new(0.0, 0.0, 2.0),
            Point::ORIGIN + radial * 5.0 - Vector::new(0.0, 0.0, 2.0),
            Point::ORIGIN + radial * 5.0 + Vector::new(0.0, 0.0, 3.0),
            Point::ORIGIN + radial * 1.0 + Vector::new(0.0, 0.0, 3.0),
        ],
    );
    let axis = Axis::new(Point::ORIGIN, Direction::Z);
    let built = ogeom_offset::make_revolution_until(&mut model, &profile, axis, &limit, T).unwrap();
    let runs = [Run {
        motion: Box::new(move |s, p| Transform::rotation(axis, s).apply(p)),
        range: (0.0, stop),
    }];
    let limit_plane = Plane::through(
        Point::ORIGIN,
        Direction::new(Vector::new(-stop.sin(), stop.cos(), 0.0), T).unwrap(),
    );
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[&limit]),
        &runs,
        1e-6,
        &[
            (
                roles::SWEEP_BOTTOM,
                &profile,
                Some(Plane::through(Point::ORIGIN, Direction::Y)),
            ),
            (roles::SWEEP_TOP, &limit, Some(limit_plane)),
        ],
    );
    eprintln!(
        "revolution up to a face: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn an_evolved_sweep_traces_each_wall_and_its_corner_to_the_edge() {
    // A moulding: a unit square two out from an L spine in the XY plane,
    // standing in the YZ plane outside the turn. Each wall is a prism down
    // the first leg, the square turned about the corner, and a prism down
    // the second leg.
    let mut model = Model::new();
    let (first, second) = (3.0, 2.0);
    let spine = path(
        &mut model,
        &[
            Point::ORIGIN,
            Point::new(first, 0.0, 0.0),
            Point::new(first, second, 0.0),
        ],
    );
    let profile = ogeom_algo::make_polygon(
        &mut model,
        &[
            Point::new(0.0, -2.0, 0.0),
            Point::new(0.0, -1.0, 0.0),
            Point::new(0.0, -1.0, 1.0),
            Point::new(0.0, -2.0, 1.0),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let built = ogeom_offset::make_evolved(&mut model, &spine, &profile, T).unwrap();
    let corner = Point::new(first, 0.0, 0.0);
    let quarter = Transform::rotation(
        Axis::new(Point::ORIGIN, Direction::Z),
        core::f64::consts::FRAC_PI_2,
    );
    let runs = [
        leg(
            Transform::IDENTITY,
            Point::ORIGIN,
            Point::ORIGIN,
            Vector::new(1.0, 0.0, 0.0),
            (0.0, first),
        ),
        turn_run(
            Transform::translation(corner.to_vector()),
            Axis::new(corner, Direction::Z),
            core::f64::consts::FRAC_PI_2,
        ),
        leg(
            quarter,
            Point::ORIGIN,
            corner,
            Vector::new(0.0, 1.0, 0.0),
            (0.0, second),
        ),
    ];
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[&spine]),
        &runs,
        1e-6,
        &[
            (
                roles::SWEEP_BOTTOM,
                &profile,
                Some(Plane::through(Point::ORIGIN, Direction::X)),
            ),
            (
                roles::SWEEP_TOP,
                &profile,
                Some(Plane::through(Point::new(first, second, 0.0), Direction::Y)),
            ),
        ],
    );
    eprintln!(
        "evolved: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn a_sweep_surface_traces_each_strip_to_its_edge() {
    // An open L-shaped wire carried by translation up a straight spine: a
    // sheet of one face per wire edge, no caps.
    let mut model = Model::new();
    let profile = path(
        &mut model,
        &[
            Point::new(1.0, 0.0, 0.0),
            Point::ORIGIN,
            Point::new(0.0, 1.0, 0.0),
        ],
    );
    let spine = path(&mut model, &[Point::ORIGIN, Point::new(0.0, 0.0, 2.0)]);
    let built = ogeom_offset::make_sweep_surface(
        &mut model,
        &profile,
        &spine,
        &ogeom_offset::PipeLaw::Fixed,
        T,
    )
    .unwrap();
    let runs = [leg(
        Transform::IDENTITY,
        Point::ORIGIN,
        Point::ORIGIN,
        Vector::new(0.0, 0.0, 1.0),
        (0.0, 2.0),
    )];
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[&spine]),
        &runs,
        1e-6,
        &[],
    );
    eprintln!(
        "sweep surface: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn a_wall_split_by_a_fuse_still_traces_to_its_edge() {
    // A square pipe up the z axis, fused with a box across its +y wall:
    // that wall comes out in two pieces, above and below the box, and the
    // side walls notched. Through the fuse's history each piece is still
    // its edge's.
    let mut model = Model::new();
    let profile = xy_square(&mut model);
    let spine = path(&mut model, &[Point::ORIGIN, Point::new(0.0, 0.0, 3.0)]);
    let built = ogeom_offset::make_pipe_shell_with(
        &mut model,
        &profile,
        &spine,
        &ogeom_offset::PipeLaw::RotationMinimizing,
        ogeom_offset::PipeCorners::Mitre,
        1e-4,
        T,
    )
    .unwrap();
    let block = ogeom_algo::make_box(
        &mut model,
        ogeom_math::Frame::new(Point::new(-1.0, 0.3, 1.0), Direction::Z, Direction::X, T).unwrap(),
        (2.0, 0.7, 1.0),
        T,
    )
    .unwrap()
    .shape;
    let fused = ogeom_bool::fuse(&mut model, &built.shape, &block, T).unwrap();
    let history = built.history.then(&fused.history);
    let runs = [leg(
        Transform::IDENTITY,
        Point::ORIGIN,
        Point::ORIGIN,
        Vector::new(0.0, 0.0, 1.0),
        (0.0, 3.0),
    )];
    let m = check_sweep(
        &model,
        &fused.shape,
        &history,
        &profile,
        None,
        &runs,
        1e-6,
        &[],
    );
    let pieces = explore_unique(&model, &profile, ShapeType::Edge)
        .unwrap()
        .iter()
        .map(|e| {
            history
                .generated(e)
                .iter()
                .filter(|g| model.kind_of(g).unwrap() == ShapeType::Face)
                .count()
        })
        .max()
        .unwrap();
    assert_eq!(pieces, 2, "the split wall's two pieces");
    eprintln!(
        "fused pipe: recorded pieces within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

/// The square wire of half-width `half` about the z axis at height `z`.
fn ring_at(model: &mut Model, half: f64, z: f64) -> Shape {
    let corners = square_corners(
        Point::new(0.0, 0.0, z),
        Vector::new(1.0, 0.0, 0.0),
        Vector::new(0.0, 1.0, 0.0),
        half,
    );
    ogeom_algo::make_polygon(model, &corners, true, T)
        .unwrap()
        .shape
}

/// The frustum of squares narrowing from a half-width of one at the base
/// to a half at height two: each point of the base runs straight to its
/// image at the top.
fn frustum_run() -> [Run; 1] {
    [Run {
        motion: Box::new(|s, p| {
            let k = 1.0 - 0.25 * s;
            Point::new(p.x * k, p.y * k, s)
        }),
        range: (0.0, 2.0),
    }]
}

/// Each edge of `later` generates only walls some edge of `first` does.
fn later_section_walls(model: &Model, history: &History, first: &Shape, later: &Shape) {
    let firsts: Vec<Shape> = explore_unique(model, first, ShapeType::Edge)
        .unwrap()
        .iter()
        .flat_map(|e| history.generated(e).to_vec())
        .collect();
    for edge in explore_unique(model, later, ShapeType::Edge).unwrap() {
        let walls: Vec<Shape> = history
            .generated(&edge)
            .iter()
            .filter(|g| model.kind_of(g).unwrap() == ShapeType::Face)
            .cloned()
            .collect();
        assert!(
            !walls.is_empty(),
            "a later section's edge generates no wall"
        );
        for wall in walls {
            assert!(firsts.iter().any(|f| f.is_same(&wall)));
        }
    }
}

#[test]
fn a_ruled_loft_traces_each_wall_to_both_sections() {
    let mut model = Model::new();
    let bottom = ring_at(&mut model, 1.0, 0.0);
    let top = ring_at(&mut model, 0.5, 2.0);
    let built = ogeom_offset::make_loft(&mut model, &bottom, &top, T).unwrap();
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &bottom,
        Some(&[&top]),
        &frustum_run(),
        1e-6,
        &[
            (
                roles::SWEEP_BOTTOM,
                &bottom,
                Some(Plane::through(Point::ORIGIN, Direction::Z)),
            ),
            (
                roles::SWEEP_TOP,
                &top,
                Some(Plane::through(Point::new(0.0, 0.0, 2.0), Direction::Z)),
            ),
        ],
    );
    later_section_walls(&model, &built.history, &bottom, &top);
    eprintln!(
        "ruled loft: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn a_skinned_loft_traces_each_wall_to_every_section() {
    // Three squares on one frustum: the skin through them is that frustum.
    let mut model = Model::new();
    let sections = [
        ring_at(&mut model, 1.0, 0.0),
        ring_at(&mut model, 0.75, 1.0),
        ring_at(&mut model, 0.5, 2.0),
    ];
    let tolerance = 1e-4;
    let built = ogeom_offset::make_loft_skinned(&mut model, &sections, tolerance, T).unwrap();
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &sections[0],
        Some(&[&sections[1], &sections[2]]),
        &frustum_run(),
        tolerance * 2.0,
        &[
            (
                roles::SWEEP_BOTTOM,
                &sections[0],
                Some(Plane::through(Point::ORIGIN, Direction::Z)),
            ),
            (
                roles::SWEEP_TOP,
                &sections[2],
                Some(Plane::through(Point::new(0.0, 0.0, 2.0), Direction::Z)),
            ),
        ],
    );
    later_section_walls(&model, &built.history, &sections[0], &sections[1]);
    later_section_walls(&model, &built.history, &sections[0], &sections[2]);
    eprintln!(
        "skinned loft: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

/// A square pipe up the z axis and on round a quarter arc of radius two
/// turning toward +x, under the rotation-minimizing frame (each leg built
/// exact: a prism, then a revolution about the arc's axis), and its runs.
#[test]
fn a_pipe_down_a_line_and_an_arc_traces_each_leg_to_its_edge() {
    let mut model = Model::new();
    let profile = xy_square(&mut model);
    let up = 2.0;
    use ogeom_geom::Curve3d as _;
    let joint = ogeom_algo::make_vertex(&mut model, Point::new(0.0, 0.0, up)).shape;
    let foot = ogeom_algo::make_vertex(&mut model, Point::ORIGIN).shape;
    let tip = ogeom_algo::make_vertex(&mut model, Point::new(2.0, 0.0, up + 2.0)).shape;
    let line_edge = {
        let curve: ogeom_geom::Curve =
            ogeom_geom::LineCurve::segment(Point::ORIGIN, Point::new(0.0, 0.0, up), T)
                .unwrap()
                .into();
        let range = curve.domain();
        ogeom_algo::make_edge_between(&mut model, curve, range, &foot, &joint, T)
            .unwrap()
            .shape
    };
    let centre = Point::new(2.0, 0.0, up);
    let frame = ogeom_math::Frame::new(centre, Direction::Y, -Direction::X, T).unwrap();
    let circle = ogeom_math::Circle::new(frame, 2.0, T).unwrap();
    let arc = ogeom_algo::make_edge_between(
        &mut model,
        ogeom_geom::CircleCurve::new(circle).into(),
        (0.0, core::f64::consts::FRAC_PI_2),
        &joint,
        &tip,
        T,
    )
    .unwrap()
    .shape;
    let spine = ogeom_algo::make_wire(&mut model, &[line_edge, arc], T)
        .unwrap()
        .shape;
    let built = ogeom_offset::make_pipe_shell_with(
        &mut model,
        &profile,
        &spine,
        &ogeom_offset::PipeLaw::RotationMinimizing,
        ogeom_offset::PipeCorners::Mitre,
        1e-4,
        T,
    )
    .unwrap();
    let runs = [
        leg(
            Transform::IDENTITY,
            Point::ORIGIN,
            Point::ORIGIN,
            Vector::new(0.0, 0.0, 1.0),
            (0.0, up),
        ),
        turn_run(
            Transform::translation(Vector::new(0.0, 0.0, up)),
            Axis::new(centre, Direction::Y),
            core::f64::consts::FRAC_PI_2,
        ),
    ];
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[&spine]),
        &runs,
        1e-6,
        &[
            (
                roles::SWEEP_BOTTOM,
                &profile,
                Some(Plane::through(Point::ORIGIN, Direction::Z)),
            ),
            (
                roles::SWEEP_TOP,
                &profile,
                Some(Plane::through(Point::new(2.0, 0.0, up + 2.0), Direction::X)),
            ),
        ],
    );
    eprintln!(
        "line and arc pipe: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn a_pipe_with_extended_corners_traces_each_run_on_to_its_edge() {
    // The mitred pipe's spine with the corner extended: each leg runs on
    // past the corner until its section clears the other's far side, so
    // its walls lie on the same two prisms run on.
    let mut model = Model::new();
    let profile = xy_square(&mut model);
    let (up, along) = (3.0, 2.0);
    let corner = Point::new(0.0, 0.0, up);
    let spine = path(
        &mut model,
        &[Point::ORIGIN, corner, Point::new(along, 0.0, up)],
    );
    let built = ogeom_offset::make_pipe_shell_with(
        &mut model,
        &profile,
        &spine,
        &ogeom_offset::PipeLaw::RotationMinimizing,
        ogeom_offset::PipeCorners::Extended,
        1e-4,
        T,
    )
    .unwrap();
    let quarter = Transform::rotation(
        Axis::new(Point::ORIGIN, Direction::Y),
        core::f64::consts::FRAC_PI_2,
    );
    let runs = [
        leg(
            Transform::IDENTITY,
            Point::ORIGIN,
            Point::ORIGIN,
            Vector::new(0.0, 0.0, 1.0),
            (0.0, up + 1.0),
        ),
        leg(
            quarter,
            Point::ORIGIN,
            corner,
            Vector::new(1.0, 0.0, 0.0),
            (-1.0, along),
        ),
    ];
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[&spine]),
        &runs,
        1e-6,
        &[
            (
                roles::SWEEP_BOTTOM,
                &profile,
                Some(Plane::through(Point::ORIGIN, Direction::Z)),
            ),
            (
                roles::SWEEP_TOP,
                &profile,
                Some(Plane::through(Point::new(along, 0.0, up), Direction::X)),
            ),
        ],
    );
    eprintln!(
        "extended pipe: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn a_fixed_frame_pipe_traces_each_wall_to_its_edge() {
    // The section carried by translation alone, up the z axis and then
    // up and along x at forty-five degrees: each wall is its edge's prism
    // down either leg.
    let mut model = Model::new();
    let profile = xy_square(&mut model);
    let corner = Point::new(0.0, 0.0, 2.0);
    let end = Point::new(2.0, 0.0, 4.0);
    let spine = path(&mut model, &[Point::ORIGIN, corner, end]);
    let built = ogeom_offset::make_pipe_shell_with(
        &mut model,
        &profile,
        &spine,
        &ogeom_offset::PipeLaw::Fixed,
        ogeom_offset::PipeCorners::Mitre,
        1e-4,
        T,
    )
    .unwrap();
    let slant = Vector::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let runs = [
        leg(
            Transform::IDENTITY,
            Point::ORIGIN,
            Point::ORIGIN,
            Vector::new(0.0, 0.0, 1.0),
            (0.0, 2.0),
        ),
        leg(
            Transform::IDENTITY,
            Point::ORIGIN,
            corner,
            slant,
            (0.0, corner.distance(end)),
        ),
    ];
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[&spine]),
        &runs,
        1e-6,
        &[(
            roles::SWEEP_BOTTOM,
            &profile,
            Some(Plane::through(Point::ORIGIN, Direction::Z)),
        )],
    );
    eprintln!(
        "fixed pipe: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn a_fixed_frame_pipe_keeps_the_walls_of_each_hole_placement() {
    let mut model = Model::new();
    let x = Direction::X.vector();
    let y = Direction::Y.vector();
    let outer = ogeom_algo::make_polygon(
        &mut model,
        &square_corners(Point::ORIGIN, x, y, 4.0),
        true,
        T,
    )
    .unwrap()
    .shape;
    let hole = ogeom_algo::make_polygon(
        &mut model,
        &square_corners(Point::ORIGIN, y, x, 0.5),
        true,
        T,
    )
    .unwrap()
    .shape;
    let [left, right] = [-2.0, 2.0].map(|dx| model.placed(&hole, Transform::translation(x * dx)));
    let base = Plane::through(Point::ORIGIN, Direction::Z);
    let profile = ogeom_algo::make_face(
        &mut model,
        PlaneSurface::new(base).into(),
        &[outer, left, right],
        T,
    )
    .unwrap()
    .shape;
    ogeom_algo::trimmed_or_fitted_where_bare(&mut model, &profile, T).unwrap();
    let input = ogeom_algo::check(&model, &profile, T).unwrap();
    assert!(input.is_valid(), "{input}");

    let z = Direction::Z.vector();
    let spine = path(&mut model, &[Point::ORIGIN, Point::ORIGIN + z * 5.0]);
    let pipe = ogeom_offset::make_pipe_shell_with(
        &mut model,
        &profile,
        &spine,
        &ogeom_offset::PipeLaw::Fixed,
        ogeom_offset::PipeCorners::Mitre,
        1e-3,
        T,
    )
    .unwrap();
    let diagnosis = ogeom_algo::check(&model, &pipe.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    // An 8 by 8 plate less two unit holes, all planar to roundoff.
    let volume =
        ogeom_algo::volume_properties(&model, &pipe.shape, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    assert!((volume - 62.0 * 5.0).abs() < 1e-10, "{volume}");
    // Each placed edge must generate its own wall at the modelling tolerance.
    check_sweep(
        &model,
        &pipe.shape,
        &pipe.history,
        &profile,
        Some(&[&spine]),
        &[leg(
            Transform::IDENTITY,
            Point::ORIGIN,
            Point::ORIGIN,
            z,
            (0.0, 5.0),
        )],
        T.confusion(),
        &[(roles::SWEEP_BOTTOM, &profile, Some(base))],
    );
}

#[test]
fn a_frenet_pipe_down_a_helix_traces_each_skinned_wall() {
    // A unit square square to a helix of radius ten and pitch five, held
    // in the helix's Frenet frame (its normal pointing at the axis) for
    // one turn: walls skinned to the tolerance.
    use ogeom_geom::Curve3d as _;
    let mut model = Model::new();
    let helix = ogeom_geom::HelixCurve::conical(
        ogeom_math::Frame::WORLD,
        10.0,
        5.0,
        0.0,
        0.0,
        core::f64::consts::TAU,
    )
    .unwrap();
    let range = helix.domain();
    let frame_at = move |t: f64| -> ogeom_math::Frame {
        let at = helix.point_at(t, T).unwrap();
        let tangent = Direction::new(helix.d1_at(t, T).unwrap(), T).unwrap();
        let inward = Direction::new(Vector::new(-at.x, -at.y, 0.0), T).unwrap();
        ogeom_math::Frame::new(at, tangent, inward, T).unwrap()
    };
    let start = frame_at(range.0);
    let corners = square_corners(start.origin(), start.x().vector(), start.y().vector(), 0.5);
    let profile = polygon_face(&mut model, &corners);
    let edge = ogeom_algo::make_edge(&mut model, helix.into(), range, T)
        .unwrap()
        .shape;
    let spine = ogeom_algo::make_wire(&mut model, &[edge], T).unwrap().shape;
    let tolerance = 1e-3;
    let built =
        ogeom_offset::make_pipe_shell(&mut model, &profile, &spine, true, tolerance, T).unwrap();
    let runs = [Run {
        motion: Box::new(move |t, p| {
            (Transform::from_frame(&frame_at(t)) * Transform::to_frame(&start)).apply(p)
        }),
        range,
    }];
    let end = frame_at(range.1);
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[&spine]),
        &runs,
        // The walls hold the skin's tolerance (1e-3) to the closed-form
        // Frenet sweep and the other edges stand about one off.
        1e-3,
        &[
            (
                roles::SWEEP_BOTTOM,
                &profile,
                Some(Plane::through(start.origin(), start.z())),
            ),
            (
                roles::SWEEP_TOP,
                &profile,
                Some(Plane::through(end.origin(), end.z())),
            ),
        ],
    );
    eprintln!(
        "Frenet helix pipe: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn an_open_wire_down_a_cornered_spine_traces_each_sheet_strip() {
    // An open L of two edges swept up the z axis and on along x, mitred:
    // a sheet, each strip two pieces, no caps.
    let mut model = Model::new();
    let profile = path(
        &mut model,
        &[
            Point::new(0.5, -0.5, 0.0),
            Point::new(-0.5, -0.5, 0.0),
            Point::new(-0.5, 0.5, 0.0),
        ],
    );
    let (up, along) = (3.0, 2.0);
    let corner = Point::new(0.0, 0.0, up);
    let spine = path(
        &mut model,
        &[Point::ORIGIN, corner, Point::new(along, 0.0, up)],
    );
    let built = ogeom_offset::make_pipe_shell_with(
        &mut model,
        &profile,
        &spine,
        &ogeom_offset::PipeLaw::RotationMinimizing,
        ogeom_offset::PipeCorners::Mitre,
        1e-4,
        T,
    )
    .unwrap();
    let quarter = Transform::rotation(
        Axis::new(Point::ORIGIN, Direction::Y),
        core::f64::consts::FRAC_PI_2,
    );
    let runs = [
        leg(
            Transform::IDENTITY,
            Point::ORIGIN,
            Point::ORIGIN,
            Vector::new(0.0, 0.0, 1.0),
            (0.0, up + 1.0),
        ),
        leg(
            quarter,
            Point::ORIGIN,
            corner,
            Vector::new(1.0, 0.0, 0.0),
            (-1.0, along),
        ),
    ];
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &profile,
        Some(&[&spine]),
        &runs,
        1e-6,
        &[],
    );
    eprintln!(
        "open wire sheet: recorded strips within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

/// The faces among `generated`.
fn faces_among(model: &Model, generated: &[Shape]) -> Vec<Shape> {
    generated
        .iter()
        .filter(|g| model.kind_of(g).unwrap() == ShapeType::Face)
        .cloned()
        .collect()
}

/// Checks a solid loft of `sections` up the frustum of [`frustum_run`]:
/// walls against the first section's swept surfaces, the later sections'
/// walls among the first's, the caps on the end sections' planes, and
/// each first-section edge generating `runs` walls.
fn check_frustum_loft(
    model: &Model,
    built: &ogeom_algo::Built,
    sections: &[&Shape],
    runs: usize,
) -> Measured {
    let (first, rest) = sections.split_first().unwrap();
    let last = rest.last().unwrap();
    let m = check_sweep(
        model,
        &built.shape,
        &built.history,
        first,
        Some(rest),
        &frustum_run(),
        1e-6,
        &[
            (
                roles::SWEEP_BOTTOM,
                first,
                Some(Plane::through(Point::ORIGIN, Direction::Z)),
            ),
            (
                roles::SWEEP_TOP,
                last,
                Some(Plane::through(Point::new(0.0, 0.0, 2.0), Direction::Z)),
            ),
        ],
    );
    for later in rest {
        later_section_walls(model, &built.history, first, later);
    }
    // Each first-section edge generates its walls, no two edges the same.
    let mut seen: Vec<Shape> = Vec::new();
    for edge in explore_unique(model, first, ShapeType::Edge).unwrap() {
        let walls = faces_among(model, built.history.generated(&edge));
        assert_eq!(walls.len(), runs, "an edge generates {} walls", walls.len());
        for wall in walls {
            assert!(
                !seen.iter().any(|s| s.is_same(&wall)),
                "two edges share a wall"
            );
            seen.push(wall);
        }
    }
    m
}

#[test]
fn a_ruled_solid_loft_traces_each_wall_to_its_edge() {
    let mut model = Model::new();
    let bottom = ring_at(&mut model, 1.0, 0.0);
    let top = ring_at(&mut model, 0.5, 2.0);
    let built =
        ogeom_offset::make_loft_solid(&mut model, &[bottom.clone(), top.clone()], &[], true, T)
            .unwrap();
    let m = check_frustum_loft(&model, &built, &[&bottom, &top], 1);
    eprintln!(
        "ruled solid loft: recorded walls within {:e}, others at least {:e} off",
        m.worst_on, m.least_off
    );
}

#[test]
fn a_solid_loft_through_three_sections_traces_each_run() {
    for ruled in [true, false] {
        let mut model = Model::new();
        let sections = [
            ring_at(&mut model, 1.0, 0.0),
            ring_at(&mut model, 0.75, 1.0),
            ring_at(&mut model, 0.5, 2.0),
        ];
        let built = ogeom_offset::make_loft_solid(&mut model, &sections, &[], ruled, T).unwrap();
        let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
        // Two caps and four walls per run between sections, or one smooth
        // wall per edge.
        let runs = if ruled { 2 } else { 1 };
        assert_eq!(faces.len(), 2 + 4 * runs, "ruled {ruled}");
        let m = check_frustum_loft(
            &model,
            &built,
            &[&sections[0], &sections[1], &sections[2]],
            runs,
        );
        eprintln!(
            "solid loft through three sections (ruled {ruled}): recorded walls within {:e}, \
             others at least {:e} off",
            m.worst_on, m.least_off
        );
    }
}

#[test]
fn a_ruled_solid_loft_from_a_square_to_a_circle_traces_the_split_circle() {
    // The circle is split into four quarter arcs to pair with the square's
    // sides; each side generates the one wall it bounds, and the circle's
    // one edge all four.
    let mut model = Model::new();
    let square = ring_at(&mut model, 1.0, 0.0);
    let frame = ogeom_math::Frame::new(
        Point::new(0.0, 0.0, 2.0),
        Direction::Z,
        Direction::new(Vector::new(1.0, -1.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    let circle = ogeom_math::Circle::new(frame, 0.5, T).unwrap();
    let circle = ogeom_algo::make_edge(
        &mut model,
        ogeom_geom::CircleCurve::new(circle).into(),
        (0.0, 2.0 * core::f64::consts::PI),
        T,
    )
    .unwrap()
    .shape;
    let built =
        ogeom_offset::make_loft_solid(&mut model, &[square.clone(), circle.clone()], &[], true, T)
            .unwrap();
    let mut seen: Vec<Shape> = Vec::new();
    for edge in explore_unique(&model, &square, ShapeType::Edge).unwrap() {
        let walls = faces_among(&model, built.history.generated(&edge));
        assert_eq!(walls.len(), 1);
        // The wall holds the side's middle.
        let (a, b) = ends_of(&model, &edge);
        let middle = a + (b - a) * 0.5;
        let on = ogeom_algo::classify_on_face(
            &model,
            &walls[0],
            middle,
            ogeom_mesh::Deflection::default(),
            T,
        )
        .unwrap();
        assert_ne!(on, ogeom_algo::Containment::Out);
        assert!(!seen.iter().any(|s| s.is_same(&walls[0])));
        seen.push(walls[0].clone());
    }
    // The circle is its section's one edge, so it also generates the end
    // cap as the last section.
    let (top, arcs): (Vec<Shape>, Vec<Shape>) =
        faces_among(&model, built.history.generated(&circle))
            .into_iter()
            .partition(|f| role_of(&model, f).is_some_and(|(r, _)| r == roles::SWEEP_TOP));
    assert_eq!((top.len(), arcs.len()), (1, 4));
    assert!(arcs.iter().all(|w| seen.iter().any(|s| s.is_same(w))));
    // The walls keep the first section's names.
    let square_ids: Vec<_> = explore_unique(&model, &square, ShapeType::Edge)
        .unwrap()
        .iter()
        .filter_map(|e| model.identity_of(e))
        .collect();
    for wall in &seen {
        let (role, named) = role_of(&model, wall).unwrap();
        assert_eq!(role, roles::SWEEP_SIDE);
        assert!(named.len() == 1 && square_ids.contains(&named[0]));
    }
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    let role = |r: Role| {
        faces
            .iter()
            .filter(|f| role_of(&model, f).is_some_and(|(x, _)| x == r))
            .count()
    };
    assert_eq!((role(roles::SWEEP_BOTTOM), role(roles::SWEEP_TOP)), (1, 1));
}

/// A square face of half-width `half` about `centre` in the plane of `u`
/// and `v`.
fn square_face(model: &mut Model, centre: Point, u: Vector, v: Vector, half: f64) -> Shape {
    polygon_face(model, &square_corners(centre, u, v, half))
}

/// Checks a multisection pipe from the square face `first`: six faces,
/// each of the first section's four edges generating one wall of its own
/// that holds the edge's middle, and the caps on `bottom` and `top`,
/// derived from and generated by the first section.
fn check_square_pipe(
    model: &Model,
    built: &ogeom_algo::Built,
    first: &Shape,
    bottom: Plane,
    top: Plane,
) {
    let faces = explore_unique(model, &built.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 6);
    let mut walls: Vec<Shape> = Vec::new();
    for edge in explore_unique(model, first, ShapeType::Edge).unwrap() {
        let mine = faces_in(model, built.history.generated(&edge));
        assert_eq!(mine.len(), 1, "an edge generates {} faces", mine.len());
        let (a, b) = ends_of(model, &edge);
        let on = ogeom_algo::classify_on_face(
            model,
            &mine[0],
            a + (b - a) * 0.5,
            ogeom_mesh::Deflection::default(),
            T,
        )
        .unwrap();
        assert_ne!(on, ogeom_algo::Containment::Out);
        assert!(!walls.iter().any(|w| w.is_same(&mine[0])));
        assert_eq!(role_of(model, &mine[0]).unwrap().0, roles::SWEEP_SIDE);
        walls.push(mine[0].clone());
    }
    let from_first = model.identity_of(first).into_iter().collect::<Vec<_>>();
    for (role, plane) in [(roles::SWEEP_BOTTOM, bottom), (roles::SWEEP_TOP, top)] {
        let caps: Vec<&Shape> = faces
            .iter()
            .filter(|f| role_of(model, f).is_some_and(|(r, _)| r == role))
            .collect();
        assert_eq!(caps.len(), 1, "{} faces carry {role:?}", caps.len());
        assert_eq!(role_of(model, caps[0]).unwrap().1, from_first);
        assert!(
            built
                .history
                .generated(first)
                .iter()
                .any(|g| g.is_same(caps[0]))
        );
        let off = samples(model, caps[0])
            .iter()
            .map(|p| plane.distance_to(*p))
            .fold(0.0, f64::max);
        assert!(off <= 1e-6, "a cap stands {off} off its plane");
    }
    assert!(
        ogeom_algo::check(model, &built.shape, T)
            .unwrap()
            .is_valid()
    );
}

#[test]
fn a_multisection_pipe_traces_each_wall_to_its_edge() {
    // Squares of half-width two at z = 0 and one at z = 20 up the z axis:
    // each point of the first runs straight to its image on the second,
    // the frustum between them.
    let mut model = Model::new();
    let (x, y) = (Vector::new(1.0, 0.0, 0.0), Vector::new(0.0, 1.0, 0.0));
    let a = square_face(&mut model, Point::ORIGIN, x, y, 2.0);
    let b = square_face(&mut model, Point::new(0.0, 0.0, 20.0), x, y, 1.0);
    let spine = path(&mut model, &[Point::ORIGIN, Point::new(0.0, 0.0, 20.0)]);
    let tolerance = 1e-3;
    let built =
        ogeom_offset::make_pipe_sections(&mut model, &[a.clone(), b], &spine, false, tolerance, T)
            .unwrap();
    let bottom = Plane::through(Point::ORIGIN, Direction::Z);
    let top = Plane::through(Point::new(0.0, 0.0, 20.0), Direction::Z);
    check_square_pipe(&model, &built, &a, bottom, top);
    let frustum = [Run {
        motion: Box::new(|s, p| {
            let k = 1.0 - 0.5 * s / 20.0;
            Point::new(p.x * k, p.y * k, s)
        }),
        range: (0.0, 20.0),
    }];
    let m = check_sweep(
        &model,
        &built.shape,
        &built.history,
        &a,
        Some(&[]),
        &frustum,
        tolerance,
        &[
            (roles::SWEEP_BOTTOM, &a, Some(bottom)),
            (roles::SWEEP_TOP, &a, Some(top)),
        ],
    );
    let v = ogeom_algo::volume_properties(
        &model,
        &built.shape,
        ogeom_mesh::Deflection::for_tolerances(T),
        T,
    )
    .unwrap()
    .mass;
    // The frustum of squares of sides four and two, twenty high.
    let want = 20.0 / 3.0 * (16.0 + 8.0 + 4.0);
    assert!((v - want).abs() < want * 1e-4, "{v} against {want}");
    eprintln!(
        "multisection pipe: recorded walls within {:e}, others at least {:e} off; volume {v} \
         against {want}",
        m.worst_on, m.least_off
    );
}

/// Up 15, a quarter turn of radius 5 toward +x, then across to x = 20.
fn rounded_bend(model: &mut Model) -> Shape {
    let up = ogeom_algo::make_polygon(
        model,
        &[Point::ORIGIN, Point::new(0.0, 0.0, 15.0)],
        false,
        T,
    )
    .unwrap()
    .shape;
    let frame =
        ogeom_math::Frame::new(Point::new(5.0, 0.0, 15.0), Direction::Y, -Direction::X, T).unwrap();
    let turn = ogeom_algo::make_edge(
        model,
        ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, 5.0, T).unwrap()).into(),
        (0.0, core::f64::consts::FRAC_PI_2),
        T,
    )
    .unwrap()
    .shape;
    let across = ogeom_algo::make_polygon(
        model,
        &[Point::new(5.0, 0.0, 20.0), Point::new(20.0, 0.0, 20.0)],
        false,
        T,
    )
    .unwrap()
    .shape;
    let mut edges = Vec::new();
    for part in [up, across] {
        edges.extend(explore_unique(model, &part, ShapeType::Edge).unwrap());
    }
    edges.insert(1, turn);
    ogeom_algo::make_wire_welded(model, &edges, 1e-6, T)
        .unwrap()
        .shape
}

#[test]
fn a_multisection_pipe_round_a_bend_traces_each_wall_to_its_edge() {
    // Up, round a quarter turn, then across to x = 20; the second section
    // square to the last leg.
    let mut model = Model::new();
    let a = square_face(
        &mut model,
        Point::ORIGIN,
        Vector::new(1.0, 0.0, 0.0),
        Vector::new(0.0, 1.0, 0.0),
        2.0,
    );
    let b = square_face(
        &mut model,
        Point::new(20.0, 0.0, 20.0),
        Vector::new(0.0, 0.0, 1.0),
        Vector::new(0.0, 1.0, 0.0),
        1.0,
    );
    let spine = rounded_bend(&mut model);
    // Round the turn each wall is a strip fitted through the blended
    // rings, which reaches a few thousandths at best there.
    let tolerance = 1e-2;
    let built =
        ogeom_offset::make_pipe_sections(&mut model, &[a.clone(), b], &spine, false, tolerance, T)
            .unwrap();
    // Each section square to the spine with its centre on it: the volume
    // is the section's area integrated along the spine's length, the side
    // running linearly from four to two.
    let length = 30.0 + 2.5 * core::f64::consts::PI;
    let want = length / 3.0 * (16.0 + 8.0 + 4.0);
    let v = ogeom_algo::volume_properties(
        &model,
        &built.shape,
        ogeom_mesh::Deflection::for_tolerances(T),
        T,
    )
    .unwrap()
    .mass;
    eprintln!("multisection pipe round a bend: volume {v} against {want}");
    // The walls stand within the tolerance of the blend: their area (a
    // mean perimeter of twelve along the length) times that bounds the
    // volume's error.
    let bound = 12.0 * length * tolerance;
    assert!((v - want).abs() < bound, "{v} against {want}");
    check_square_pipe(
        &model,
        &built,
        &a,
        Plane::through(Point::ORIGIN, Direction::Z),
        Plane::through(Point::new(20.0, 0.0, 20.0), Direction::X),
    );
}

#[test]
fn a_multisection_pipe_of_different_edge_counts_names_its_caps() {
    // A square to a circle: one wall round the loop, generated by the
    // first section; the caps still named.
    let mut model = Model::new();
    let a = square_face(
        &mut model,
        Point::ORIGIN,
        Vector::new(1.0, 0.0, 0.0),
        Vector::new(0.0, 1.0, 0.0),
        2.0,
    );
    let frame =
        ogeom_math::Frame::new(Point::new(0.0, 0.0, 20.0), Direction::Z, Direction::X, T).unwrap();
    let circle = ogeom_math::Circle::new(frame, 1.0, T).unwrap();
    let circle = ogeom_algo::make_edge(
        &mut model,
        ogeom_geom::CircleCurve::new(circle).into(),
        (0.0, 2.0 * core::f64::consts::PI),
        T,
    )
    .unwrap()
    .shape;
    let b = ogeom_algo::make_wire(&mut model, &[circle], T)
        .unwrap()
        .shape;
    let spine = path(&mut model, &[Point::ORIGIN, Point::new(0.0, 0.0, 20.0)]);
    let built =
        ogeom_offset::make_pipe_sections(&mut model, &[a.clone(), b], &spine, false, 1e-3, T)
            .unwrap();
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    for role in [roles::SWEEP_BOTTOM, roles::SWEEP_TOP] {
        let caps: Vec<&Shape> = faces
            .iter()
            .filter(|f| role_of(&model, f).is_some_and(|(r, _)| r == role))
            .collect();
        assert_eq!(caps.len(), 1);
        assert!(
            built
                .history
                .generated(&a)
                .iter()
                .any(|g| g.is_same(caps[0]))
        );
    }
    // Every face, the walls among them, generated by the first section.
    for face in &faces {
        assert!(
            built
                .history
                .generated(&a)
                .iter()
                .any(|g| g.is_same(face) || g.is_same(&built.shape))
        );
    }
}

/// The faces among `generated`.
fn faces_in(model: &Model, generated: &[Shape]) -> Vec<Shape> {
    generated
        .iter()
        .filter(|g| model.kind_of(g).unwrap() == ShapeType::Face)
        .cloned()
        .collect()
}

/// The volume of the pipe of [`a_multisection_pipe_mitres_a_sharp_corner_of_its_spine`]
/// from its definition: each leg (the frustum of squares, half-side
/// running from 2 to 1 by the length along the spine, carried on past
/// the corner by the prism of its square there, half-side 1.5) kept on
/// its side of the mitre plane x + z = 20. Each leg's sections are
/// integrated along its own axis; between the breaks where a section's
/// edge meets the plane they are quadratics, which Simpson's rule
/// integrates exactly.
fn mitred_frusta() -> f64 {
    fn simpson(f: impl Fn(f64) -> f64, breaks: &[f64]) -> f64 {
        breaks
            .windows(2)
            .map(|w| {
                let (a, b) = (w[0], w[1]);
                (b - a) / 6.0 * (f(a) + 4.0 * f(f64::midpoint(a, b)) + f(b))
            })
            .sum()
    }
    // Up the first leg, at height z: x from -h to the plane, y across 2h.
    let first = |z: f64| {
        let h = if z <= 20.0 { 2.0 - z / 40.0 } else { 1.5 };
        2.0 * h * (h.min(20.0 - z) + h).max(0.0)
    };
    // Along the second, at x: z from the plane to 20 + h, y across 2h.
    let second = |x: f64| {
        let h = if x >= 0.0 { 1.5 - x / 40.0 } else { 1.5 };
        2.0 * h * (20.0 + h - (20.0 - h).max(20.0 - x)).max(0.0)
    };
    // The breaks: where each leg's inner edge meets the plane, and where
    // its frustum gives way to its prism and the prism leaves the plane.
    simpson(first, &[0.0, 240.0 / 13.0, 20.0, 21.5])
        + simpson(second, &[-1.5, 0.0, 60.0 / 41.0, 20.0])
}

#[test]
fn a_multisection_pipe_mitres_a_sharp_corner_of_its_spine() {
    // Up 20, then across 20 from a sharp corner, a square of half-width
    // two at the start and one at the end, each square to its leg. The
    // side runs from four to two by the length along the spine, three at
    // the corner. Each leg is run past the corner by the prism of that
    // square and trimmed by the plane halving the corner; the volume is
    // the definition's, [`mitred_frusta`].
    let mut model = Model::new();
    let a = square_face(
        &mut model,
        Point::ORIGIN,
        Vector::new(1.0, 0.0, 0.0),
        Vector::new(0.0, 1.0, 0.0),
        2.0,
    );
    let b = square_face(
        &mut model,
        Point::new(20.0, 0.0, 20.0),
        Vector::new(0.0, 0.0, 1.0),
        Vector::new(0.0, 1.0, 0.0),
        1.0,
    );
    let spine = path(
        &mut model,
        &[
            Point::ORIGIN,
            Point::new(0.0, 0.0, 20.0),
            Point::new(20.0, 0.0, 20.0),
        ],
    );
    let tolerance = 1e-3;
    let built =
        ogeom_offset::make_pipe_sections(&mut model, &[a.clone(), b], &spine, false, tolerance, T)
            .unwrap();
    assert!(
        ogeom_algo::check(&model, &built.shape, T)
            .unwrap()
            .is_valid()
    );
    let want = mitred_frusta();
    let v = ogeom_algo::volume_properties(
        &model,
        &built.shape,
        ogeom_mesh::Deflection::for_tolerances(T),
        T,
    )
    .unwrap()
    .mass;
    eprintln!("multisection pipe round a sharp corner: volume {v} against {want}");
    assert!((v - want).abs() < want * 1e-9, "{v} against {want}");
    // Every vertex is on an end section, on a leg's square at the corner
    // (z = 20 up the first, x = 0 along the second, where the frustum meets
    // its prism), or on the mitre plane x + z = 20; there each leg's inner
    // edges meet it where the definition puts them, at x = 20 / 13 up the
    // first leg and x = 60 / 41 along the second.
    let ends = explore_unique(&model, &built.shape, ShapeType::Edge)
        .unwrap()
        .iter()
        .flat_map(|e| {
            let (a, b) = ends_of(&model, e);
            [a, b]
        })
        .collect::<Vec<_>>();
    let mut on_mitre = Vec::new();
    for p in ends {
        let on_square =
            (p.z - 20.0).abs() <= 1e-9 && p.x <= 1e-9 || p.x.abs() <= 1e-9 && p.z >= 20.0 - 1e-9;
        if p.z.abs() <= 1e-9 || (p.x - 20.0).abs() <= 1e-9 || on_square {
            continue;
        }
        let off = (p.x + p.z - 20.0).abs() / 2.0_f64.sqrt();
        assert!(off <= 1e-6, "{p:?} stands {off} off the mitre plane");
        on_mitre.push(p);
    }
    for x in [20.0 / 13.0, 60.0 / 41.0] {
        for y in [-x, x] {
            let p = Point::new(x, y, 20.0 - x);
            assert!(
                on_mitre.iter().any(|q| q.distance(p) <= 1e-6),
                "no vertex at {p:?}: {on_mitre:?}"
            );
        }
    }
    // Each edge of the first section generates its walls on both legs,
    // no two edges the same wall, and every wall is some edge's.
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    let mut walls: Vec<Shape> = Vec::new();
    for edge in explore_unique(&model, &a, ShapeType::Edge).unwrap() {
        let mine = faces_in(&model, built.history.generated(&edge));
        let points: Vec<Point> = mine.iter().flat_map(|w| samples(&model, w)).collect();
        assert!(
            points.iter().any(|p| p.z < 10.0) && points.iter().any(|p| p.x > 10.0),
            "an edge's walls do not run along both legs"
        );
        for wall in mine {
            assert!(
                !walls.iter().any(|w| w.is_same(&wall)),
                "two edges share a wall"
            );
            walls.push(wall);
        }
    }
    let caps = |role: Role| {
        faces
            .iter()
            .filter(|f| role_of(&model, f).is_some_and(|(r, _)| r == role))
            .count()
    };
    assert_eq!((caps(roles::SWEEP_BOTTOM), caps(roles::SWEEP_TOP)), (1, 1));
    // Every other face lies in the mitre plane, where the two legs'
    // sections differ, and is the first section's as a whole.
    let whole = faces_in(&model, built.history.generated(&a));
    let mut across = 0;
    for f in &faces {
        let role = role_of(&model, f);
        let cap = role
            .as_ref()
            .is_some_and(|(r, _)| *r == roles::SWEEP_BOTTOM || *r == roles::SWEEP_TOP);
        if walls.iter().any(|w| w.is_same(f)) || cap {
            continue;
        }
        assert_eq!(
            role,
            Some((roles::SWEEP_MITRE, vec![model.identity_of(&a).unwrap()])),
            "the mitre face is not named from the first section"
        );
        let off = samples(&model, f)
            .iter()
            .map(|p| (p.x + p.z - 20.0).abs())
            .fold(0.0, f64::max);
        assert!(
            off <= 1e-6,
            "a face no edge swept stands {off} off the mitre plane"
        );
        assert!(
            whole.iter().any(|w| w.is_same(f)),
            "the mitre face is not the section's"
        );
        across += 1;
    }
    assert_eq!(walls.len() + 2 + across, faces.len());
    assert!(across <= 1, "{across} faces across the mitre");
    // Every name a node of the result carries has its entry, so a
    // document holding the result can say where each came from.
    for kind in [ShapeType::Face, ShapeType::Edge, ShapeType::Vertex] {
        for s in explore_unique(&model, &built.shape, kind).unwrap() {
            if let Some(id) = model.identity_of(&s) {
                assert!(
                    model.provenance().get(id).is_some(),
                    "a {kind:?} carries entity {} with no entry",
                    id.get()
                );
            }
        }
    }
}

#[test]
fn a_multisection_pipe_refuses_a_spine_that_doubles_back_by_its_corner() {
    // Up 20, then back down nearly the way it came: no mitre joins legs
    // turned so far, and the refusal names the corner.
    let mut model = Model::new();
    let a = square_face(
        &mut model,
        Point::ORIGIN,
        Vector::new(1.0, 0.0, 0.0),
        Vector::new(0.0, 1.0, 0.0),
        1.0,
    );
    let end = Point::new(14.0, 0.0, 2.0);
    let down = (end - Point::new(0.0, 0.0, 20.0)) / (end - Point::new(0.0, 0.0, 20.0)).magnitude();
    let u = Vector::new(0.0, 1.0, 0.0).cross(down);
    let b = square_face(&mut model, end, u, Vector::new(0.0, 1.0, 0.0), 0.5);
    let spine = path(
        &mut model,
        &[Point::ORIGIN, Point::new(0.0, 0.0, 20.0), end],
    );
    let err = ogeom_offset::make_pipe_sections(&mut model, &[a, b], &spine, false, 1e-3, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("corner at") && err.contains("20.0"), "{err}");
}

/// A square of half-width `half` about `centre` in the plane of `u` and
/// `v` (`u` by `v` its normal), less a round hole of radius `r` about the
/// same centre.
fn holed_square(
    model: &mut Model,
    centre: Point,
    u: Direction,
    v: Direction,
    half: f64,
    r: f64,
) -> Shape {
    let n = Direction::new(u.vector().cross(v.vector()), T).unwrap();
    let frame = ogeom_math::Frame::new(centre, n, u, T).unwrap();
    let outer = ogeom_algo::make_polygon(
        model,
        &square_corners(centre, u.vector(), v.vector(), half),
        true,
        T,
    )
    .unwrap()
    .shape;
    let circle = ogeom_math::Circle::new(frame, r, T).unwrap();
    let circle = ogeom_algo::make_edge(
        model,
        ogeom_geom::CircleCurve::new(circle).into(),
        (0.0, core::f64::consts::TAU),
        T,
    )
    .unwrap()
    .shape;
    let hole = ogeom_algo::make_wire(model, &[circle], T).unwrap().shape;
    ogeom_algo::faces_from_planar_wires(model, Plane::new(frame), &[outer, hole], T)
        .unwrap()
        .faces
        .remove(0)
}

/// Checks a multisection pipe from the holed square `first` (see
/// [`holed_square`]): each square edge generates one wall of its own, the
/// circle the one bore face, both carrying `SWEEP_SIDE` derived from their
/// edge; every face is one of these or a cap; one cap on `bottom` carries
/// `SWEEP_BOTTOM` and one on `top` `SWEEP_TOP`, both derived from and
/// generated by `first`; and the volume is `want` within `bound`.
fn check_holed_pipe(
    model: &Model,
    built: &ogeom_algo::Built,
    first: &Shape,
    planes: [Plane; 2],
    want: f64,
    bound: f64,
) {
    let faces = explore_unique(model, &built.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 7);
    let mut walls: Vec<Shape> = Vec::new();
    for edge in explore_unique(model, first, ShapeType::Edge).unwrap() {
        let mine = faces_in(model, built.history.generated(&edge));
        assert_eq!(mine.len(), 1, "an edge generates {} faces", mine.len());
        let (a, b) = ends_of(model, &edge);
        // The middle of a square edge, or for the circle (a closed edge)
        // its start, lies on the wall it sweeps.
        let at = if a.distance(b) > 1e-9 {
            a + (b - a) * 0.5
        } else {
            a
        };
        let on =
            ogeom_algo::classify_on_face(model, &mine[0], at, ogeom_mesh::Deflection::default(), T)
                .unwrap();
        assert_ne!(on, ogeom_algo::Containment::Out);
        assert!(!walls.iter().any(|w| w.is_same(&mine[0])));
        let (role, from) = role_of(model, &mine[0]).unwrap();
        assert_eq!(role, roles::SWEEP_SIDE);
        assert_eq!(
            from,
            model.identity_of(&edge).into_iter().collect::<Vec<_>>()
        );
        walls.push(mine[0].clone());
    }
    assert_eq!(walls.len(), 5);
    let from_first = model.identity_of(first).into_iter().collect::<Vec<_>>();
    let mut caps: Vec<Shape> = Vec::new();
    for (role, plane) in [
        (roles::SWEEP_BOTTOM, planes[0]),
        (roles::SWEEP_TOP, planes[1]),
    ] {
        let named: Vec<&Shape> = faces
            .iter()
            .filter(|f| role_of(model, f).is_some_and(|(r, _)| r == role))
            .collect();
        assert_eq!(named.len(), 1, "{} faces carry {role:?}", named.len());
        assert_eq!(role_of(model, named[0]).unwrap().1, from_first);
        assert!(
            built
                .history
                .generated(first)
                .iter()
                .any(|g| g.is_same(named[0]))
        );
        let off = samples(model, named[0])
            .iter()
            .map(|p| plane.distance_to(*p))
            .fold(0.0, f64::max);
        assert!(off <= 1e-6, "a cap stands {off} off its plane");
        caps.push(named[0].clone());
    }
    for face in &faces {
        assert!(
            walls.iter().chain(&caps).any(|w| w.is_same(face)),
            "a face is neither a wall nor a cap"
        );
    }
    assert!(
        ogeom_algo::check(model, &built.shape, T)
            .unwrap()
            .is_valid()
    );
    let v = ogeom_algo::volume_properties(
        model,
        &built.shape,
        ogeom_mesh::Deflection::for_tolerances(T),
        T,
    )
    .unwrap()
    .mass;
    eprintln!("holed multisection pipe: volume {v} against {want}");
    assert!((v - want).abs() < bound, "{v} against {want}");
}

/// The volume of a pipe whose sections stand square to the spine with
/// their centres on it, over a spine of length `length`: a square of
/// half-width 4 to 3 less a hole of radius 2 to 1, each running linearly
/// with the length. Pappus: the section's area integrated along the
/// spine.
fn holed_frustum_volume(length: f64) -> f64 {
    length / 3.0 * (64.0 + 48.0 + 36.0) - core::f64::consts::PI * length / 3.0 * (4.0 + 2.0 + 1.0)
}

#[test]
fn a_multisection_pipe_of_holed_sections_traces_each_wall_and_bore() {
    let mut model = Model::new();
    let (x, y) = (Direction::X, Direction::Y);
    let a = holed_square(&mut model, Point::ORIGIN, x, y, 4.0, 2.0);
    let b = holed_square(&mut model, Point::new(0.0, 0.0, 20.0), x, y, 3.0, 1.0);
    let spine = path(&mut model, &[Point::ORIGIN, Point::new(0.0, 0.0, 20.0)]);
    let built =
        ogeom_offset::make_pipe_sections(&mut model, &[a.clone(), b], &spine, false, 1e-3, T)
            .unwrap();
    let want = holed_frustum_volume(20.0);
    check_holed_pipe(
        &model,
        &built,
        &a,
        [
            Plane::through(Point::ORIGIN, Direction::Z),
            Plane::through(Point::new(0.0, 0.0, 20.0), Direction::Z),
        ],
        want,
        want * 1e-4,
    );
    // The bore the circle sweeps is the cone of radius 2 - z / 20 about
    // the z axis; each square edge's wall the frustum's plane through it.
    let off = |edge: &Shape, gap: &dyn Fn(Point) -> f64| {
        faces_in(&model, built.history.generated(edge))
            .iter()
            .flat_map(|f| samples(&model, f))
            .map(gap)
            .fold(0.0, f64::max)
    };
    let mut worst = 0.0_f64;
    for edge in explore_unique(&model, &a, ShapeType::Edge).unwrap() {
        let (p, q) = ends_of(&model, &edge);
        let gap: Box<dyn Fn(Point) -> f64> = if p.distance(q) < 1e-9 {
            Box::new(|s: Point| (s.x.hypot(s.y) - (2.0 - s.z / 20.0)).abs())
        } else {
            // The wall through the edge at z = 0 and its image at z = 20,
            // the square's half-width 4 shrunk to 3.
            let m = p + (q - p) * 0.5;
            let n = Vector::new(m.x, m.y, 0.0) / 4.0;
            Box::new(move |s: Point| {
                let half = 4.0 - s.z / 20.0;
                (Vector::new(s.x, s.y, 0.0).dot(n) - half).abs()
            })
        };
        worst = worst.max(off(&edge, &*gap));
    }
    eprintln!("holed multisection pipe: walls within {worst:e} of their swept surfaces");
    assert!(worst < 1e-3, "a wall stands {worst} off its swept surface");
}

#[test]
fn a_multisection_pipe_whose_hole_changes_edge_count_traces_the_one_bore_to_every_edge() {
    // A square hole of half-width 1 at z = 0 to a round one of radius 1
    // at z = 20: the bore is one face round the loop.
    let mut model = Model::new();
    let (x, y) = (Vector::new(1.0, 0.0, 0.0), Vector::new(0.0, 1.0, 0.0));
    let plane = Plane::through(Point::ORIGIN, Direction::Z);
    let outer = ogeom_algo::make_polygon(
        &mut model,
        &square_corners(Point::ORIGIN, x, y, 4.0),
        true,
        T,
    )
    .unwrap()
    .shape;
    let hole = ogeom_algo::make_polygon(
        &mut model,
        &square_corners(Point::ORIGIN, x, y, 1.0),
        true,
        T,
    )
    .unwrap()
    .shape;
    let a = ogeom_algo::faces_from_planar_wires(&mut model, plane, &[outer, hole.clone()], T)
        .unwrap()
        .faces
        .remove(0);
    let b = holed_square(
        &mut model,
        Point::new(0.0, 0.0, 20.0),
        Direction::X,
        Direction::Y,
        3.0,
        1.0,
    );
    let spine = path(&mut model, &[Point::ORIGIN, Point::new(0.0, 0.0, 20.0)]);
    let built =
        ogeom_offset::make_pipe_sections(&mut model, &[a.clone(), b], &spine, false, 1e-3, T)
            .unwrap();
    // The hole as the face holds it: its edges are the first section's.
    let hole = model.ordered_children_of(&a).unwrap()[1].clone();
    let mut bores: Vec<Shape> = Vec::new();
    for edge in explore_unique(&model, &hole, ShapeType::Edge).unwrap() {
        let mine = faces_in(&model, built.history.generated(&edge));
        assert_eq!(mine.len(), 1, "a hole edge generates {} faces", mine.len());
        if let Some(first) = bores.first() {
            assert!(
                first.is_same(&mine[0]),
                "the hole's edges generate different faces"
            );
        }
        bores.push(mine[0].clone());
    }
    // The outer walls are still one per edge, and the caps named.
    let outer = model.ordered_children_of(&a).unwrap()[0].clone();
    for edge in explore_unique(&model, &outer, ShapeType::Edge).unwrap() {
        let mine = faces_in(&model, built.history.generated(&edge));
        assert_eq!(mine.len(), 1);
        assert!(!mine[0].is_same(&bores[0]));
    }
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    for role in [roles::SWEEP_BOTTOM, roles::SWEEP_TOP] {
        let n = faces
            .iter()
            .filter(|f| role_of(&model, f).is_some_and(|(r, _)| r == role))
            .count();
        assert_eq!(n, 1, "{n} faces carry {role:?}");
    }
}

#[test]
fn a_multisection_pipe_of_holed_sections_round_a_quarter_turn_names_its_end_cap() {
    // A quarter circle of radius 10 from the origin up z to (10, 0, 10)
    // heading +x; the end section square to it there.
    let mut model = Model::new();
    let a = holed_square(
        &mut model,
        Point::ORIGIN,
        Direction::X,
        Direction::Y,
        4.0,
        2.0,
    );
    let end = Point::new(10.0, 0.0, 10.0);
    let b = holed_square(&mut model, end, Direction::Y, Direction::Z, 3.0, 1.0);
    let frame =
        ogeom_math::Frame::new(Point::new(10.0, 0.0, 0.0), Direction::Y, -Direction::X, T).unwrap();
    let arc = ogeom_algo::make_edge(
        &mut model,
        ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, 10.0, T).unwrap()).into(),
        (0.0, core::f64::consts::FRAC_PI_2),
        T,
    )
    .unwrap()
    .shape;
    let spine = ogeom_algo::make_wire(&mut model, &[arc], T).unwrap().shape;
    let tolerance = 1e-2;
    let built =
        ogeom_offset::make_pipe_sections(&mut model, &[a.clone(), b], &spine, false, tolerance, T)
            .unwrap();
    let length = 5.0 * core::f64::consts::PI;
    // The walls stand within the tolerance of the blend: their area (a
    // mean perimeter of 28 + 3π along the length) times that bounds the
    // volume's error.
    let bound = (28.0 + 3.0 * core::f64::consts::PI) * length * tolerance;
    check_holed_pipe(
        &model,
        &built,
        &a,
        [
            Plane::through(Point::ORIGIN, Direction::Z),
            Plane::through(end, Direction::X),
        ],
        holed_frustum_volume(length),
        bound,
    );
}

/// A spine of a straight leg of 10 and a quarter circle of radius 10,
/// tangent where they meet: up the z axis then round to (10, 0, 20), or
/// (`arc_first`) round from the origin to (10, 0, 10) then on along x to
/// (20, 0, 10). With `tail`, a further straight leg of 10 along x after
/// the first form's arc. The spine and where it ends.
fn line_and_arc(model: &mut Model, arc_first: bool, tail: bool) -> (Shape, Point) {
    let (a, b, c, centre) = if arc_first {
        (
            Point::ORIGIN,
            Point::new(10.0, 0.0, 10.0),
            Point::new(20.0, 0.0, 10.0),
            Point::new(10.0, 0.0, 0.0),
        )
    } else {
        (
            Point::ORIGIN,
            Point::new(0.0, 0.0, 10.0),
            Point::new(10.0, 0.0, 20.0),
            Point::new(10.0, 0.0, 10.0),
        )
    };
    let frame = ogeom_math::Frame::new(centre, Direction::Y, -Direction::X, T).unwrap();
    let arc = ogeom_algo::make_edge(
        model,
        ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, 10.0, T).unwrap()).into(),
        (0.0, core::f64::consts::FRAC_PI_2),
        T,
    )
    .unwrap()
    .shape;
    let line = if arc_first {
        path(model, &[b, c])
    } else {
        path(model, &[a, b])
    };
    let mut edges = explore_unique(model, &line, ShapeType::Edge).unwrap();
    if arc_first {
        edges.insert(0, arc);
    } else {
        edges.push(arc);
    }
    let mut end = c;
    if tail && !arc_first {
        end = Point::new(20.0, 0.0, 20.0);
        let on = path(model, &[c, end]);
        edges.extend(explore_unique(model, &on, ShapeType::Edge).unwrap());
    }
    let spine = ogeom_algo::make_wire_welded(model, &edges, 1e-6, T)
        .unwrap()
        .shape;
    (spine, end)
}

#[test]
fn a_multisection_pipe_tapering_through_a_curvature_jump_keeps_a_wall_per_edge() {
    // A square of half-width 2 at the start, square to the spine, to one
    // of half-width `end` at the end, down a line into a tangent arc and
    // down an arc into a tangent line.
    // Down a line, a tangent arc and a tangent line as well.
    for (arc_first, tail) in [(false, false), (true, false), (false, true)] {
        let length = if tail { 20.0 } else { 10.0 } + 5.0 * core::f64::consts::PI;
        for end in [1.0, 2.0] {
            let mut model = Model::new();
            let (spine, at) = line_and_arc(&mut model, arc_first, tail);
            let a = square_face(
                &mut model,
                Point::ORIGIN,
                Vector::new(1.0, 0.0, 0.0),
                Vector::new(0.0, 1.0, 0.0),
                2.0,
            );
            let b = square_face(
                &mut model,
                at,
                Vector::new(0.0, 1.0, 0.0),
                Vector::new(0.0, 0.0, 1.0),
                end,
            );
            let tolerance = 1e-3;
            let built = ogeom_offset::make_pipe_sections(
                &mut model,
                &[a.clone(), b],
                &spine,
                false,
                tolerance,
                T,
            )
            .unwrap_or_else(|e| panic!("arc first {arc_first}, tail {tail}, end {end}: {e}"));
            check_square_pipe(
                &model,
                &built,
                &a,
                Plane::through(Point::ORIGIN, Direction::Z),
                Plane::through(at, Direction::X),
            );
            // Pappus: the sections stand square to the spine, centred on
            // it, their side running linearly with the length.
            let (s0, s1) = (4.0, 2.0 * end);
            let want = length / 3.0 * (s0 * s0 + s0 * s1 + s1 * s1);
            let v = ogeom_algo::volume_properties(
                &model,
                &built.shape,
                ogeom_mesh::Deflection::for_tolerances(T),
                T,
            )
            .unwrap()
            .mass;
            let bound = 4.0 * (s0 + s1) / 2.0 * length * tolerance;
            eprintln!(
                "arc first {arc_first}, tail {tail}, end {end}: volume {v} against {want} (bound {bound})"
            );
            assert!((v - want).abs() < bound, "{v} against {want}");
        }
    }
}

/// The identities `shapes` name, as a provenance lists its inputs.
fn ids(model: &Model, shapes: &[&Shape]) -> Vec<ogeom_core::EntityId> {
    shapes.iter().filter_map(|s| model.identity_of(s)).collect()
}

/// The edges among `generated`.
fn edges_in(model: &Model, generated: &[Shape]) -> Vec<Shape> {
    generated
        .iter()
        .filter(|g| model.kind_of(g).unwrap() == ShapeType::Edge)
        .cloned()
        .collect()
}

/// Where `vertex` stands.
fn point_of(model: &Model, vertex: &Shape) -> Point {
    let raw = model
        .node(vertex)
        .unwrap()
        .data()
        .as_vertex()
        .unwrap()
        .point;
    vertex.transform(model.datums()).unwrap().apply(raw)
}

/// The point halfway along `edge`'s range.
fn edge_middle(model: &Model, edge: &Shape) -> Point {
    use ogeom_geom::Curve3d as _;
    let (curve, range) = ogeom_algo::placed_edge_curve(model, edge, T)
        .unwrap()
        .unwrap();
    curve.point_at(f64::midpoint(range.0, range.1), T).unwrap()
}

/// The distance from `p` to the circle of `radius` about `centre` in the
/// plane square to `axis`.
fn to_circle(p: Point, centre: Point, axis: Vector, radius: f64) -> f64 {
    let q = p - centre;
    let h = q.dot(axis);
    let rho = (q - axis * h).magnitude();
    (rho - radius).hypot(h)
}

/// A spine up the z axis for 4, then round a quarter arc of radius 3
/// about (3, 0, 4) to (3, 0, 7), tangent where the two meet: the wire, its
/// line and arc, and its foot, joint and tip.
fn line_then_arc(model: &mut Model) -> (Shape, [Shape; 2], [Shape; 3]) {
    let foot = ogeom_algo::make_vertex(model, Point::ORIGIN).shape;
    let joint = ogeom_algo::make_vertex(model, Point::new(0.0, 0.0, 4.0)).shape;
    let tip = ogeom_algo::make_vertex(model, Point::new(3.0, 0.0, 7.0)).shape;
    let line = {
        use ogeom_geom::Curve3d as _;
        let curve: ogeom_geom::Curve =
            ogeom_geom::LineCurve::segment(Point::ORIGIN, Point::new(0.0, 0.0, 4.0), T)
                .unwrap()
                .into();
        let range = curve.domain();
        ogeom_algo::make_edge_between(model, curve, range, &foot, &joint, T)
            .unwrap()
            .shape
    };
    let frame =
        ogeom_math::Frame::new(Point::new(3.0, 0.0, 4.0), Direction::Y, -Direction::X, T).unwrap();
    let arc = ogeom_algo::make_edge_between(
        model,
        ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, 3.0, T).unwrap()).into(),
        (0.0, core::f64::consts::FRAC_PI_2),
        &joint,
        &tip,
        T,
    )
    .unwrap()
    .shape;
    let spine = ogeom_algo::make_wire(model, &[line.clone(), arc.clone()], T)
        .unwrap()
        .shape;
    (spine, [line, arc], [foot, joint, tip])
}

#[test]
fn a_pipe_of_a_radius_traces_each_wall_to_its_spine_edge() {
    let mut model = Model::new();
    let (spine, [line, arc], [foot, joint, tip]) = line_then_arc(&mut model);
    let r = 0.5;
    let built = ogeom_offset::make_pipe(&mut model, &spine, r, T).unwrap();
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    let line_walls = faces_in(&model, built.history.generated(&line));
    let arc_walls = faces_in(&model, built.history.generated(&arc));
    // One cylinder about the line and one torus about the arc.
    assert_eq!(
        line_walls.len(),
        1,
        "the line generates {}",
        line_walls.len()
    );
    assert_eq!(arc_walls.len(), 1, "the arc generates {}", arc_walls.len());
    assert!(!line_walls[0].is_same(&arc_walls[0]));
    let on_cylinder = |p: Point| to_segment(p, Point::ORIGIN, Point::new(0.0, 0.0, 4.0)) - r;
    let on_torus = |p: Point| to_circle(p, Point::new(3.0, 0.0, 4.0), Vector::Y, 3.0) - r;
    let worst = |walls: &[Shape], gap: &dyn Fn(Point) -> f64| {
        walls
            .iter()
            .flat_map(|w| samples(&model, w))
            .map(|p| gap(p).abs())
            .fold(0.0, f64::max)
    };
    let (off_line, off_arc) = (
        worst(&line_walls, &on_cylinder),
        worst(&arc_walls, &on_torus),
    );
    eprintln!("pipe of a radius: walls within {off_line:e} and {off_arc:e} of their surfaces");
    assert!(off_line < 1e-6 && off_arc < 1e-6);
    for (walls, edge) in [(&line_walls, &line), (&arc_walls, &arc)] {
        let (role, from) = role_of(&model, &walls[0]).unwrap();
        assert_eq!(role, roles::SWEEP_SIDE);
        assert_eq!(from, ids(&model, &[edge]));
        // The seams along the wall: paths at the radius, named by the edge.
        let seams = edges_in(&model, built.history.generated(edge));
        assert!(!seams.is_empty(), "a spine edge generates no seam");
        for seam in &seams {
            let (role, from) = role_of(&model, seam).unwrap();
            assert_eq!(role, roles::SWEEP_RAIL);
            assert_eq!(from, ids(&model, &[edge]));
            let p = edge_middle(&model, seam);
            let gap = if edge.is_same(&line) {
                on_cylinder(p)
            } else {
                on_torus(p)
            };
            assert!(gap.abs() < 1e-6, "a seam stands {gap} off its wall");
        }
    }
    // The caps: square to the spine at its ends, named after the spine,
    // each generated by the vertex it stands at.
    let spine_id = ids(&model, &[&spine]);
    let mut caps = Vec::new();
    for (role, vertex, plane) in [
        (
            roles::SWEEP_BOTTOM,
            &foot,
            Plane::through(Point::ORIGIN, Direction::Z),
        ),
        (
            roles::SWEEP_TOP,
            &tip,
            Plane::through(Point::new(3.0, 0.0, 7.0), Direction::X),
        ),
    ] {
        let named: Vec<&Shape> = faces
            .iter()
            .filter(|f| role_of(&model, f).is_some_and(|(r, _)| r == role))
            .collect();
        assert_eq!(named.len(), 1, "{} faces carry {role:?}", named.len());
        assert_eq!(role_of(&model, named[0]).unwrap().1, spine_id);
        assert_eq!(
            faces_in(&model, built.history.generated(vertex)),
            vec![named[0].clone()]
        );
        let off = samples(&model, named[0])
            .iter()
            .map(|p| plane.distance_to(*p))
            .fold(0.0, f64::max);
        assert!(off < 1e-9, "a cap stands {off} off its plane");
        caps.push(named[0].clone());
    }
    assert_eq!(faces.len(), 4);
    // The joint: the circle the two walls meet on, in the plane z = 4.
    let joints = edges_in(&model, built.history.generated(&joint));
    assert!(!joints.is_empty(), "the joint vertex generates no edge");
    for edge in &joints {
        let p = edge_middle(&model, edge);
        assert!((p.z - 4.0).abs() < 1e-9 && (p.x.hypot(p.y) - r).abs() < 1e-9);
    }
    // Control: no spine edge generates every face any longer.
    for edge in [&line, &arc] {
        let mine = faces_in(&model, built.history.generated(edge));
        assert!(mine.len() < faces.len());
        assert!(caps.iter().all(|c| !mine.iter().any(|m| m.is_same(c))));
    }
}

#[test]
fn separated_pipe_legs_on_the_same_cylinder_keep_their_own_walls() {
    // The detour leaves the z axis at 4 and rejoins it at 8. The two
    // cylinders have identical axes and radii but disjoint axial extents.
    let mut model = Model::new();
    let spine = path(
        &mut model,
        &[
            Point::ORIGIN,
            Point::new(0.0, 0.0, 4.0),
            Point::new(4.0, 0.0, 4.0),
            Point::new(4.0, 0.0, 8.0),
            Point::new(0.0, 0.0, 8.0),
            Point::new(0.0, 0.0, 12.0),
        ],
    );
    let legs = model.ordered_children_of(&spine).unwrap();
    let r = 0.5;
    let built = ogeom_offset::make_pipe(&mut model, &spine, r, T).unwrap();
    for (edge, lo, hi) in [(&legs[0], 0.0, 4.0 + r), (&legs[4], 8.0 - r, 12.0)] {
        let walls = faces_in(&model, built.history.generated(edge));
        assert!(!walls.is_empty());
        for wall in walls {
            assert_eq!(role_of(&model, &wall).unwrap().1, ids(&model, &[edge]));
            // A right-angle mitre extends one radius beyond the corner.
            let eps = T.confusion();
            for p in samples(&model, &wall) {
                assert!((p.x.hypot(p.y) - r).abs() <= eps);
                assert!((lo - eps..=hi + eps).contains(&p.z));
            }
        }
    }
}

#[test]
fn a_skinned_pipe_of_a_radius_traces_its_walls_to_its_spine() {
    // One cubic: every wall is the spine's, at the radius from it.
    use ogeom_geom::Curve3d as _;
    let mut model = Model::new();
    let curve = ogeom_geom::Curve::BSpline(
        ogeom_geom::BSplineCurve::new(
            ogeom_math::KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap(),
            vec![
                Point::ORIGIN,
                Point::new(0.0, 0.0, 4.0),
                Point::new(4.0, 0.0, 4.0),
                Point::new(4.0, 0.0, 8.0),
            ],
            T,
        )
        .unwrap(),
    );
    let range = curve.domain();
    let spine = ogeom_algo::make_edge(&mut model, curve.clone(), range, T)
        .unwrap()
        .shape;
    let (r, tolerance) = (0.3, 1e-3);
    let built = ogeom_offset::make_pipe_skinned(&mut model, &spine, r, tolerance, T).unwrap();
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    let walls = faces_in(&model, built.history.generated(&spine));
    let caps: Vec<&Shape> = faces
        .iter()
        .filter(|f| {
            role_of(&model, f)
                .is_some_and(|(r, _)| r == roles::SWEEP_BOTTOM || r == roles::SWEEP_TOP)
        })
        .collect();
    assert_eq!(caps.len(), 2);
    let sides: Vec<&Shape> = faces
        .iter()
        .filter(|f| !caps.iter().any(|c| c.is_same(f)))
        .collect();
    assert!(!sides.is_empty());
    let mut worst = 0.0_f64;
    for side in &sides {
        assert!(
            walls.iter().any(|w| w.is_same(side)),
            "a wall is not the spine's"
        );
        let (role, from) = role_of(&model, side).unwrap();
        assert_eq!(role, roles::SWEEP_SIDE);
        assert_eq!(from, ids(&model, &[&spine]));
        for p in samples(&model, side) {
            let d = ogeom_algo::project_on_curve(&curve, p, 32, T)
                .unwrap()
                .distance;
            worst = worst.max((d - r).abs());
        }
    }
    eprintln!("skinned pipe of a radius: walls within {worst:e} of the tube");
    assert!(worst < tolerance * 2.0);
    // The end vertices generate their caps, and the spine's own edge no
    // cap.
    let (a, b) = ogeom_algo::edge_vertices(&model, &spine).unwrap().unwrap();
    for (vertex, role) in [(&a, roles::SWEEP_BOTTOM), (&b, roles::SWEEP_TOP)] {
        let mine = faces_in(&model, built.history.generated(vertex));
        assert_eq!(mine.len(), 1);
        assert_eq!(role_of(&model, &mine[0]).unwrap().0, role);
        assert!(!walls.iter().any(|w| w.is_same(&mine[0])));
    }
}

#[test]
fn a_two_rail_sweep_traces_each_wall_path_and_side_to_its_input() {
    // The rails given either way round: each names the side its own end
    // of the profile swept.
    two_rail_sweep_traced(false);
    two_rail_sweep_traced(true);
}

fn two_rail_sweep_traced(swapped: bool) {
    // Four edges from (0, 0, 0) to (2, 0, 0) in the plane z = 0, between
    // rails running apart from the apex (1, 0, -10): each placed profile is
    // the first scaled about the apex, so each edge sweeps the plane
    // through the apex and itself, and each vertex the line through the
    // apex and itself.
    let mut model = Model::new();
    let corners = [
        Point::ORIGIN,
        Point::new(0.0, 1.0, 0.0),
        Point::new(1.0, 2.0, 0.0),
        Point::new(2.0, 1.0, 0.0),
        Point::new(2.0, 0.0, 0.0),
    ];
    let profile = path(&mut model, &corners);
    let rail_a = path(&mut model, &[Point::ORIGIN, Point::new(-1.0, 0.0, 10.0)]);
    let rail_b = path(
        &mut model,
        &[Point::new(2.0, 0.0, 0.0), Point::new(3.0, 0.0, 10.0)],
    );
    let (first, second) = if swapped {
        (&rail_b, &rail_a)
    } else {
        (&rail_a, &rail_b)
    };
    let built = ogeom_offset::make_sweep_two_rails(&mut model, &profile, first, second, T).unwrap();
    let apex = Point::new(1.0, 0.0, -10.0);
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 4);
    let mut walls: Vec<Shape> = Vec::new();
    for edge in explore_unique(&model, &profile, ShapeType::Edge).unwrap() {
        let mine = faces_in(&model, built.history.generated(&edge));
        assert_eq!(mine.len(), 1, "an edge generates {} faces", mine.len());
        let (role, from) = role_of(&model, &mine[0]).unwrap();
        assert_eq!(role, roles::SWEEP_SIDE);
        assert_eq!(from, ids(&model, &[&edge]));
        let (a, b) = ends_of(&model, &edge);
        let n = (a - apex).cross(b - apex);
        let n = n / n.magnitude();
        let off = samples(&model, &mine[0])
            .iter()
            .map(|p| (*p - apex).dot(n).abs())
            .fold(0.0, f64::max);
        assert!(off < 1e-6, "a wall stands {off} off its edge's plane");
        assert!(!walls.iter().any(|w| w.is_same(&mine[0])));
        walls.push(mine[0].clone());
    }
    // Each vertex's path runs on the line through the apex and itself.
    for vertex in explore_unique(&model, &profile, ShapeType::Vertex).unwrap() {
        let at = point_of(&model, &vertex);
        let paths = edges_in(&model, built.history.generated(&vertex));
        assert!(!paths.is_empty(), "a profile vertex generates no path");
        for edge in &paths {
            let (role, from) = role_of(&model, edge).unwrap();
            assert_eq!(role, roles::SWEEP_RAIL);
            assert_eq!(from, ids(&model, &[&vertex]));
            let p = edge_middle(&model, edge);
            let d = (at - apex).cross(p - apex).magnitude() / (at - apex).magnitude();
            assert!(d < 1e-6, "a path stands {d} off its line");
        }
        // The end vertices' paths are the rails' side edges.
        for (rail, end) in [(&rail_a, corners[0]), (&rail_b, corners[4])] {
            let sides = edges_in(&model, built.history.generated(rail));
            if at.distance(end) < 1e-9 {
                assert_eq!(sides.len(), paths.len());
                assert!(paths.iter().all(|p| sides.iter().any(|s| s.is_same(p))));
            }
        }
    }
    // Control: no profile edge generates every face, and no rail a face.
    for edge in explore_unique(&model, &profile, ShapeType::Edge).unwrap() {
        assert!(faces_in(&model, built.history.generated(&edge)).len() < faces.len());
    }
    for rail in [&rail_a, &rail_b] {
        assert!(faces_in(&model, built.history.generated(rail)).is_empty());
    }
}

#[test]
fn coplanar_two_rail_strips_are_walls_not_caps() {
    let mut model = Model::new();
    let corners = [
        Point::ORIGIN,
        Point::new(1.0, 1.0, 0.0),
        Point::new(2.0, 0.0, 0.0),
    ];
    let delta = Vector::Y * 5.0;
    let profile = path(&mut model, &corners);
    let left = path(&mut model, &[corners[0], corners[0] + delta]);
    let right = path(&mut model, &[corners[2], corners[2] + delta]);
    let built = ogeom_offset::make_sweep_two_rails(&mut model, &profile, &left, &right, T).unwrap();
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 2);
    // Each strip spans one unit in x and keeps that interval through
    // the translation. Allow the sheet builder's fitting tolerance.
    let eps = 10.0 * T.confusion();
    let edges = model.ordered_children_of(&profile).unwrap();
    for (edge, lo) in edges.iter().zip([0.0, 1.0]) {
        let walls = faces_in(&model, built.history.generated(edge));
        assert_eq!(walls.len(), 1);
        assert!(faces.iter().any(|f| f.is_same(&walls[0])));
        assert_eq!(
            role_of(&model, &walls[0]),
            Some((roles::SWEEP_SIDE, ids(&model, &[edge])))
        );
        for p in samples(&model, &walls[0]) {
            assert!(p.z.abs() <= eps && (lo - eps..=lo + 1.0 + eps).contains(&p.x));
        }
    }
    for (rail, at) in [(&left, corners[0]), (&right, corners[2])] {
        let sides = edges_in(&model, built.history.generated(rail));
        assert_eq!(sides.len(), 1);
        let vertex = explore_unique(&model, &profile, ShapeType::Vertex)
            .unwrap()
            .into_iter()
            .find(|v| point_of(&model, v).distance(at) <= eps)
            .unwrap();
        assert_eq!(
            role_of(&model, &sides[0]),
            Some((roles::SWEEP_RAIL, ids(&model, &[&vertex])))
        );
        assert!(
            built
                .history
                .generated(&vertex)
                .iter()
                .any(|e| e.is_same(&sides[0]))
        );
        let (a, b) = ends_of(&model, &sides[0]);
        let (low, high) = if a.y < b.y { (a, b) } else { (b, a) };
        assert!(low.distance(at) <= eps && high.distance(at + delta) <= eps);
    }
}

#[test]
fn a_pipe_of_two_semicircles_names_each_joint_at_its_own_vertex() {
    use core::f64::consts::{PI, TAU};
    let mut model = Model::new();
    let a = ogeom_algo::make_vertex(&mut model, Point::new(3.0, 0.0, 0.0)).shape;
    let b = ogeom_algo::make_vertex(&mut model, Point::new(-3.0, 0.0, 0.0)).shape;
    let frame = ogeom_math::Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap();
    let circle = ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, 3.0, T).unwrap());
    let top = ogeom_algo::make_edge_between(&mut model, circle.into(), (0.0, PI), &a, &b, T)
        .unwrap()
        .shape;
    let bottom = ogeom_algo::make_edge_between(&mut model, circle.into(), (PI, TAU), &b, &a, T)
        .unwrap()
        .shape;
    let spine = ogeom_algo::make_wire(&mut model, &[top, bottom], T)
        .unwrap()
        .shape;
    let r = 0.5;
    let built = ogeom_offset::make_pipe(&mut model, &spine, r, T).unwrap();
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 2);
    let other = explore_unique(&model, &faces[1], ShapeType::Edge).unwrap();
    let shared: Vec<_> = explore_unique(&model, &faces[0], ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| other.iter().any(|f| f.is_same(e)))
        .collect();
    for (vertex, opposite, x) in [(&a, &b, 3.0), (&b, &a, -3.0)] {
        let mine = edges_in(&model, built.history.generated(vertex));
        assert!(!mine.is_empty(), "no joint at x = {x}");
        for edge in mine {
            assert!(shared.iter().any(|e| e.is_same(&edge)));
            assert!(
                !built
                    .history
                    .generated(opposite)
                    .iter()
                    .any(|e| e.is_same(&edge))
            );
            // Both rings lie in y = 0. Their analytic meridians differ
            // by the sign of the centre, well beyond model confusion.
            let p = edge_middle(&model, &edge);
            assert!(p.y.abs() <= T.confusion());
            assert!(((p.x - x).hypot(p.z) - r).abs() <= T.confusion());
        }
    }
    for edge in shared {
        assert!(
            [&a, &b]
                .iter()
                .any(|v| built.history.generated(v).iter().any(|e| e.is_same(&edge)))
        );
    }
}

#[test]
fn a_multisection_pipe_traces_each_tunnel_wall_and_path_to_its_hole() {
    // A square of half-width 4 to 3 less a square hole of half-width 2 to
    // 1, up the z axis from 0 to 20: each tunnel wall is the plane through
    // its hole edge and that edge's image.
    let mut model = Model::new();
    let (x, y) = (Vector::new(1.0, 0.0, 0.0), Vector::new(0.0, 1.0, 0.0));
    let section = |model: &mut Model, z: f64, outer: f64, inner: f64| -> Shape {
        let centre = Point::new(0.0, 0.0, z);
        let rings: Vec<Shape> = [outer, inner]
            .iter()
            .map(|&half| {
                ogeom_algo::make_polygon(model, &square_corners(centre, x, y, half), true, T)
                    .unwrap()
                    .shape
            })
            .collect();
        ogeom_algo::faces_from_planar_wires(model, Plane::through(centre, Direction::Z), &rings, T)
            .unwrap()
            .faces
            .remove(0)
    };
    let a = section(&mut model, 0.0, 4.0, 2.0);
    let b = section(&mut model, 20.0, 3.0, 1.0);
    let spine = path(&mut model, &[Point::ORIGIN, Point::new(0.0, 0.0, 20.0)]);
    let built =
        ogeom_offset::make_pipe_sections(&mut model, &[a.clone(), b], &spine, false, 1e-3, T)
            .unwrap();
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 10);
    let hole = model.ordered_children_of(&a).unwrap()[1].clone();
    let outer = model.ordered_children_of(&a).unwrap()[0].clone();
    let outer_walls: Vec<Shape> = explore_unique(&model, &outer, ShapeType::Edge)
        .unwrap()
        .iter()
        .flat_map(|e| faces_in(&model, built.history.generated(e)))
        .collect();
    let mut tunnel: Vec<Shape> = Vec::new();
    for edge in explore_unique(&model, &hole, ShapeType::Edge).unwrap() {
        let mine = faces_in(&model, built.history.generated(&edge));
        assert_eq!(mine.len(), 1, "a hole edge generates {} faces", mine.len());
        let (role, from) = role_of(&model, &mine[0]).unwrap();
        assert_eq!(role, roles::SWEEP_SIDE);
        assert_eq!(from, ids(&model, &[&edge]));
        // The wall through the edge, its half-width 2 shrinking to 1.
        let (p, q) = ends_of(&model, &edge);
        let m = p + (q - p) * 0.5;
        let n = Vector::new(m.x, m.y, 0.0) / 2.0;
        let off = samples(&model, &mine[0])
            .iter()
            .map(|s| (Vector::new(s.x, s.y, 0.0).dot(n) - (2.0 - s.z / 20.0)).abs())
            .fold(0.0, f64::max);
        assert!(off < 1e-3, "a tunnel wall stands {off} off its plane");
        assert!(!tunnel.iter().any(|t| t.is_same(&mine[0])));
        assert!(!outer_walls.iter().any(|w| w.is_same(&mine[0])));
        // Its images on the two caps.
        let images = edges_in(&model, built.history.generated(&edge));
        for z in [0.0, 20.0] {
            assert!(
                images
                    .iter()
                    .any(|i| (edge_middle(&model, i).z - z).abs() < 1e-6),
                "a hole edge has no image at z = {z}"
            );
        }
        tunnel.push(mine[0].clone());
    }
    assert_eq!(tunnel.len(), 4);
    // Each hole corner's path: the line from (±2, ±2, 0) to (±1, ±1, 20).
    for vertex in explore_unique(&model, &hole, ShapeType::Vertex).unwrap() {
        let at = point_of(&model, &vertex);
        let paths = edges_in(&model, built.history.generated(&vertex));
        assert!(!paths.is_empty(), "a hole corner generates no path");
        for edge in &paths {
            let (role, from) = role_of(&model, edge).unwrap();
            assert_eq!(role, roles::SWEEP_RAIL);
            assert_eq!(from, ids(&model, &[&vertex]));
            let far = Point::new(at.x / 2.0, at.y / 2.0, 20.0);
            let d = to_segment(edge_middle(&model, edge), at, far);
            assert!(d < 1e-3, "a hole path stands {d} off its line");
        }
    }
    // Control: a hole edge no longer generates every face.
    for edge in explore_unique(&model, &hole, ShapeType::Edge).unwrap() {
        assert_eq!(faces_in(&model, built.history.generated(&edge)).len(), 1);
    }
}

#[test]
fn an_aligned_skinned_loft_traces_its_wall_to_every_section_edge() {
    // Two squares of side 2 a corner apart in their traversals, hinted to
    // the same corner: the prism over [0, 2]² from z = 0 to 3, its wall
    // one fitted face round the loop.
    let square = |model: &mut Model, rotate: usize, z: f64| -> Shape {
        let corners = [
            Point::new(0.0, 0.0, z),
            Point::new(2.0, 0.0, z),
            Point::new(2.0, 2.0, z),
            Point::new(0.0, 2.0, z),
        ];
        let rotated: Vec<Point> = (0..4).map(|i| corners[(i + rotate) % 4]).collect();
        ogeom_algo::make_polygon(model, &rotated, true, T)
            .unwrap()
            .shape
    };
    let mut model = Model::new();
    let bottom = square(&mut model, 0, 0.0);
    let top = square(&mut model, 1, 3.0);
    let hints = [Point::ORIGIN, Point::new(0.0, 0.0, 3.0)];
    let tolerance = 5e-2;
    let built = ogeom_offset::make_loft_skinned_aligned(
        &mut model,
        &[bottom.clone(), top.clone()],
        &hints,
        tolerance,
        T,
    )
    .unwrap();
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 3);
    let mut caps = Vec::new();
    for (role, section, z) in [
        (roles::SWEEP_BOTTOM, &bottom, 0.0),
        (roles::SWEEP_TOP, &top, 3.0),
    ] {
        let named: Vec<&Shape> = faces
            .iter()
            .filter(|f| role_of(&model, f).is_some_and(|(r, _)| r == role))
            .collect();
        assert_eq!(named.len(), 1, "{} faces carry {role:?}", named.len());
        assert_eq!(
            role_of(&model, named[0]).unwrap().1,
            ids(&model, &[section])
        );
        let off = samples(&model, named[0])
            .iter()
            .map(|p| (p.z - z).abs())
            .fold(0.0, f64::max);
        assert!(off < 1e-6);
        caps.push(named[0].clone());
    }
    let wall = faces
        .iter()
        .find(|f| !caps.iter().any(|c| c.is_same(f)))
        .unwrap()
        .clone();
    // The wall on the prism's sides, within the skin's tolerance.
    let off = samples(&model, &wall)
        .iter()
        .map(|p| ((p.x - 1.0).abs().max((p.y - 1.0).abs()) - 1.0).abs())
        .fold(0.0, f64::max);
    eprintln!("aligned loft: wall within {off:e} of the prism");
    assert!(off < tolerance * 2.0, "the wall stands {off} off the prism");
    let (role, from) = role_of(&model, &wall).unwrap();
    assert_eq!(role, roles::SWEEP_SIDE);
    let bottom_edges = explore_unique(&model, &bottom, ShapeType::Edge).unwrap();
    assert_eq!(from.len(), bottom_edges.len());
    for edge in &bottom_edges {
        assert!(from.contains(&model.identity_of(edge).unwrap()));
    }
    for section in [&bottom, &top] {
        for edge in explore_unique(&model, section, ShapeType::Edge).unwrap() {
            // Control: an edge generates the wall, and no cap any longer.
            assert_eq!(
                faces_in(&model, built.history.generated(&edge)),
                vec![wall.clone()]
            );
        }
    }
    // The wall's seam runs up from the hinted corner: that corner's path.
    let corner = explore_unique(&model, &bottom, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| point_of(&model, v).distance(Point::ORIGIN) < 1e-9)
        .unwrap();
    let paths = edges_in(&model, built.history.generated(&corner));
    assert_eq!(paths.len(), 1);
    assert_eq!(role_of(&model, &paths[0]).unwrap().0, roles::SWEEP_RAIL);
    let p = edge_middle(&model, &paths[0]);
    assert!(
        p.x.hypot(p.y) < tolerance * 2.0,
        "the seam runs off the corner: {p:?}"
    );
}

#[test]
fn a_closed_skinned_loft_traces_its_face_to_every_section() {
    // Sixteen unit circles stood square round a ring of radius 10: the one
    // face lies on the torus they sample.
    let mut model = Model::new();
    let ring_r = 10.0;
    let mut sections = Vec::new();
    for i in 0..16 {
        let angle = core::f64::consts::TAU / 16.0 * f64::from(i);
        let centre = Point::new(ring_r * angle.cos(), ring_r * angle.sin(), 0.0);
        let normal = Direction::new(Vector::new(-angle.sin(), angle.cos(), 0.0), T).unwrap();
        let frame = ogeom_math::Frame::new(centre, normal, Direction::Z, T).unwrap();
        let edge = ogeom_algo::make_edge(
            &mut model,
            ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, 1.0, T).unwrap()).into(),
            (0.0, core::f64::consts::TAU),
            T,
        )
        .unwrap()
        .shape;
        sections.push(
            ogeom_algo::make_wire(&mut model, std::slice::from_ref(&edge), T)
                .unwrap()
                .shape,
        );
    }
    let tolerance = 2e-2;
    let built =
        ogeom_offset::make_loft_skinned_closed(&mut model, &sections, tolerance, T).unwrap();
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 1);
    let face = &faces[0];
    let off = samples(&model, face)
        .iter()
        .map(|p| (to_circle(*p, Point::ORIGIN, Vector::Z, ring_r) - 1.0).abs())
        .fold(0.0, f64::max);
    // The fit constrains the sections, not the torus between them. For
    // this spacing the measured deviation is 0.0056. Allow one section
    // tolerance (0.02) for interpolation, still well below the sagitta
    // of straight chords between sections (at least 9(1 - cos(π/16))).
    assert!(off < tolerance, "the face stands {off} off the torus");
    let (role, from) = role_of(&model, face).unwrap();
    assert_eq!(role, roles::SWEEP_SIDE);
    let first = explore_unique(&model, &sections[0], ShapeType::Edge).unwrap();
    assert_eq!(from, ids(&model, &[&first[0]]));
    for section in &sections {
        for edge in explore_unique(&model, section, ShapeType::Edge).unwrap() {
            assert_eq!(
                faces_in(&model, built.history.generated(&edge)),
                vec![face.clone()]
            );
        }
    }
    // No caps; the first circle's start runs the seam round the loop, and
    // the seam on the first circle itself is no path.
    let start = explore_unique(&model, &sections[0], ShapeType::Vertex).unwrap();
    let paths = edges_in(&model, built.history.generated(&start[0]));
    assert_eq!(paths.len(), 1);
    assert_eq!(role_of(&model, &paths[0]).unwrap().0, roles::SWEEP_RAIL);
    let p = edge_middle(&model, &paths[0]);
    assert!(
        p.distance(point_of(&model, &start[0])) > 5.0,
        "the path does not run round the loop"
    );
}

#[test]
fn a_pipe_turned_back_on_itself_names_each_cap_after_its_own_end() {
    // Up the z axis for 4, over a half circle of radius 3 about
    // (3, 0, 4), and down to (6, 0, 0): both caps lie in the plane z = 0,
    // the start's about the origin and the end's about (6, 0, 0).
    let mut model = Model::new();
    let at = |model: &mut Model, x: f64, z: f64| {
        ogeom_algo::make_vertex(model, Point::new(x, 0.0, z)).shape
    };
    let (foot, up, over, tip) = (
        at(&mut model, 0.0, 0.0),
        at(&mut model, 0.0, 4.0),
        at(&mut model, 6.0, 4.0),
        at(&mut model, 6.0, 0.0),
    );
    let line = |model: &mut Model, a: &Shape, b: &Shape| {
        use ogeom_geom::Curve3d as _;
        let (p, q) = (point_of(model, a), point_of(model, b));
        let curve: ogeom_geom::Curve = ogeom_geom::LineCurve::segment(p, q, T).unwrap().into();
        let range = curve.domain();
        ogeom_algo::make_edge_between(model, curve, range, a, b, T)
            .unwrap()
            .shape
    };
    let rise = line(&mut model, &foot, &up);
    let fall = line(&mut model, &over, &tip);
    let frame =
        ogeom_math::Frame::new(Point::new(3.0, 0.0, 4.0), Direction::Y, -Direction::X, T).unwrap();
    let arc = ogeom_algo::make_edge_between(
        &mut model,
        ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, 3.0, T).unwrap()).into(),
        (0.0, core::f64::consts::PI),
        &up,
        &over,
        T,
    )
    .unwrap()
    .shape;
    let spine = ogeom_algo::make_wire(&mut model, &[rise.clone(), arc.clone(), fall.clone()], T)
        .unwrap()
        .shape;
    let r = 0.5;
    let built = ogeom_offset::make_pipe(&mut model, &spine, r, T).unwrap();
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    for (role, vertex, centre) in [
        (roles::SWEEP_BOTTOM, &foot, Point::ORIGIN),
        (roles::SWEEP_TOP, &tip, Point::new(6.0, 0.0, 0.0)),
    ] {
        let named: Vec<&Shape> = faces
            .iter()
            .filter(|f| role_of(&model, f).is_some_and(|(x, _)| x == role))
            .collect();
        assert_eq!(named.len(), 1, "{} faces carry {role:?}", named.len());
        let off = samples(&model, named[0])
            .iter()
            .map(|p| p.z.abs().max(p.distance(centre) - r))
            .fold(0.0, f64::max);
        assert!(off < 1e-9, "the {role:?} cap stands {off} off its disc");
        assert_eq!(
            faces_in(&model, built.history.generated(vertex)),
            vec![named[0].clone()]
        );
    }
    // Each leg's walls on the tube it sweeps.
    type Gap = Box<dyn Fn(Point) -> f64>;
    let legs: [(&Shape, Gap); 3] = [
        (
            &rise,
            Box::new(move |p| to_segment(p, Point::ORIGIN, Point::new(0.0, 0.0, 4.0)) - r),
        ),
        (
            &arc,
            Box::new(move |p| to_circle(p, Point::new(3.0, 0.0, 4.0), Vector::Y, 3.0) - r),
        ),
        (
            &fall,
            Box::new(move |p| {
                to_segment(p, Point::new(6.0, 0.0, 4.0), Point::new(6.0, 0.0, 0.0)) - r
            }),
        ),
    ];
    let mut walls = 0;
    for (edge, gap) in &legs {
        let mine = faces_in(&model, built.history.generated(edge));
        assert!(!mine.is_empty(), "a leg generates no wall");
        for wall in &mine {
            let off = samples(&model, wall)
                .iter()
                .map(|p| gap(*p).abs())
                .fold(0.0, f64::max);
            assert!(off < 1e-6, "a wall stands {off} off its tube");
            assert_eq!(role_of(&model, wall).unwrap().1, ids(&model, &[*edge]));
        }
        walls += mine.len();
    }
    assert_eq!(walls + 2, faces.len());
}

#[test]
fn a_loft_through_three_sections_gives_its_middle_section_walls_alone() {
    // Three squares on one frustum: the middle section lies on the walls
    // and on no cap, so its edges generate walls and no edge; the last
    // section's edges their images on the top cap, at z = 2.
    let mut model = Model::new();
    let sections = [
        ring_at(&mut model, 1.0, 0.0),
        ring_at(&mut model, 0.75, 1.0),
        ring_at(&mut model, 0.5, 2.0),
    ];
    let built = ogeom_offset::make_loft_skinned(&mut model, &sections, 1e-4, T).unwrap();
    for edge in explore_unique(&model, &sections[1], ShapeType::Edge).unwrap() {
        let generated = built.history.generated(&edge);
        assert!(!faces_in(&model, generated).is_empty());
        assert!(
            edges_in(&model, generated).is_empty(),
            "a middle section's edge generates a cap edge"
        );
    }
    for edge in explore_unique(&model, &sections[2], ShapeType::Edge).unwrap() {
        let images = edges_in(&model, built.history.generated(&edge));
        assert_eq!(
            images.len(),
            1,
            "a last section's edge has {} images",
            images.len()
        );
        assert!((edge_middle(&model, &images[0]).z - 2.0).abs() < 1e-9);
    }
}
