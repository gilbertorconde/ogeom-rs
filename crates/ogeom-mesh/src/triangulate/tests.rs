use super::grid::{MAX_DIRECTION_STEPS, refine_direction};
use super::inside::inside_region;
use super::region::triangulate_region;
use super::rings::{junction_candidates, snap_chart_junctions, turns_into_domain};
use super::*;

/// Two pieces wound alike about +z share one side, walked once each
/// way, and each closes a triangle at the same two points, a side of
/// which runs from a point to itself. Those sides are walked no way, so
/// they cast no vote, and neither piece is flipped.
#[test]
fn a_side_from_a_point_to_itself_turns_no_piece() {
    let (far, farther) = (Point::new(5.0, 5.0, 5.0), Point::new(6.0, 5.0, 5.0));
    let mut mesh = Triangulation::new();
    mesh.positions = vec![
        Point::new(0.0, 0.0, 0.0),
        Point::new(1.0, 0.0, 0.0),
        Point::new(0.0, 1.0, 0.0),
        Point::new(1.0, 1.0, 0.0),
        far,
        far,
        farther,
        farther,
        far,
        far,
        farther,
        farther,
    ];
    mesh.normals = vec![Vector::new(0.0, 0.0, 1.0); mesh.positions.len()];
    let first = [[0, 1, 2], [0, 4, 5], [0, 6, 7]];
    let second = [[1, 3, 2], [3, 8, 9], [3, 10, 11]];
    mesh.triangles = first.iter().chain(&second).copied().collect();
    let before = mesh.triangles.clone();
    orient_pieces(&mut mesh, &[(0, 3), (3, 6)]);
    assert_eq!(mesh.triangles, before);
}

/// A ring wrapping a closed chart once, read a whole turn low: the
/// extent a patch's full band reads before it is slid, on a chart of
/// [-3.14159265358979, 3.14159265358979] as a file states it. The slide
/// is one turn up, though the turn's length over the chart's span
/// rounds to a hair over one; a hair past an end is no turn, and a ring
/// inside stays.
#[test]
#[allow(
    clippy::excessive_precision,
    clippy::approx_constant,
    reason = "the values as a file states them, a hair short of pi"
)]
fn a_ring_a_whole_turn_out_slides_back_one_turn() {
    let domain = (-3.141_592_653_589_79, 3.141_592_653_589_79);
    let span = domain.1 - domain.0;
    let low = (-9.424_777_960_769_370_47, -3.141_592_653_589_744_27);
    assert!((domain.0 - low.0) / span > 1.0);
    assert_eq!(turns_into_domain(low, domain), 1.0);
    let high = (low.0 + 2.0 * span, low.1 + 2.0 * span);
    assert_eq!(turns_into_domain(high, domain), -1.0);
    assert_eq!(turns_into_domain((domain.0 - 1e-9, domain.1), domain), 0.0);
    assert_eq!(turns_into_domain((-1.0, 2.0), domain), 0.0);
    // Two turns out is two turns back.
    let two = (low.0 - span, low.1 - span);
    assert_eq!(turns_into_domain(two, domain), 2.0);
}

/// A plane strip 0.03 wide between two concentric arcs of a 15 mm
/// circle, its inner rim already held to a fine chord by the face
/// across it: the outer rim, drawn at the coarse chord, sags across the
/// inner one, so the face asks for its outer rim drawn finer. Asked
/// from nothing, both rims drawn coarse at the same angles, it asks
/// for nothing: the narrow strip is whole until one rim is refined.
#[test]
fn a_strip_with_one_rim_held_fine_asks_for_its_other_rim_finer() {
    use ogeom_geom::{CircleCurve, Curve, PlaneSurface};
    use ogeom_math::{Circle, Frame, Plane};
    let mut model = Model::new();
    let (inner, outer, angle) = (15.0, 15.03, core::f64::consts::FRAC_PI_3);
    let at = |r: f64, a: f64| Point::new(r * a.cos(), r * a.sin(), 0.0);
    let corners = [
        at(outer, 0.0),
        at(outer, angle),
        at(inner, angle),
        at(inner, 0.0),
    ];
    let vertices: Vec<Shape> = corners
        .iter()
        .map(|p| ogeom_algo::make_vertex(&mut model, *p).shape)
        .collect();
    let arc =
        |r: f64| -> Curve { CircleCurve::new(Circle::new(Frame::WORLD, r, T).unwrap()).into() };
    let line =
        |a: Point, b: Point| -> Curve { ogeom_geom::LineCurve::segment(a, b, T).unwrap().into() };
    let mut edge = |curve: Curve, range: (f64, f64), from: usize, to: usize| {
        ogeom_algo::make_edge_between(&mut model, curve, range, &vertices[from], &vertices[to], T)
            .unwrap()
            .shape
    };
    let outer_edge = edge(arc(outer), (0.0, angle), 0, 1);
    let top = edge(
        line(corners[1], corners[2]),
        (0.0, corners[1].distance(corners[2])),
        1,
        2,
    );
    let inner_edge = edge(arc(inner), (0.0, angle), 3, 2);
    let bottom = edge(
        line(corners[3], corners[0]),
        (0.0, corners[3].distance(corners[0])),
        3,
        0,
    );
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let ring = vec![outer_edge.clone(), top, inner_edge.reversed(), bottom];
    let face = ogeom_algo::make_face_with_pcurves(&mut model, plane, &[ring], T)
        .unwrap()
        .shape;
    let data = model.node(&face).unwrap().data().as_face().unwrap().clone();
    let surface = model.geometry().surface(data.surface).unwrap().clone();
    let coarse = Deflection::default();
    let alone = face_chords(
        &model,
        &face,
        data.surface,
        &surface,
        coarse,
        &EdgeChords::new(),
        T,
    )
    .unwrap();
    assert!(!alone.contains_key(&outer_edge.node().index()), "{alone:?}");
    let held: EdgeChords = [(inner_edge.node().index(), coarse.chord / 128.0)].into();
    let asked = face_chords(&model, &face, data.surface, &surface, coarse, &held, T).unwrap();
    let outer_chord = asked.get(&outer_edge.node().index()).copied();
    assert!(outer_chord.is_some_and(|c| c < coarse.chord), "{asked:?}");
    assert!(asked[&inner_edge.node().index()] <= coarse.chord / 128.0);
}

#[test]
fn a_wild_chart_refuses_instead_of_crashing() {
    let plane: SurfaceGeometry = ogeom_geom::PlaneSurface::over(
        ogeom_math::Plane::through(
            ogeom_math::Point::new(0.0, 0.0, 0.0),
            ogeom_math::Direction::Z,
        ),
        (-10.0, 10.0),
        (-10.0, 10.0),
    )
    .unwrap()
    .into();
    let tol = Tolerances::millimetres();
    // Coordinates wilder than any face: refused by the screen.
    let wild = vec![vec![
        Point2::new(0.0, 0.0),
        Point2::new(1e15, 0.0),
        Point2::new(0.0, 1e15),
    ]];
    let Err(err) = triangulate_region(&wild, &plane, Deflection::default(), Rows::Ends, tol) else {
        panic!("a wild chart must refuse");
    };
    assert!(err.to_string().contains("describes no face"), "{err}");
    // A non-finite coordinate: refused by name, not fed to the library.
    let nan = vec![vec![
        Point2::new(0.0, 0.0),
        Point2::new(f64::NAN, 1.0),
        Point2::new(1.0, 1.0),
    ]];
    let Err(err) = triangulate_region(&nan, &plane, Deflection::default(), Rows::Ends, tol) else {
        panic!("a NaN chart must refuse");
    };
    assert!(err.to_string().contains("non-finite"), "{err}");
}

use approx::assert_relative_eq;

#[test]
fn chart_tangency_retains_both_lobes_and_all_boundary_sides() {
    let tol = Tolerances::millimetres();
    let frame = ogeom_math::Frame::new(
        Point::ORIGIN,
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        tol,
    )
    .unwrap();
    let plane: SurfaceGeometry =
        ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(frame)).into();
    for angle in [0.0_f64, 0.1, 0.7] {
        let (sin, cos) = angle.sin_cos();
        let rotate = |p: Point2| Point2::new(cos * p.x - sin * p.y, sin * p.x + cos * p.y);
        for offset in [-1e-12, 0.0, 1e-12] {
            let mut ring: Vec<_> = [
                Point2::new(0.0, 0.0),
                Point2::new(0.0, 10.0),
                Point2::new(1.0, 10.0),
                Point2::new(offset, 3.0),
                Point2::new(1.0, 0.0),
            ]
            .into_iter()
            .map(rotate)
            .collect();
            let original = ring.clone();
            let mut anchors = vec![None; ring.len()];
            snap_chart_junctions(&mut ring, &mut anchors, &plane, tol).unwrap();
            assert_eq!(
                ring[1], original[3],
                "the target side shares the touching vertex"
            );
            let boundary = ring.clone();
            let mesh = triangulate_region(
                &[ring],
                &plane,
                Deflection::with_chord(0.1).unwrap(),
                Rows::Ends,
                tol,
            )
            .unwrap();
            assert!(!mesh.crossed, "angle {angle}, offset {offset}");
            assert_eq!(mesh.triangles.len(), 2);
            for (&a, &b) in boundary.iter().zip(boundary.iter().cycle().skip(1)) {
                assert!(
                    mesh.triangles.iter().any(|t| (0..3).any(|i| {
                        let x = mesh.parameters[t[i] as usize];
                        let y = mesh.parameters[t[(i + 1) % 3] as usize];
                        (x == (a.x, a.y) && y == (b.x, b.y)) || (x == (b.x, b.y) && y == (a.x, a.y))
                    })),
                    "missing boundary side {a:?} -- {b:?}"
                );
            }
            // The two lobes have total area 5. The tolerance covers the
            // sub-parametric boundary bend and floating-point rotation.
            let area: f64 = mesh
                .triangles
                .iter()
                .map(|t| {
                    let [a, b, c] = t.map(|i| {
                        let (u, v) = mesh.parameters[i as usize];
                        Point2::new(u, v)
                    });
                    (b - a).cross(c - a).abs() * 0.5
                })
                .sum();
            assert!((area - 5.0).abs() < 1e-9, "{area}");
            let mut model = Model::new();
            let points: Vec<_> = original.iter().map(|p| Point::new(p.x, p.y, 0.0)).collect();
            let wire = ogeom_algo::make_polygon(&mut model, &points, true, tol)
                .unwrap()
                .shape;
            let face = ogeom_algo::make_face(&mut model, plane.clone(), &[wire], tol)
                .unwrap()
                .shape;
            ogeom_algo::build::trimmed_where_bare(&mut model, &face, tol).unwrap();
            let (mesh, verdict) = triangulate_reporting(
                &model,
                &face,
                Deflection::with_chord(0.1).unwrap(),
                Some(&EdgeChords::new()),
                tol,
            )
            .unwrap();
            assert!(verdict != Verdict::Short, "angle {angle}, offset {offset}");
            let area: f64 = mesh
                .triangles
                .iter()
                .map(|t| {
                    let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
                    (b - a).cross(c - a).magnitude() * 0.5
                })
                .sum();
            assert!((area - 5.0).abs() < 1e-9, "face area {area}");
        }
    }
    let mut separate = vec![
        Point2::new(0.0, 0.0),
        Point2::new(0.0, 10.0),
        Point2::new(1.0, 10.0),
        Point2::new(2.0 * tol.parametric(), 5.0),
        Point2::new(1.0, 0.0),
    ];
    let before = separate.clone();
    snap_chart_junctions(&mut separate, &mut vec![None; before.len()], &plane, tol).unwrap();
    assert_eq!(separate, before, "a resolvable gap must stay separate");
}
#[test]
fn chart_junction_candidates_stay_bounded_on_dense_seams() {
    let samples = 1024;
    for transpose in [false, true] {
        let mut ring = Vec::new();
        for side in 0..4 {
            for i in 0..samples {
                let t = i as f64 / samples as f64;
                let p = match side {
                    0 => Point2::new(10.0 * t, 0.0),
                    1 => Point2::new(10.0, t),
                    2 => Point2::new(10.0 * (1.0 - t), 1.0),
                    _ => Point2::new(0.0, 1.0 - t),
                };
                ring.push(if transpose { Point2::new(p.y, p.x) } else { p });
            }
        }
        let swapped: Vec<_> = ring.iter().map(|p| Point2::new(p.y, p.x)).collect();
        let x = RingBands::over(&[swapped]);
        let y = RingBands::over(std::slice::from_ref(&ring));
        let mut visited = 0;
        for (i, &p) in ring.iter().enumerate() {
            let candidates: Vec<_> = junction_candidates(&x, &y, p, 1e-9)
                .iter()
                .flatten()
                .copied()
                .collect();
            // Both incident sides must be found, including band boundaries.
            let current = u32::try_from(i).unwrap();
            let previous = u32::try_from((i + ring.len() - 1) % ring.len()).unwrap();
            assert!(candidates.contains(&current));
            assert!(candidates.contains(&previous));
            visited += candidates.len();
        }
        // Count work rather than wall time: one axis would visit over a
        // million entries on either the horizontal or vertical seam.
        assert!(visited < 32 * ring.len(), "visited {visited} sides");
    }
}

use ogeom_algo::make_box;
use ogeom_math::Frame;
use ogeom_topo::explore_unique;

const T: Tolerances = Tolerances::millimetres();

#[test]
fn edge_sizing_grid_reports_a_capped_turn() {
    let sphere: SurfaceGeometry =
        ogeom_geom::SphereSurface::new(ogeom_math::Sphere::new(Frame::WORLD, 1.0, T).unwrap())
            .into();
    let met = std::cell::Cell::new(true);
    // A full turn in at most 512 intervals cannot meet a milliradian.
    let settings = Deflection {
        angular: 0.001,
        max_segments: 512,
        ..Deflection::default()
    };
    refine_line(
        &sphere,
        (0.0, std::f64::consts::TAU),
        |u| (u, 0.0),
        &ogeom_math::Transform::IDENTITY,
        settings,
        &met,
        T,
    );
    assert!(!met.get());
}

/// A cap no profile below reaches but the one written to.
const UNCAPPED: usize = 1 << 16;

/// `refine_direction` by rescan from zero after every split: the
/// reference the rounds are held to.
fn refine_by_rescan<F: Fn(f64, f64) -> f64>(lo: f64, hi: f64, chord: f64, sag: F) -> Vec<f64> {
    let mut values = vec![lo, f64::midpoint(lo, hi), hi];
    while values.len() < UNCAPPED {
        let Some(i) = (0..values.len() - 1).find(|&i| sag(values[i], values[i + 1]) > chord) else {
            break;
        };
        let mid = f64::midpoint(values[i], values[i + 1]);
        if mid <= values[i] || mid >= values[i + 1] {
            break;
        }
        values.insert(i + 1, mid);
    }
    values
}

#[test]
fn rounds_split_where_rescanning_did() {
    // Rounds are only sound because splitting an interval cannot change
    // whether another one sags. Held to the rescan's output exactly,
    // over sag profiles that bite in different places: flat, steep at one
    // end, periodic; and one savage enough to reach the step cap, which
    // must leave it refined evenly.
    /// A named sag profile to hold both forms to.
    type Profile = (&'static str, Box<dyn Fn(f64, f64) -> f64>);
    let cases: Vec<Profile> = vec![
        ("flat", Box::new(|_a: f64, _b: f64| 0.0)),
        ("width", Box::new(|a: f64, b: f64| (b - a).abs())),
        (
            "steep at the low end",
            Box::new(|a: f64, b: f64| (b - a).abs() / a.abs().max(1e-3)),
        ),
        (
            "periodic",
            Box::new(|a: f64, b: f64| (b - a).abs() * (a * 12.0).sin().abs()),
        ),
        (
            "beyond the cap",
            Box::new(|a: f64, b: f64| (b - a).abs() * 1e6),
        ),
    ];
    for (name, sag) in cases {
        for chord in [1.0, 0.1, 0.01, 1e-3] {
            let capped = name == "beyond the cap";
            let cap = if capped {
                MAX_DIRECTION_STEPS
            } else {
                UNCAPPED
            };
            let (walked, samples, met) = refine_direction(
                (0.0, 1.0),
                chord,
                cap,
                |t| t,
                |t| t,
                |a, b, _| sag(*a, *b),
                |t, _| t,
            );
            assert_eq!(walked, samples, "{name}: each value keeps its own sample");
            assert_eq!(met, !capped, "{name}");
            if capped {
                // Stopped by the cap, and refined evenly all along.
                assert!(walked.len() <= cap, "{name}: {} values", walked.len());
                let gaps: Vec<f64> = walked.windows(2).map(|w| w[1] - w[0]).collect();
                let (least, most) = gaps
                    .iter()
                    .fold((f64::INFINITY, 0.0_f64), |(l, m), g| (l.min(*g), m.max(*g)));
                assert!(most <= least * 2.0, "{name}: gaps from {least} to {most}");
                continue;
            }
            let rescanned = refine_by_rescan(0.0, 1.0, chord, &sag);
            assert_eq!(
                walked, rescanned,
                "{name} at chord {chord}: the rounds split somewhere the rescan did not"
            );
        }
    }
}

#[test]
fn banded_containment_answers_what_the_full_scan_answers() {
    // The index may only decline to visit edges that could not have
    // counted. Held to the unindexed predicate over a ring with a hole,
    // on a grid that straddles both boundaries and the vertices themselves.
    let outer: Vec<Point2> = vec![
        Point2::new(0.0, 0.0),
        Point2::new(4.0, 0.0),
        Point2::new(4.0, 3.0),
        Point2::new(2.0, 1.5),
        Point2::new(0.0, 3.0),
    ];
    let hole: Vec<Point2> = vec![
        Point2::new(1.0, 0.5),
        Point2::new(1.0, 1.0),
        Point2::new(1.5, 1.0),
        Point2::new(1.5, 0.5),
    ];
    let rings = vec![outer, hole];
    let bands = RingBands::over(&rings);
    for i in 0..=80 {
        for j in 0..=60 {
            #[allow(clippy::cast_precision_loss)]
            let p = Point2::new(f64::from(i) * 0.05 - 0.1, f64::from(j) * 0.05 - 0.1);
            assert_eq!(
                bands.holds(p),
                inside_region(&rings, p),
                "the index disagreed with the full scan at {p:?}"
            );
        }
    }
}

fn fine() -> Deflection {
    Deflection {
        chord: 1e-3,
        angular: 0.05,
        ..Deflection::default()
    }
}

/// A vertex at a cone's apex or a sphere's pole carries the normal the
/// surface tends to there along its own column, not nothing.
#[test]
fn apex_and_pole_vertices_carry_the_limit_normal() {
    let mut model = Model::new();
    let cone = ogeom_algo::make_cone(&mut model, Frame::WORLD, 2.0, 0.0, 3.0, T).unwrap();
    let sphere = ogeom_algo::make_sphere(&mut model, Frame::WORLD, 1.5, T).unwrap();
    for (shape, what) in [(&cone.shape, "cone"), (&sphere.shape, "sphere")] {
        for face in explore_unique(&model, shape, ShapeType::Face).unwrap() {
            let mesh = triangulate_face(&model, &face, fine(), T).unwrap();
            for (i, n) in mesh.normals.iter().enumerate() {
                assert!(
                    (n.magnitude() - 1.0).abs() < 1e-9,
                    "{what} vertex {i} at {:?} has normal {n:?}",
                    mesh.positions[i]
                );
            }
        }
    }
    // At the apex the limit normal along a ruling is that ruling's
    // normal: on a cone of half-angle atan(2/3) it leans out by that
    // much from the axis, the same as every other normal in its column.
    let faces = explore_unique(&model, &cone.shape, ShapeType::Face).unwrap();
    let lean = (2.0_f64 / 3.0).atan();
    for face in &faces {
        let mesh = triangulate_face(&model, face, fine(), T).unwrap();
        for (i, p) in mesh.positions.iter().enumerate() {
            if p.distance(Point::new(0.0, 0.0, 3.0)) < 1e-9 {
                let n = mesh.normals[i];
                let from_axis = n.z.abs().acos();
                assert!(
                    ((std::f64::consts::FRAC_PI_2 - from_axis) - lean).abs() < 1e-6,
                    "apex normal {n:?} leans {from_axis} from the axis"
                );
            }
        }
    }
}

#[test]
fn a_box_face_triangulates_into_two_triangles() {
    // A planar square needs no interior points at all, which is what makes
    // deflection-driven refinement worth having: a fixed grid would add
    // dozens that buy nothing.
    let mut model = Model::new();
    let built = make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T).unwrap();
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();

    for face in &faces {
        let mesh = triangulate_face(&model, face, fine(), T).unwrap();
        assert_eq!(mesh.triangle_count(), 2, "a rectangle is two triangles");
        assert_eq!(mesh.vertex_count(), 4);
        assert!(mesh.deflection_met);
    }
}

#[test]
fn a_boxs_mesh_is_closed_and_reports_the_right_volume() {
    // The end-to-end check: triangulate, weld, and ask the mesh what it
    // encloses. A volume that comes out negative would mean the faces are
    // wound inward; one that is wrong in magnitude would mean the
    // triangulation is not covering the boundary.
    let mut model = Model::new();
    let size = (2.0, 3.0, 4.0);
    let built = make_box(&mut model, Frame::WORLD, size, T).unwrap();
    let mesh = triangulate(&model, &built.shape, fine(), T).unwrap();

    assert_eq!(mesh.triangle_count(), 12, "six faces, two triangles each");
    assert_eq!(mesh.vertex_count(), 8, "welding merged the shared corners");
    assert!(
        mesh.is_closed(),
        "every triangle edge should be shared by two"
    );
    assert_relative_eq!(mesh.volume(), size.0 * size.1 * size.2, epsilon = 1e-9);
    assert_relative_eq!(
        mesh.area(),
        2.0 * (size.0 * size.1 + size.1 * size.2 + size.2 * size.0),
        epsilon = 1e-9
    );
}

/// The segments a full circle of radius `r` takes at chord `c`: the
/// sag of a segment spanning `θ` is `r (1 − cos(θ/2))`, so the circle
/// wants `π / acos(1 − c/r)` of them, and the bisection reaches it from
/// its floor of two by halving every segment alike.
fn circle_segments(r: f64, c: f64) -> usize {
    let wanted = std::f64::consts::PI / (1.0 - c / r).acos();
    let mut n = Deflection::default().min_segments;
    #[allow(clippy::cast_precision_loss, reason = "a segment count")]
    while (n as f64) < wanted {
        n *= 2;
    }
    n
}

/// No triangle is longer for want of a length cap: a box is two
/// triangles a face whether it is a 20 mm cube or a bar a thousand
/// millimetres long and a tenth across, and every one of them has area
/// and faces out with its face.
#[test]
fn a_box_is_two_triangles_a_face_however_long_its_faces() {
    let deflection = Deflection::curvature_only(0.01, 0.5).unwrap();
    for size in [(20.0, 20.0, 20.0), (1000.0, 0.1, 0.1)] {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, size, T).unwrap();
        let mesh = triangulate(&model, &built.shape, deflection, T).unwrap();
        assert_eq!(mesh.triangle_count(), 12, "{size:?}");
        assert!(mesh.is_closed(), "{size:?}");
        // Two triangles on each face of the box, exact to rounding.
        assert_relative_eq!(
            mesh.volume(),
            size.0 * size.1 * size.2,
            max_relative = 1e-12
        );
        for face in explore_unique(&model, &built.shape, ShapeType::Face).unwrap() {
            assert_faces_out(&triangulate_face(&model, &face, deflection, T).unwrap());
        }
    }
}

/// Every triangle has area and turns the way the surface's normals
/// at its corners do.
fn assert_faces_out(mesh: &Triangulation) {
    for t in &mesh.triangles {
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        let along = t
            .iter()
            .map(|&i| mesh.normals[i as usize])
            .fold(Vector::ZERO, |sum, n| sum + n);
        let normal = (b - a).cross(c - a);
        assert!(normal.magnitude() > 0.0, "a triangle with no area");
        assert!(normal.dot(along) > 0.0, "a triangle turned over");
    }
}

/// A cylinder of radius 10 at a chord of a hundredth: each rim takes
/// the segments the chord asks, the side two triangles a segment and
/// each cap the triangulation of its polygon, at a height of 20 and of
/// 2000 alike.
#[test]
fn a_cylinder_takes_the_segments_its_chord_asks_at_any_height() {
    let (r, c) = (10.0, 0.01);
    let n = circle_segments(r, c);
    // π / acos(0.999) = 70.24: seventy-one segments would do, and the
    // halving from two reaches 128.
    assert_eq!(n, 128);
    let deflection = Deflection::curvature_only(c, 0.5).unwrap();
    for height in [20.0, 2000.0] {
        let mut model = Model::new();
        let built = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, r, height, T).unwrap();
        let mesh = triangulate(&model, &built.shape, deflection, T).unwrap();
        assert!(mesh.is_closed(), "height {height}");
        assert_eq!(
            mesh.triangle_count(),
            2 * n + 2 * (n - 2),
            "height {height}"
        );
        let mut counts: Vec<usize> = explore_unique(&model, &built.shape, ShapeType::Face)
            .unwrap()
            .iter()
            .map(|face| {
                let drawn = triangulate_face(&model, face, deflection, T).unwrap();
                assert_faces_out(&drawn);
                drawn.triangle_count()
            })
            .collect();
        counts.sort_unstable();
        assert_eq!(counts, [n - 2, n - 2, 2 * n], "height {height}");
    }
}

/// A tube a twentieth of a millimetre thick: each cap is an annulus far
/// longer round than across, drawn as its two polygons' triangulation,
/// one triangle per boundary point, none of them folded. Its side is
/// ruled between the rims, so the mesh encloses exactly the prism on
/// the two polygons.
#[test]
fn a_thin_annulus_is_its_outline_s_triangulation() {
    use ogeom_geom::Curve3d as _;
    let (outer, inner, height, c) = (10.05, 10.0, 5.0, 0.01);
    let n = circle_segments(inner, c);
    assert_eq!(n, circle_segments(outer, c));
    let mut model = Model::new();
    let ring = |model: &mut Model, frame: Frame, radius: f64| {
        let circle = ogeom_math::Circle::new(frame, radius, T).unwrap();
        let curve: ogeom_geom::Curve = ogeom_geom::CircleCurve::new(circle).into();
        let domain = curve.domain();
        ogeom_algo::make_edge(model, curve, domain, T)
            .unwrap()
            .shape
    };
    let down =
        Frame::from_axes(Point::ORIGIN, Direction::X, -Direction::Y, -Direction::Z, T).unwrap();
    let rim = ring(&mut model, Frame::WORLD, outer);
    let hole = ring(&mut model, down, inner);
    let plane = ogeom_math::Plane::new(Frame::WORLD);
    let surface: SurfaceGeometry =
        ogeom_geom::PlaneSurface::over(plane, (-20.0, 20.0), (-20.0, 20.0))
            .unwrap()
            .into();
    let cap = ogeom_algo::make_face_with_pcurves(&mut model, surface, &[vec![rim], vec![hole]], T)
        .unwrap()
        .shape;
    let tube = ogeom_algo::make_prism(&mut model, &cap, Vector::new(0.0, 0.0, height), T).unwrap();

    let deflection = Deflection::curvature_only(c, 0.5).unwrap();
    let mesh = triangulate(&model, &tube.shape, deflection, T).unwrap();
    assert!(mesh.is_closed());
    #[allow(clippy::cast_precision_loss, reason = "a segment count")]
    let polygons = n as f64 / 2.0 * (std::f64::consts::TAU / n as f64).sin();
    // The prism on the two inscribed polygons, exact to rounding.
    assert_relative_eq!(
        mesh.volume(),
        polygons * (outer * outer - inner * inner) * height,
        max_relative = 1e-9
    );
    for face in explore_unique(&model, &tube.shape, ShapeType::Face).unwrap() {
        let drawn = triangulate_face(&model, &face, deflection, T).unwrap();
        assert_faces_out(&drawn);
        assert_eq!(drawn.triangle_count(), 2 * n);
    }
}

#[test]
fn welding_is_what_closes_the_mesh() {
    // Without it each face brings its own copy of every boundary vertex, so
    // no triangle edge is shared and the surface is a pile of loose squares.
    let mut model = Model::new();
    let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();

    let mut loose = Triangulation::new();
    for face in ogeom_topo::explore(
        &model,
        &built.shape,
        ogeom_topo::Filter::OfType(ShapeType::Face),
    )
    .unwrap()
    {
        loose.append(&triangulate_face(&model, &face, fine(), T).unwrap());
    }
    assert_eq!(loose.vertex_count(), 24, "four corners per face, unmerged");
    assert!(!loose.is_closed());

    let welded = loose.welded(T);
    assert_eq!(welded.vertex_count(), 8);
    assert!(welded.is_closed());
}

#[test]
fn a_reversed_face_presents_the_other_side() {
    // A renderer or a volume computation that ignored orientation would
    // have the solid inside out, and nothing about the positions says so.
    let mut model = Model::new();
    let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
    let face = explore_unique(&model, &built.shape, ShapeType::Face).unwrap()[0].clone();

    let forward = triangulate_face(&model, &face, fine(), T).unwrap();
    let backward = triangulate_face(&model, &face.reversed(), fine(), T).unwrap();

    assert_eq!(forward.triangle_count(), backward.triangle_count());
    for (a, b) in forward.normals.iter().zip(&backward.normals) {
        assert!(a.is_equal(-*b, T), "normals did not flip: {a:?} vs {b:?}");
    }
    // And the winding flipped with them, so the two agree.
    let winding = |m: &Triangulation, i: usize| {
        let [a, b, c] = m.triangles[i].map(|k| m.positions[k as usize]);
        (b - a).cross(c - a)
    };
    assert!(winding(&forward, 0).dot(winding(&backward, 0)) < 0.0);
}

/// Triangles whose winding points against the sum of their vertex
/// normals.
fn against(mesh: &Triangulation) -> usize {
    mesh.triangles
        .iter()
        .filter(|t| {
            let [a, b, c] = t.map(|k| mesh.positions[k as usize]);
            let facing = (b - a).cross(c - a);
            let normal = t
                .iter()
                .fold(Vector::ZERO, |sum, &k| sum + mesh.normals[k as usize]);
            facing.dot(normal) < 0.0
        })
        .collect::<Vec<_>>()
        .len()
}

#[test]
fn a_mirrored_face_is_shaded_the_way_its_triangles_face() {
    // A reflection turns the chart's natural normal over, so the
    // winding has to turn to keep facing the way the image faces; the
    // normals are the original's carried through the mirror and do not.
    use ogeom_geom::{CircleCurve, Curve};
    use ogeom_math::{Circle, Transform};
    let mut model = Model::new();
    let frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap();
    let circle = Circle::new(frame, 10.0, T).unwrap();
    let arc = ogeom_algo::make_edge(
        &mut model,
        Curve::Circle(CircleCurve::new(circle)),
        (0.0, std::f64::consts::PI),
        T,
    )
    .unwrap()
    .shape;
    let wall = ogeom_algo::make_prism(&mut model, &arc, Vector::new(0.0, 0.0, 5.0), T)
        .unwrap()
        .shape;
    let face = explore_unique(&model, &wall, ShapeType::Face)
        .unwrap()
        .remove(0);
    let copy = ogeom_algo::copied(&mut model, &face).unwrap().shape;
    let mirror = Transform::plane_mirror(Point::ORIGIN, Direction::Y);
    let image = ogeom_algo::transformed(&mut model, &copy, mirror)
        .unwrap()
        .shape;
    for f in [&face, &image, &image.reversed()] {
        let mesh = triangulate_face(&model, f, Deflection::default(), T).unwrap();
        assert!(mesh.triangle_count() > 0);
        assert_eq!(against(&mesh), 0, "{} triangles", mesh.triangle_count());
    }
    // The image's normal at (10, 0, 0) is the original's there, which
    // the mirror leaves where it was.
    let original = triangulate_face(&model, &face, Deflection::default(), T).unwrap();
    let mirrored = triangulate_face(&model, &image, Deflection::default(), T).unwrap();
    let at = |mesh: &Triangulation| {
        let i = mesh
            .positions
            .iter()
            .position(|p| p.distance(Point::new(10.0, 0.0, 0.0)) < 1e-9)
            .unwrap();
        mesh.normals[i]
    };
    assert!(at(&mirrored).is_equal(at(&original), T));
    // The whole-shape path agrees.
    let whole = triangulate(&model, &image, Deflection::default(), T).unwrap();
    assert_eq!(against(&whole), 0);
}

#[test]
fn every_triangle_vertex_lies_on_the_surface_it_came_from() {
    let mut model = Model::new();
    let built = make_box(&mut model, Frame::WORLD, (2.0, 1.0, 3.0), T).unwrap();

    for face in explore_unique(&model, &built.shape, ShapeType::Face).unwrap() {
        let mesh = triangulate_face(&model, &face, fine(), T).unwrap();
        let data = model.node(&face).unwrap().data().as_face().unwrap().clone();
        let surface = model.geometry().surface(data.surface).unwrap();
        for (t, uv) in mesh.triangles.iter().zip(&mesh.corner_parameters) {
            for (&i, &(u, v)) in t.iter().zip(uv) {
                let position = mesh.positions[i as usize];
                let exact = surface.point_at(u, v, T).unwrap();
                assert!(
                    position.is_equal(exact, T),
                    "{position:?} is not on its surface"
                );
            }
        }
    }
}

#[test]
fn a_finer_deflection_never_gives_fewer_triangles() {
    let mut model = Model::new();
    let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
    let coarse = triangulate(&model, &built.shape, Deflection::default(), T).unwrap();
    let detailed = triangulate(&model, &built.shape, fine(), T).unwrap();
    assert!(detailed.triangle_count() >= coarse.triangle_count());
    // Both enclose the same volume, since the faces are flat.
    assert_relative_eq!(coarse.volume(), 1.0, epsilon = 1e-9);
    assert_relative_eq!(detailed.volume(), 1.0, epsilon = 1e-9);
}

#[test]
fn a_sphere_gets_interior_points_and_converges_on_its_true_area() {
    // The whole point of measuring deflection in space rather than in
    // parameter space. A sphere's parameter rectangle is uniform; the
    // surface it maps to is not, and a fixed grid would be dense at the
    // poles and coarse at the equator.
    use ogeom_algo::make_natural_face;
    use ogeom_geom::SphereSurface;
    use ogeom_math::Sphere;

    let radius = 10.0;
    let exact = 4.0 * std::f64::consts::PI * radius * radius;
    let mut previous = 0.0;

    for chord in [1.0_f64, 0.25, 0.05] {
        let mut model = Model::new();
        let surface = SphereSurface::new(Sphere::new(Frame::WORLD, radius, T).unwrap());
        let face = make_natural_face(&mut model, surface.into()).unwrap().shape;
        let deflection = Deflection {
            chord,
            ..Deflection::default()
        };
        let mesh = triangulate_face(&model, &face, deflection, T).unwrap();

        assert!(
            mesh.triangle_count() > 2,
            "a curved face needs interior points, got {} triangles",
            mesh.triangle_count()
        );
        // Every triangle chord-cuts the sphere, so the area comes in under
        // the truth and climbs as the tolerance tightens.
        let area = mesh.area();
        assert!(area < exact, "a chord-cut area cannot exceed the surface's");
        assert!(
            area > previous,
            "tightening the chord from the previous step lost area: \
             {area} after {previous}"
        );
        previous = area;
    }
    assert!(
        previous > exact * 0.99,
        "at a chord of 0.05 on a radius of 10 the area should be within a \
         percent, got {previous} against {exact}"
    );
}

#[test]
fn every_sphere_vertex_sits_at_the_right_radius() {
    // Lifting through the surface is what makes the mesh curved at all; a
    // vertex left in parameter space, or lifted with the wrong parameters,
    // would land nowhere near the sphere.
    use ogeom_algo::make_natural_face;
    use ogeom_geom::SphereSurface;
    use ogeom_math::Sphere;

    let mut model = Model::new();
    let surface = SphereSurface::new(Sphere::new(Frame::WORLD, 3.0, T).unwrap());
    let face = make_natural_face(&mut model, surface.into()).unwrap().shape;
    let mesh = triangulate_face(&model, &face, Deflection::default(), T).unwrap();

    for p in &mesh.positions {
        assert_relative_eq!(p.to_vector().magnitude(), 3.0, epsilon = 1e-9);
    }
}

/// A cross-cap, `(s + t, s² - t², (s - t)²)`: at the origin its two
/// tangents are the same, its normal nothing, and round the origin
/// the normal turns right over, the patch passing through itself along
/// `s = -t`. Wherever a triangle of its mesh faces against the surface
/// the mesh names the fold, at the origin; no triangle is a sliver in
/// the chart.
#[test]
fn a_surface_that_folds_is_named_where_it_folds() {
    use ogeom_algo::make_natural_face;
    use ogeom_geom::BSplineSurface;
    use ogeom_math::{ControlGrid, KnotVector};

    // The patch's control points are its blossom at the knots: each
    // direction's two arguments `(lo, lo)`, `(lo, hi)`, `(hi, hi)`, of
    // which `s` reads their mean and `s²` their product.
    let (s_span, t_span) = ((-0.9, 1.3), (-1.1, 0.8));
    let blossom = |(lo, hi): (f64, f64), i: usize| match i {
        0 => (lo, lo * lo),
        1 => (f64::midpoint(lo, hi), lo * hi),
        _ => (hi, hi * hi),
    };
    let mut points = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let ((s1, s2), (t1, t2)) = (blossom(s_span, i), blossom(t_span, j));
            points.push(Point::new(s1 + t1, s2 - t2, s2 - 2.0 * s1 * t1 + t2));
        }
    }
    let knots = |(lo, hi): (f64, f64)| KnotVector::new(vec![lo, lo, lo, hi, hi, hi], 2).unwrap();
    let surface = BSplineSurface::new(
        knots(s_span),
        knots(t_span),
        &ControlGrid::new(points, 3, 3).unwrap(),
        T,
    )
    .unwrap();
    let mut model = Model::new();
    let face = make_natural_face(&mut model, surface.clone().into())
        .unwrap()
        .shape;
    let mut named = 0;
    for chord in [0.05, 0.01, 0.002] {
        let deflection = Deflection {
            chord,
            ..Deflection::default()
        };
        let mesh = triangulate_face(&model, &face, deflection, T).unwrap();
        let folds: Vec<(f64, f64)> = mesh
            .findings
            .iter()
            .filter_map(|f| match f {
                MeshFinding::SurfaceFolds { at, .. } => Some(*at),
                _ => None,
            })
            .collect();
        for at in &folds {
            assert!(
                at.0.hypot(at.1) < 1e-5,
                "chord {chord}: a fold named at {at:?}"
            );
        }
        named += folds.len();
        let mut against = 0;
        for (i, t) in mesh.triangles.iter().enumerate() {
            let [a, b, c] = t.map(|k| mesh.positions[k as usize]);
            let uv = mesh.triangle_parameters(i).unwrap();
            let side = |p: (f64, f64), q: (f64, f64)| (q.0 - p.0).hypot(q.1 - p.1);
            let longest = side(uv[0], uv[1])
                .max(side(uv[1], uv[2]))
                .max(side(uv[2], uv[0]));
            let twice = ((uv[1].0 - uv[0].0) * (uv[2].1 - uv[0].1)
                - (uv[1].1 - uv[0].1) * (uv[2].0 - uv[0].0))
                .abs();
            assert!(
                twice / longest >= T.confusion(),
                "chord {chord}: a sliver {uv:?}"
            );
            let middle = (
                (uv[0].0 + uv[1].0 + uv[2].0) / 3.0,
                (uv[0].1 + uv[1].1 + uv[2].1) / 3.0,
            );
            if let Ok(n) = surface.normal_at(middle.0, middle.1, T)
                && (b - a).cross(c - a).dot(n.vector()) <= 0.0
            {
                against += 1;
            }
        }
        assert!(
            against == 0 || !folds.is_empty(),
            "chord {chord}: {against} triangles face against the surface, no fold named"
        );
    }
    assert!(named > 0, "the fold is never named");
}

#[test]
fn a_curved_domains_boundary_is_refined_not_just_its_corners() {
    // The corners alone would leave the triangulation nothing to connect to
    // along a side, so it reaches right across the domain for one, and a
    // sliver from a sphere's equator to its pole makes the summed area
    // diverge under refinement rather than converge.
    use ogeom_geom::{PlaneSurface, SphereSurface};
    use ogeom_math::{Plane, Sphere};

    let sphere: SurfaceGeometry =
        SphereSurface::new(Sphere::new(Frame::WORLD, 10.0, T).unwrap()).into();
    let met = std::cell::Cell::new(true);
    let placement = &ogeom_math::Transform::IDENTITY;
    let coarse = domain_ring(&sphere, placement, Deflection::default(), &met, T);
    let fine_ring = domain_ring(&sphere, placement, fine(), &met, T);
    assert!(coarse.len() > 4, "a sphere's domain edge is curved");
    assert!(
        fine_ring.len() > coarse.len(),
        "a tighter chord should place more boundary points"
    );

    // No side may repeat a corner: a zero-length constraint is not one.
    for w in fine_ring.windows(2) {
        assert!(!w[0].is_equal(w[1], T), "the ring repeats a point");
    }

    // A plane is flat, so its domain needs only what closes the rectangle.
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    assert!(domain_ring(&plane, placement, fine(), &met, T).len() >= 4);
}

#[test]
fn winding_detects_points_inside_and_outside_a_ring() {
    let square = vec![
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(1.0, 1.0),
        Point2::new(0.0, 1.0),
    ];
    assert!(inside_region(
        std::slice::from_ref(&square),
        Point2::new(0.5, 0.5)
    ));
    assert!(!inside_region(
        std::slice::from_ref(&square),
        Point2::new(1.5, 0.5)
    ));
    assert!(!inside_region(
        std::slice::from_ref(&square),
        Point2::new(0.5, -0.5)
    ));

    // With a hole, the middle is outside again.
    let hole = vec![
        Point2::new(0.4, 0.4),
        Point2::new(0.6, 0.4),
        Point2::new(0.6, 0.6),
        Point2::new(0.4, 0.6),
    ];
    let with_hole = vec![square, hole];
    assert!(!inside_region(&with_hole, Point2::new(0.5, 0.5)));
    assert!(inside_region(&with_hole, Point2::new(0.2, 0.2)));
}

#[test]
fn a_polyline_of_an_edge_runs_in_the_edges_direction() {
    let mut model = Model::new();
    let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
    let edge = explore_unique(&model, &built.shape, ShapeType::Edge).unwrap()[0].clone();

    let forward = polyline_of_edge(&model, &edge, fine(), T).unwrap();
    let backward = polyline_of_edge(&model, &edge.reversed(), fine(), T).unwrap();
    assert!(forward.len() >= 2);
    assert!(forward[0].is_equal(backward[backward.len() - 1], T));
    assert!(forward[forward.len() - 1].is_equal(backward[0], T));
}

#[test]
fn triangulating_something_that_is_not_a_face_is_refused() {
    let mut model = Model::new();
    let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
    assert!(triangulate_face(&model, &built.shape, fine(), T).is_err());

    let vertex = explore_unique(&model, &built.shape, ShapeType::Vertex).unwrap()[0].clone();
    assert!(triangulate_face(&model, &vertex, fine(), T).is_err());
    assert!(polyline_of_edge(&model, &vertex, fine(), T).is_err());
}

#[test]
fn a_triangles_normal_is_none_when_it_is_degenerate() {
    let a = Point::ORIGIN;
    let b = Point::new(1.0, 0.0, 0.0);
    assert!(triangle_normal(a, b, Point::new(0.0, 1.0, 0.0), T).is_some());
    assert!(triangle_normal(a, b, Point::new(2.0, 0.0, 0.0), T).is_none());
    assert!(triangle_normal(a, a, a, T).is_none());
}

/// A ten millimetre square plate at `z = 0` moved by `at`, with the
/// inner wire `hole` builds into its model given the same move, and its
/// mesh's Euler characteristic and area.
fn plate_with(at: Vector, hole: impl Fn(&mut Model, Vector) -> Shape) -> (i64, f64) {
    use ogeom_algo::{make_face, make_polygon};
    let mut model = Model::new();
    let p = |x: f64, y: f64| Point::new(x, y, 0.0) + at;
    let outer = make_polygon(
        &mut model,
        &[p(0.0, 0.0), p(10.0, 0.0), p(10.0, 10.0), p(0.0, 10.0)],
        true,
        T,
    )
    .unwrap()
    .shape;
    let inner = hole(&mut model, at);
    let plane: SurfaceGeometry =
        ogeom_geom::PlaneSurface::new(ogeom_math::Plane::through(Point::ORIGIN + at, Direction::Z))
            .into();
    let face = make_face(&mut model, plane, &[outer, inner], T)
        .unwrap()
        .shape;
    ogeom_algo::build::trimmed_where_bare(&mut model, &face, T).unwrap();
    let mesh = triangulate_face(&model, &face, Deflection::default(), T).unwrap();
    let mut edges = ogeom_core::FastSet::default();
    let mut area = 0.0;
    for t in &mesh.triangles {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            edges.insert((a.min(b), a.max(b)));
        }
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        area += 0.5 * (b - a).cross(c - a).magnitude();
    }
    #[allow(clippy::cast_possible_wrap)]
    let euler = mesh.positions.len() as i64 - edges.len() as i64 + mesh.triangles.len() as i64;
    (euler, area)
}

#[test]
fn a_hole_thinner_than_a_micron_stays_a_hole() {
    // A slot two millimetres long and six tenths of a micron across: a
    // ring of four distinct vertices, which goes round rather than out
    // and back, so it is a hole however thin, and the plate meshes
    // with one hole in it.
    let (euler, area) = plate_with(Vector::ZERO, |model, _| {
        let p = |x: f64, y: f64| Point::new(x, y, 0.0);
        ogeom_algo::make_polygon(
            model,
            &[p(4.0, 5.0), p(4.0, 5.0006), p(6.0, 5.0006), p(6.0, 5.0)],
            true,
            T,
        )
        .unwrap()
        .shape
    });
    assert_eq!(euler, 0, "one hole: V - E + F is 1 - 1");
    assert_relative_eq!(area, 100.0 - 2.0 * 0.0006, epsilon = 1e-7);
}

#[test]
fn a_ring_walked_out_and_back_thinner_than_a_micron_is_a_slit() {
    // Out from one vertex to a second and a third along two lines, and
    // home through the same three along two arcs bulging six tenths of
    // a micron off them: every edge is answered by one walking it back,
    // and the ring is a few tenths of a micron wide on average. It is a
    // slit, and the plate meshes whole, up to 2e7 from the origin too.
    for offset in [0.0, 1.0e6, 1.0e7, 2.0e7] {
        let (euler, area) = slit_plate(Vector::new(offset, -0.7 * offset, 0.3 * offset));
        assert_eq!(euler, 1, "no hole at {offset:e}: V - E + F is 1");
        assert_relative_eq!(area, 100.0, epsilon = 1e-6);
    }
}

#[test]
fn a_small_round_hole_in_two_halves_stays_a_hole_far_from_the_origin() {
    // A hole five microns in radius and one four tenths of a micron in
    // radius, each circle cut into two halves between the same two
    // vertices: the wire walks back by its vertices, and the smaller
    // is under a micron wide. Both halves bound a round region whose
    // width is a sixth of its perimeter, not two sides lying along
    // each other, so the plate meshes with one hole in it up to 2e7
    // from the origin.
    for radius in [0.005, 0.0004] {
        for offset in [0.0, 1.0e6, 1.0e7, 2.0e7] {
            let at = Vector::new(offset, -0.7 * offset, 0.3 * offset);
            let (euler, _) = plate_with(at, |model, by| {
                use ogeom_algo::{make_edge_between, make_wire};
                let frame = ogeom_math::Frame::new(
                    Point::new(5.0, 5.0, 0.0) + by,
                    Direction::Z,
                    Direction::X,
                    T,
                )
                .unwrap();
                let circle = ogeom_math::Circle::new(frame, radius, T).unwrap();
                let ends = [
                    frame.origin() + frame.x().vector() * radius,
                    frame.origin() - frame.x().vector() * radius,
                ];
                let v: Vec<Shape> = ends
                    .iter()
                    .map(|q| model.add_vertex(ogeom_topo::VertexData::new(*q)))
                    .collect();
                let half = |model: &mut Model, range: (f64, f64), from: &Shape, to: &Shape| {
                    let curve: ogeom_geom::Curve = ogeom_geom::CircleCurve::new(circle).into();
                    make_edge_between(model, curve, range, from, to, T)
                        .unwrap()
                        .shape
                };
                let pi = core::f64::consts::PI;
                let edges = [
                    half(model, (0.0, pi), &v[0], &v[1]),
                    half(model, (pi, 2.0 * pi), &v[1], &v[0]),
                ];
                make_wire(model, &edges, T).unwrap().shape.reversed()
            });
            assert_eq!(
                euler, 0,
                "radius {radius}, one hole at {offset:e}: V - E + F is 1 - 1"
            );
        }
    }
}

#[test]
fn two_edges_lying_along_each_other_thinner_than_a_micron_are_a_slit() {
    // Out from one vertex to a second along a line two millimetres
    // long, home along an arc bulging six tenths of a micron off it:
    // two edges between the same two vertices, like a round hole cut
    // in two halves, but the ring is a ten-thousandth as wide as it is
    // long. It is a slit, and the plate meshes whole.
    let (euler, area) = plate_with(Vector::ZERO, |model, _| {
        use ogeom_algo::{make_edge_between, make_wire};
        use ogeom_geom::Curve3d as _;
        use ogeom_geom::fit::{Spacing, interpolate};
        let at = [Point::new(4.0, 5.0, 0.0), Point::new(6.0, 5.0, 0.0)];
        let v: Vec<Shape> = at
            .iter()
            .map(|q| model.add_vertex(ogeom_topo::VertexData::new(*q)))
            .collect();
        let line: ogeom_geom::Curve = ogeom_geom::LineCurve::segment(at[0], at[1], T)
            .unwrap()
            .into();
        let out = make_edge_between(model, line, (0.0, 2.0), &v[0], &v[1], T)
            .unwrap()
            .shape;
        let mid = at[0].midpoint(at[1]) + Vector::new(0.0, 0.0006, 0.0);
        let arc: ogeom_geom::Curve = interpolate(&[at[1], mid, at[0]], 2, Spacing::Centripetal, T)
            .unwrap()
            .into();
        let range = arc.domain();
        let back = make_edge_between(model, arc, range, &v[1], &v[0], T)
            .unwrap()
            .shape;
        make_wire(model, &[out, back], T).unwrap().shape
    });
    assert_eq!(euler, 1, "no hole: V - E + F is 1");
    // The plate's own area, to the rounding of a hundred square
    // millimetres summed over its triangles.
    assert_relative_eq!(area, 100.0, epsilon = 1e-6);
}

/// The plate of the test above with its slit, moved by `at`.
fn slit_plate(at: Vector) -> (i64, f64) {
    plate_with(at, |model, by| {
        use ogeom_algo::{make_edge_between, make_wire};
        use ogeom_geom::Curve3d as _;
        use ogeom_geom::fit::{Spacing, interpolate};
        let p = |x: f64, y: f64| Point::new(x, y, 0.0) + by;
        let at = [p(3.0, 5.0), p(5.0, 5.0), p(7.0, 5.0)];
        let v: Vec<Shape> = at
            .iter()
            .map(|q| model.add_vertex(ogeom_topo::VertexData::new(*q)))
            .collect();
        let mut edges = Vec::new();
        for i in 0..2 {
            let line: ogeom_geom::Curve = ogeom_geom::LineCurve::segment(at[i], at[i + 1], T)
                .unwrap()
                .into();
            let range = (0.0, at[i].distance(at[i + 1]));
            edges.push(
                make_edge_between(model, line, range, &v[i], &v[i + 1], T)
                    .unwrap()
                    .shape,
            );
        }
        for i in (0..2).rev() {
            let mid = at[i].midpoint(at[i + 1]) + Vector::new(0.0, 0.0006, 0.0);
            let arc: ogeom_geom::Curve =
                interpolate(&[at[i + 1], mid, at[i]], 2, Spacing::Centripetal, T)
                    .unwrap()
                    .into();
            let range = arc.domain();
            edges.push(
                make_edge_between(model, arc, range, &v[i + 1], &v[i], T)
                    .unwrap()
                    .shape,
            );
        }
        make_wire(model, &edges, T).unwrap().shape
    })
}

/// Edges drawn through a store of their samples are drawn as without
/// one: a face's rings and mesh read the same at two deflections asked in
/// turn, the coarser after the finer, so samples kept for one deflection
/// are never handed to the other.
#[test]
fn edges_drawn_through_kept_samples_draw_as_without() {
    let mut model = Model::new();
    let built = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 20.0, T).unwrap();
    let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    let fine = Deflection::curvature_only(0.001, 0.5).unwrap();
    let coarse = Deflection::curvature_only(0.1, 0.5).unwrap();
    let draw = |face: &Shape, deflection: Deflection| {
        (
            face_boundary_in_chart(&model, face, deflection, T).unwrap(),
            triangulate_face(&model, face, deflection, T).unwrap(),
        )
    };
    let samples = EdgeSamples::new(&model, T);
    for deflection in [fine, coarse] {
        for face in &faces {
            let kept = samples.scope(|| draw(face, deflection));
            let (rings, mesh) = draw(face, deflection);
            assert_eq!(kept.0, rings);
            assert_eq!(kept.1.positions, mesh.positions);
            assert_eq!(kept.1.triangles, mesh.triangles);
        }
    }
}
