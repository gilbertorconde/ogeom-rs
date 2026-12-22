//! Length and incidence oracles use only the emitted vertices and triangles.
#![allow(clippy::unwrap_used, reason = "test fixtures")]

use ogeom_core::{OgeomError, Tolerances};
use ogeom_geom::{
    BSpline2d, BSplineCurve, Circle2d, CircleCurve, ConeSurface, Curve, Curve3d, CylinderSurface,
    Line2d, LineCurve, PlaneSurface, SphereSurface, Surface, SurfaceGeometry, TorusSurface,
};
use ogeom_math::{
    Axis, Circle, Circle2, Cone, Cylinder, Direction, Frame, KnotVector, Plane, Point, Point2,
    Sphere, Torus, Transform, Vector,
};
use ogeom_mesh::{Deflection, discretize, triangulate, triangulate_face, triangulate_with_faces};
use ogeom_topo::{EdgeData, FaceData, Location, Model, Shape, Triangulation};
use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_4, PI, TAU};

const T: Tolerances = Tolerances::millimetres();

fn solids(model: &mut Model) -> [Shape; 3] {
    [
        ogeom_algo::make_box(model, Frame::WORLD, (4.0, 4.0, 4.0), T)
            .unwrap()
            .shape,
        ogeom_algo::make_cylinder(model, Frame::WORLD, 2.0, 5.0, T)
            .unwrap()
            .shape,
        ogeom_algo::make_sphere(model, Frame::WORLD, 2.0, T)
            .unwrap()
            .shape,
    ]
}

fn length(a: Point, b: Point) -> f64 {
    (a.x - b.x).hypot(a.y - b.y).hypot(a.z - b.z)
}

fn edges(mesh: &Triangulation, max: f64) -> BTreeMap<(u32, u32), usize> {
    let mut uses = BTreeMap::new();
    for &[a, b, c] in &mesh.triangles {
        for (i, j) in [(a, b), (b, c), (c, a)] {
            let d = length(mesh.positions[i as usize], mesh.positions[j as usize]);
            assert!(
                d > 0.0 && d <= max,
                "edge {i}-{j} has length {d}, maximum {max}"
            );
            *uses.entry((i.min(j), i.max(j))).or_default() += 1;
        }
    }
    uses
}

fn sized(max: f64) -> Deflection {
    Deflection {
        max_edge: Some(max),
        ..Deflection::default()
    }
}

fn check_box(model: &Model, shape: &Shape, max: f64) {
    let mesh = triangulate(model, shape, sized(max), T).unwrap();
    assert!(!mesh.triangles.is_empty());
    assert!(edges(&mesh, max).values().all(|&n| n == 2));
}

#[test]
fn rotated_and_scaled_boxes_are_sized_after_placement() {
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (4.0, 4.0, 4.0), T)
        .unwrap()
        .shape;
    for (placement, max) in [
        (Transform::rotation(Axis::Z, FRAC_PI_4), 1.0),
        (Transform::scaling(Point::ORIGIN, 0.3, T).unwrap(), 0.3),
    ] {
        let placed = block.located(Location::of(model.add_datum(placement)));
        check_box(&model, &placed, max);
    }
}

#[test]
fn tilted_box_at_an_offset_meets_the_inclusive_limit() {
    let mut model = Model::new();
    let frame = Frame::about(
        Point::new(17.3, -41.9, 88.1),
        Direction::new(Vector::new(1.0, 2.0, 3.0), T).unwrap(),
    );
    let block = ogeom_algo::make_box(&mut model, frame, (4.0, 4.0, 4.0), T)
        .unwrap()
        .shape;
    check_box(&model, &block, 1.0);
}

#[test]
fn attached_edge_obeys_the_limit_in_space() {
    let mut m = Model::new();
    let line = LineCurve::segment(Point::ORIGIN, Point::new(4.0, 0.0, 0.0), T).unwrap();
    let edge = ogeom_algo::make_edge(&mut m, line.into(), (0.0, 4.0), T)
        .unwrap()
        .shape;
    let scale = Transform::scaling(Point::ORIGIN, 0.3, T).unwrap();
    let edge = edge.located(Location::of(m.add_datum(scale)));
    ogeom_mesh::tessellate(&mut m, &edge, sized(0.3), T).unwrap();
    let (points, _) = ogeom_mesh::polyline_of(&m, &edge).unwrap();
    let world: Vec<_> = points.into_iter().map(|p| scale.apply(p)).collect();
    assert!(world.windows(2).all(|p| length(p[0], p[1]) <= 0.3));
    assert_eq!(
        world,
        ogeom_mesh::polyline_of_edge(&m, &edge, sized(0.3), T).unwrap()
    );
}

fn plane() -> SurfaceGeometry {
    PlaneSurface::new(Plane::new(Frame::WORLD)).into()
}

#[test]
fn a_shared_semicircle_has_one_discretization_across_face_scales() {
    let mut m = Model::new();
    let half = Location::of(m.add_datum(Transform::scaling(Point::ORIGIN, 0.5, T).unwrap()));
    let twice = Location::of(m.add_datum(Transform::scaling(Point::ORIGIN, 2.0, T).unwrap()));
    let arc = |m: &mut Model| {
        ogeom_algo::make_edge(
            m,
            CircleCurve::new(Circle::new(Frame::WORLD, 100.0, T).unwrap()).into(),
            (0.0, PI),
            T,
        )
        .unwrap()
        .shape
    };
    let line = |m: &mut Model, a: f64, b: f64| {
        let curve: Curve = LineCurve::segment(Point::new(a, 0.0, 0.0), Point::new(b, 0.0, 0.0), T)
            .unwrap()
            .into();
        let domain = curve.domain();
        ogeom_algo::make_edge(m, curve, domain, T).unwrap().shape
    };
    let shared = arc(&mut m);
    let ends = m.ordered_children_of(&shared).unwrap();
    let diameter =
        LineCurve::segment(Point::new(-100.0, 0.0, 0.0), Point::new(100.0, 0.0, 0.0), T).unwrap();
    let base =
        ogeom_algo::make_edge_between(&mut m, diameter.into(), (0.0, 200.0), &ends[1], &ends[0], T)
            .unwrap()
            .shape;
    let disc =
        ogeom_algo::make_face_with_pcurves(&mut m, plane(), &[vec![shared.clone(), base]], T)
            .unwrap()
            .shape;
    let sid = m.geometry_mut().add_surface(plane());
    let outer = arc(&mut m);
    let left = line(&mut m, -100.0, -50.0);
    let right = line(&mut m, 50.0, 100.0);
    for (edge, r, location) in [
        (&outer, 100.0, Location::identity()),
        (&shared, 50.0, half.clone()),
    ] {
        let pc = Circle2d::new(Circle2::centred(Point2::ORIGIN, r, T).unwrap());
        ogeom_algo::attach_pcurve(&mut m, edge, pc.into(), sid, location, (0.0, PI)).unwrap();
    }
    for (edge, x) in [(&left, -100.0), (&right, 50.0)] {
        let pc = Line2d::segment(Point2::new(x, 0.0), Point2::new(x + 50.0, 0.0), T).unwrap();
        ogeom_algo::attach_pcurve(
            &mut m,
            edge,
            pc.into(),
            sid,
            Location::identity(),
            (0.0, 50.0),
        )
        .unwrap();
    }
    let wire = m
        .add_wire(&[outer, left, shared.reversed().located(half), right])
        .unwrap();
    let annulus = m
        .add_face(FaceData::new(sid, Location::identity()), &[wire])
        .unwrap()
        .located(twice);
    let shell = ogeom_algo::make_shell(&mut m, &[disc, annulus])
        .unwrap()
        .shape;
    let settings = Deflection {
        chord: 0.3,
        angular: 1.0,
        ..sized(12.0)
    };
    let drawn = triangulate_with_faces(&m, &shell, settings, None, T).unwrap();
    let on_arc = |p: Point| (p.x.hypot(p.y) - 100.0).abs() <= T.confusion();
    let mut shared_count = 0;
    for ((i, j), count) in edges(&drawn.mesh, 12.0) {
        if [i, j]
            .into_iter()
            .all(|k| on_arc(drawn.mesh.positions[k as usize]))
        {
            assert_eq!(count, 2, "open side on shared arc");
            shared_count += 1;
        }
    }
    // The endpoints alone span a diameter.
    assert!(shared_count * 12 >= 200);
}

fn wound(surface: SurfaceGeometry, radius: f64, max: f64) -> Triangulation {
    let mut m = Model::new();
    let sid = m.geometry_mut().add_surface(surface);
    let circle = CircleCurve::new(Circle::new(Frame::WORLD, radius, T).unwrap());
    let rim = ogeom_algo::make_edge(&mut m, circle.into(), (0.0, TAU), T)
        .unwrap()
        .shape;
    let pc = Line2d::segment(Point2::ORIGIN, Point2::new(TAU, 0.0), T).unwrap();
    ogeom_algo::attach_pcurve(
        &mut m,
        &rim,
        pc.into(),
        sid,
        Location::identity(),
        (0.0, TAU),
    )
    .unwrap();
    let wire = m.add_wire(&[rim]).unwrap();
    let face = m
        .add_face(FaceData::new(sid, Location::identity()), &[wire])
        .unwrap();
    let mesh = triangulate(&m, &face, sized(max), T).unwrap();
    assert!(!mesh.triangles.is_empty());
    mesh
}

#[test]
fn wound_torus_pairs_the_sized_seam() {
    let surface = TorusSurface::new(Torus::new(Frame::WORLD, 10.0, 3.0, T).unwrap());
    let mesh = wound(surface.into(), 13.0, 2.0);
    assert!(edges(&mesh, 2.0).values().all(|&n| n == 2));
}

fn check_cap(mesh: Triangulation) {
    for ((i, j), n) in edges(&mesh, 2.0) {
        if n != 2 {
            assert_eq!(n, 1);
            assert!(
                [i, j]
                    .into_iter()
                    .all(|k| mesh.positions[k as usize].z.abs() <= T.confusion()),
                "only the equatorial rim may remain open"
            );
        }
    }
}

#[test]
fn wound_cone_sizes_both_apex_columns() {
    let angle = (1.0_f64 / 3.0).atan();
    let cone = Cone::new(Frame::WORLD, 10.0, angle, T).unwrap();
    let surface = ConeSurface::new(cone, (-10.0 / angle.sin(), 0.0)).unwrap();
    check_cap(wound(surface.into(), 10.0, 2.0));
}

#[test]
fn wound_dome_sizes_both_pole_columns() {
    let surface = SphereSurface::new(Sphere::new(Frame::WORLD, 20.0, T).unwrap());
    check_cap(wound(surface.into(), 20.0, 2.0));
}

fn circular_trim(m: &mut Model, surface: SurfaceGeometry, centre: Point2, r: f64) -> Shape {
    let p = surface.point_at(centre.x + r, centre.y, T).unwrap();
    let sid = m.geometry_mut().add_surface(surface);
    let v = ogeom_algo::make_vertex(m, p).shape;
    let edge = m.add_edge(EdgeData::new(), &[v.clone(), v]).unwrap();
    let pc = Circle2d::new(Circle2::centred(centre, r, T).unwrap());
    ogeom_algo::attach_pcurve(m, &edge, pc.into(), sid, Location::identity(), (0.0, TAU)).unwrap();
    let wire = m.add_wire(&[edge]).unwrap();
    m.add_face(FaceData::new(sid, Location::identity()), &[wire])
        .unwrap()
}

#[test]
fn ear_repair_respects_the_limit_on_a_cylindrical_patch() {
    let mut m = Model::new();
    let cylinder =
        CylinderSurface::new(Cylinder::new(Frame::WORLD, 10.0, T).unwrap(), (0.0, 10.0)).unwrap();
    let face = circular_trim(&mut m, cylinder.into(), Point2::new(1.5, 5.0), 1.0);
    for max in [1.0, 0.99] {
        let mesh = triangulate_face(&m, &face, sized(max), T).unwrap();
        assert!(!edges(&mesh, max).is_empty());
    }
}

#[test]
fn capped_pcurve_reports_unmet_chord() {
    let mut m = Model::new();
    let face = circular_trim(&mut m, plane(), Point2::ORIGIN, 10.0);
    // Even eight equal arcs have sag 10(1-cos(pi/8)), greater than 0.76.
    let settings = Deflection {
        chord: 1e-4,
        max_segments: 8,
        ..Deflection::default()
    };
    let mesh = triangulate_face(&m, &face, settings, T).unwrap();
    assert!(!mesh.deflection_met);
    assert!(
        ogeom_mesh::face_boundary_in_chart_met(&m, &face, settings, T)
            .unwrap()
            .is_none()
    );
}

#[test]
fn a_blocked_chart_span_does_not_stop_the_long_span() {
    let mut m = Model::new();
    let cylinder =
        CylinderSurface::new(Cylinder::new(Frame::WORLD, 10.0, T).unwrap(), (-20.0, 20.0)).unwrap();
    let sid = m.geometry_mut().add_surface(cylinder.into());
    let knots = KnotVector::new(vec![0.0, 0.0, 0.5, 1.0, 1.0], 1).unwrap();
    let curve = BSplineCurve::new(
        knots.clone(),
        [0.0, 0.2, 20.0].map(|z| Point::new(10.0, 0.0, z)).to_vec(),
        T,
    )
    .unwrap();
    let edge = ogeom_algo::make_edge(&mut m, curve.into(), (0.0, 1.0), T)
        .unwrap()
        .shape;
    // An imported chart can disagree with the edge curve. The first
    // span cannot halve, but a turn of 2.2 on the remaining span bows
    // 10(1-cos(1.1)) away from the chord and must still be refined.
    let pc = BSpline2d::new(
        knots,
        vec![
            Point2::ORIGIN,
            Point2::new(0.3, 0.2),
            Point2::new(2.5, 20.0),
        ],
        T,
    )
    .unwrap();
    ogeom_algo::attach_pcurve(
        &mut m,
        &edge,
        pc.into(),
        sid,
        Location::identity(),
        (0.0, 1.0),
    )
    .unwrap();
    let settings = Deflection {
        chord: 0.01,
        min_edge: Some(0.15),
        ..Deflection::default()
    };
    let points = ogeom_mesh::polyline_of_edge(&m, &edge, settings, T).unwrap();
    for pair in points.windows(2).skip(1) {
        let angle = (pair[1].z - pair[0].z) * 2.2 / 19.8;
        assert!(
            10.0 * (1.0 - (0.5 * angle).cos()) <= 3.0 * settings.chord,
            "chart repair allows three chords"
        );
    }
}

#[test]
fn thin_planar_diagonals_are_refined_if_the_triangle_is_kept() {
    let mut m = Model::new();
    let pts = [
        Point::ORIGIN,
        Point::new(10240.0, 0.0, 0.0),
        Point::new(10240.0, 1e-5, 0.0),
        Point::new(0.0, 1e-5, 0.0),
    ];
    let vs = pts.map(|p| ogeom_algo::make_vertex(&mut m, p).shape);
    let ring = (0..4)
        .map(|i| {
            let j = (i + 1) % 4;
            let c: Curve = LineCurve::segment(pts[i], pts[j], T).unwrap().into();
            let domain = c.domain();
            ogeom_algo::make_edge_between(&mut m, c, domain, &vs[i], &vs[j], T)
                .unwrap()
                .shape
        })
        .collect();
    let face = ogeom_algo::make_face_with_pcurves(&mut m, plane(), &[ring], T)
        .unwrap()
        .shape;
    let mesh = triangulate_face(&m, &face, sized(10.0), T).unwrap();
    assert!(!edges(&mesh, 10.0).is_empty());
}

#[test]
fn a_floor_that_collapses_a_sphere_is_refused() {
    let mut m = Model::new();
    let ball = ogeom_algo::make_sphere(&mut m, Frame::WORLD, 0.2, T)
        .unwrap()
        .shape;
    let settings = Deflection {
        min_edge: Some(0.5),
        chord: 0.01,
        ..Deflection::default()
    };
    let err = triangulate(&m, &ball, settings, T).unwrap_err();
    assert!(
        matches!(err, OgeomError::NotDone(_)) && err.to_string().contains("min_edge"),
        "{err}"
    );
}

#[test]
fn blocked_sizing_alternatives_do_not_spoil_a_planar_chord() {
    let mut m = Model::new();
    let block = ogeom_algo::make_box(&mut m, Frame::WORLD, (4.0, 4.0, 4.0), T)
        .unwrap()
        .shape;
    for min in [0.3, 0.45, 0.5, 0.6] {
        let options = Deflection {
            min_edge: Some(min),
            ..sized(1.0)
        };
        let mesh = triangulate(&m, &block, options, T).unwrap();
        assert!(mesh.deflection_met);
        assert!(edges(&mesh, 1.0).values().all(|&n| n == 2));
    }
}

#[test]
fn sized_faces_meet_across_rims_seams_and_poles() {
    let mut model = Model::new();
    for (index, shape) in solids(&mut model).iter().enumerate() {
        for max in [1.0, 0.35] {
            let settings = Deflection {
                max_edge: Some(max),
                ..Deflection::default()
            };
            let drawn = triangulate_with_faces(&model, shape, settings, None, T).unwrap();
            let uses = edges(&drawn.mesh, max);
            assert!(!uses.is_empty());
            assert!(
                uses.values().all(|&n| n == 2),
                "unpaired edge on solid {index}"
            );
            // Compare the raw face boundaries too: welding must not be what
            // makes adjacent faces agree about the points on a shared trim.
            let mut rims = BTreeMap::new();
            for (_, face) in &drawn.faces {
                let face = face.as_ref().unwrap();
                let key = |i: u32| {
                    let p = face.positions[i as usize];
                    [p.x, p.y, p.z].map(f64::to_bits)
                };
                for ((i, j), count) in edges(face, max) {
                    if count == 1 {
                        let (a, b) = (key(i), key(j));
                        *rims.entry((a.min(b), a.max(b))).or_insert(0) += 1;
                    }
                }
                if index == 0 {
                    // A triangle of longest side L covers at most sqrt(3)L²/4.
                    let area_bound = 3.0_f64.sqrt() * max * max / 4.0;
                    let n = u32::try_from(face.triangles.len()).unwrap();
                    assert!(f64::from(n) * area_bound >= 16.0);
                }
            }
            if index == 0 {
                assert!(rims.values().all(|&n| n == 2));
            } else if index == 1 {
                // Each circular rim meets the side and the corresponding cap.
                // The two chart copies of the axial seam need not be bitwise equal.
                let mut circular = 0;
                for ((a, b), count) in rims {
                    if a[2] == b[2] {
                        assert_eq!(count, 2);
                        circular += 1;
                    }
                }
                assert!(circular >= 2 * 4, "two rims, each spanning two diameters");
            } else {
                for z in [-2.0, 2.0] {
                    assert_eq!(drawn.mesh.positions.iter().filter(|p| p.z == z).count(), 1);
                }
            }
        }
    }
}

#[test]
fn the_floor_stops_bisection_and_reports_missed_deflection() {
    let circle: Curve = CircleCurve::new(Circle::new(Frame::WORLD, 2.0, T).unwrap()).into();
    let settings = Deflection {
        min_edge: Some(1.0),
        max_edge: Some(2.0),
        chord: 0.001,
        ..Deflection::default()
    };
    let line = discretize(&circle, circle.domain(), settings, T).unwrap();
    // An inscribed octagon has side 4 sin(pi/8) > 1, the next bisection
    // gives 4 sin(pi/16) < 1. Its sag 2(1-cos(pi/8)) exceeds the chord.
    assert_eq!(line.segment_count(), 8);
    assert!(!line.deflection_met);
    for p in line.points.windows(2) {
        assert!((1.0..=2.0).contains(&length(p[0], p[1])));
    }
    let mut model = Model::new();
    let cylinder = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 2.0, 5.0, T).unwrap();
    let mesh = triangulate(
        &model,
        &cylinder.shape,
        Deflection {
            max_edge: None,
            ..settings
        },
        T,
    )
    .unwrap();
    assert!(!mesh.deflection_met);
    assert!(edges(&mesh, f64::INFINITY).values().all(|&n| n == 2));
}

#[test]
fn invalid_bounds_and_blocked_hard_limits_are_named() {
    let mut model = Model::new();
    let cube = ogeom_algo::make_box(&mut model, Frame::WORLD, (4.0, 4.0, 4.0), T).unwrap();
    let refuse = |min_edge, max_edge, name| {
        let settings = Deflection {
            min_edge,
            max_edge,
            ..Deflection::default()
        };
        let error = triangulate(&model, &cube.shape, settings, T).unwrap_err();
        assert!(
            matches!(error, OgeomError::Construction(_)) && error.to_string().contains(name),
            "{error}"
        );
    };
    for bad in [f64::NAN, f64::INFINITY, 0.0, -1.0] {
        refuse(Some(bad), None, "min_edge");
        refuse(None, Some(bad), "max_edge");
    }
    refuse(Some(2.0), Some(1.0), "min_edge");
    let line: Curve = LineCurve::segment(Point::ORIGIN, Point::new(4.0, 0.0, 0.0), T)
        .unwrap()
        .into();
    for settings in [
        Deflection {
            max_edge: Some(1.0),
            max_segments: 2,
            ..Deflection::default()
        },
        Deflection {
            min_edge: Some(1.5),
            max_edge: Some(1.5),
            ..Deflection::default()
        },
    ] {
        let err = discretize(&line, line.domain(), settings, T).unwrap_err();
        assert!(
            matches!(err, OgeomError::NotDone(_)) && err.to_string().contains("max_edge"),
            "{err}"
        );
    }
}

/// Bit snapshot of the unsized meshes. Transcendental functions contributing
/// to the cylinder and sphere can round differently on other platforms.
#[cfg(all(target_os = "linux", target_arch = "x86_64", target_env = "gnu"))]
#[test]
fn default_mesh_buffers_match_the_unsized_snapshot() {
    let mut model = Model::new();
    let expected = [0xffa146f4e455c4a2, 0xfb42a02d9ee5e556, 0x40e02aeb8daf5bcb];
    for (shape, snapshot) in solids(&mut model).into_iter().zip(expected) {
        let mesh = triangulate(&model, &shape, Deflection::default(), T).unwrap();
        let mut hash = 0xcbf29ce484222325_u64;
        let mut add = |x: u64| hash = (hash ^ x).wrapping_mul(0x100000001b3);
        for p in &mesh.positions {
            [p.x, p.y, p.z]
                .map(f64::to_bits)
                .into_iter()
                .for_each(&mut add);
        }
        for n in mesh
            .normals
            .iter()
            .chain(mesh.corner_normals.iter().flatten())
        {
            [n.x, n.y, n.z]
                .map(f64::to_bits)
                .into_iter()
                .for_each(&mut add);
        }
        #[allow(
            deprecated,
            reason = "the snapshot covers the legacy vertex buffer too"
        )]
        for &(u, v) in mesh
            .parameters
            .iter()
            .chain(mesh.corner_parameters.iter().flatten())
        {
            add(u.to_bits());
            add(v.to_bits());
        }
        for &i in mesh.triangles.iter().flatten() {
            add(u64::from(i));
        }
        add(u64::from(mesh.deflection_met));
        assert!(mesh.findings.is_empty());
        assert_eq!(hash, snapshot);
    }
}

/// The smallest bisection count `n = 2^k`, from `min_segments = 2`, whose
/// equal arcs of a circle of radius `r` sag no more than `chord`:
/// `r (1 - cos(pi / n)) <= chord`.
fn bisected_arcs(r: f64, chord: f64) -> usize {
    let mut n = 2_u32;
    while r * (1.0 - (PI / f64::from(n)).cos()) > chord {
        n *= 2;
    }
    usize::try_from(n).unwrap()
}

/// Border edges (used by one triangle) of a single face's mesh.
fn border(mesh: &Triangulation) -> Vec<(Point, Point)> {
    edges(mesh, f64::INFINITY)
        .into_iter()
        .filter(|&(_, n)| n == 1)
        .map(|((i, j), _)| (mesh.positions[i as usize], mesh.positions[j as usize]))
        .collect()
}

fn scaled(m: &mut Model, shape: &Shape, factor: f64) -> Shape {
    shape.located(Location::of(
        m.add_datum(Transform::scaling(Point::ORIGIN, factor, T).unwrap()),
    ))
}

#[test]
fn unsized_pcurve_only_circles_keep_the_chord_where_the_face_stands() {
    let mut m = Model::new();
    let disc = circular_trim(&mut m, plane(), Point2::ORIGIN, 10.0);
    for factor in [5.0, 0.1] {
        let placed = scaled(&mut m, &disc, factor);
        let mesh = triangulate_face(&m, &placed, Deflection::default(), T).unwrap();
        let r = 10.0 * factor;
        let rim = border(&mesh);
        // Bisected from the pcurve's own parameters, exactly the count the
        // world chord needs: not the chord divided by the scale twice.
        assert_eq!(rim.len(), bisected_arcs(r, 0.1), "scale {factor}");
        assert!(mesh.deflection_met);
        for (a, b) in rim {
            let half = 0.5 * length(a, b);
            let sag = r - (r * r - half * half).sqrt();
            assert!(sag <= 0.1 + 1e-12, "sagitta {sag} at scale {factor}");
        }
    }
}

#[test]
fn a_floor_under_a_loose_ceiling_reports_the_missed_angle() {
    let mut m = Model::new();
    let ball = ogeom_algo::make_sphere(&mut m, Frame::WORLD, 10.0, T)
        .unwrap()
        .shape;
    // A chord of 1 on a radius of 10 allows a turn of 2 acos(0.9) = 0.90
    // per segment: the angle alone asks for the points the floor drops.
    for max_edge in [None, Some(1000.0)] {
        let settings = Deflection {
            chord: 1.0,
            angular: 0.28,
            min_edge: Some(1.5),
            max_edge,
            ..Deflection::default()
        };
        let mesh = triangulate(&m, &ball, settings, T).unwrap();
        assert!(!mesh.deflection_met, "max_edge {max_edge:?}");
    }
}

/// A planar quadrilateral face on `corners`, in the plane of `frame`.
fn quad(m: &mut Model, frame: Frame, corners: [&Shape; 4]) -> Shape {
    let at = |m: &Model, v: &Shape| m.node(v).unwrap().data().as_vertex().unwrap().point;
    let ring = (0..4)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            let c: Curve = LineCurve::segment(at(m, a), at(m, b), T).unwrap().into();
            let domain = c.domain();
            ogeom_algo::make_edge_between(m, c, domain, a, b, T)
                .unwrap()
                .shape
        })
        .collect();
    let surface = PlaneSurface::new(Plane::new(frame)).into();
    ogeom_algo::make_face_with_pcurves(m, surface, &[ring], T)
        .unwrap()
        .shape
}

fn triangle(m: &mut Model, corners: [(f64, f64); 3]) -> Shape {
    let v = corners.map(|(x, y)| ogeom_algo::make_vertex(m, Point::new(x, y, 0.0)).shape);
    let at = |m: &Model, v: &Shape| m.node(v).unwrap().data().as_vertex().unwrap().point;
    let ring = (0..3)
        .map(|i| {
            let (a, b) = (&v[i], &v[(i + 1) % 3]);
            let c: Curve = LineCurve::segment(at(m, a), at(m, b), T).unwrap().into();
            let domain = c.domain();
            ogeom_algo::make_edge_between(m, c, domain, a, b, T)
                .unwrap()
                .shape
        })
        .collect();
    ogeom_algo::make_face_with_pcurves(m, plane(), &[ring], T)
        .unwrap()
        .shape
}

fn area(mesh: &Triangulation) -> f64 {
    mesh.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            0.5 * (b - a).cross(c - a).magnitude()
        })
        .sum()
}

#[test]
fn a_single_sized_face_keeps_its_border() {
    for (side, chord, max, tolerance) in [
        (0.05, 0.1, 0.005, None),
        (1.0, 10.0, 0.25, None),
        (1.0, 0.1, 0.25, Some(0.5)),
    ] {
        let mut m = Model::new();
        let corners = [(0.0, 0.0), (side, 0.0), (side, side), (0.0, side)].map(|(x, y)| {
            let p = Point::new(x, y, 0.0);
            match tolerance {
                Some(t) if x == 0.0 && y == 0.0 => {
                    m.add_vertex(ogeom_topo::VertexData::with_tolerance(p, t).unwrap())
                }
                _ => ogeom_algo::make_vertex(&mut m, p).shape,
            }
        });
        let face = quad(&mut m, Frame::WORLD, [0, 1, 2, 3].map(|i| &corners[i]));
        let settings = Deflection {
            chord,
            ..sized(max)
        };
        let alone = triangulate_face(&m, &face, settings, T).unwrap();
        let mesh = triangulate(&m, &face, settings, T).unwrap();
        assert_eq!(mesh.triangles.len(), alone.triangles.len(), "side {side}");
        assert!(edges(&mesh, max).values().all(|&n| n <= 2));
        // The triangles tile the square exactly once.
        assert!((area(&mesh) - side * side).abs() <= 1e-12 * side * side);
    }
}

#[test]
fn an_open_sized_shell_welds_only_across_faces() {
    for chord in [0.1, 10.0] {
        let mut m = Model::new();
        let v = [
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (1.0, 1.0, 0.0),
            (0.0, 1.0, 0.0),
            (1.0, 0.0, 1.0),
            (0.0, 0.0, 1.0),
        ]
        .map(|(x, y, z)| ogeom_algo::make_vertex(&mut m, Point::new(x, y, z)).shape);
        let floor = quad(&mut m, Frame::WORLD, [&v[0], &v[1], &v[2], &v[3]]);
        let wall_frame = Frame::about(
            Point::ORIGIN,
            Direction::new(Vector::new(0.0, -1.0, 0.0), T).unwrap(),
        );
        let wall = quad(&mut m, wall_frame, [&v[1], &v[0], &v[5], &v[4]]);
        let shell = ogeom_algo::make_shell(&mut m, &[floor, wall])
            .unwrap()
            .shape;
        let settings = Deflection {
            chord,
            ..sized(0.25)
        };
        let mesh = triangulate(&m, &shell, settings, T).unwrap();
        let uses = edges(&mesh, 0.25);
        assert!((area(&mesh) - 2.0).abs() <= 1e-12, "chord {chord}");
        let mut fold = 0;
        for ((i, j), n) in uses {
            let (a, b) = (mesh.positions[i as usize], mesh.positions[j as usize]);
            let on_fold = [a, b].iter().all(|p| p.y == 0.0 && p.z == 0.0);
            if on_fold {
                assert_eq!(n, 2, "the shared edge is closed");
                fold += 1;
            } else {
                assert!(n <= 2);
            }
        }
        assert!(fold >= 4, "a unit edge in quarter steps");
    }
}

#[test]
fn a_refused_tessellation_leaves_the_model_as_it_was() {
    let mut m = Model::new();
    let block = ogeom_algo::make_box(&mut m, Frame::WORLD, (4.0, 4.0, 4.0), T)
        .unwrap()
        .shape;
    ogeom_mesh::tessellate(&mut m, &block, Deflection::default(), T).unwrap();
    let twice = scaled(&mut m, &block, 2.0);
    let both = ogeom_algo::make_compound(&mut m, &[block, twice])
        .unwrap()
        .shape;
    let before = format!("{m:?}");
    let err = ogeom_mesh::tessellate(&mut m, &both, sized(1.0), T).unwrap_err();
    assert!(
        matches!(err, OgeomError::NotDone(_)) && err.to_string().contains("polylines"),
        "{err}"
    );
    assert_eq!(format!("{m:?}"), before);
}

#[test]
fn lengths_compare_without_squaring_out_of_range() {
    // Straight degree-one splines over [0, 1]: every bisected point is a
    // dyadic blend of the ends and exact, so only the length comparisons
    // can go wrong. The parameters stay at the tolerances' scale.
    let knots = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap();
    for unit in [2.0_f64.powi(-700), 2.0_f64.powi(700), 1.0] {
        let planar: ogeom_geom::PlanarCurve = BSpline2d::new(
            knots.clone(),
            vec![Point2::ORIGIN, Point2::new(2.0 * unit, 0.0)],
            T,
        )
        .unwrap()
        .into();
        let settings = Deflection {
            chord: unit,
            max_edge: Some(unit),
            ..Deflection::default()
        };
        let (points, _) = ogeom_mesh::discretize_planar(&planar, (0.0, 1.0), settings, T).unwrap();
        assert_eq!(points.len(), 3, "unit {unit:e}");
        let line: Curve = BSplineCurve::new(
            knots.clone(),
            vec![Point::ORIGIN, Point::new(4.0 * unit, 0.0, 0.0)],
            T,
        )
        .unwrap()
        .into();
        let settings = Deflection {
            chord: unit,
            min_edge: Some(0.5 * unit),
            max_edge: Some(unit),
            ..Deflection::default()
        };
        let drawn = discretize(&line, line.domain(), settings, T).unwrap();
        assert_eq!(drawn.segment_count(), 4, "unit {unit:e}");
    }
}

#[test]
fn chart_refinement_reads_the_placed_face() {
    let mut m = Model::new();
    let disc = circular_trim(&mut m, plane(), Point2::ORIGIN, 10.0);
    let placed = scaled(&mut m, &disc, 0.1);
    // A placed radius of 1: the world chord alone decides the count.
    let settings = Deflection {
        chord: 0.01,
        ..sized(1000.0)
    };
    let rings = ogeom_mesh::face_boundary_in_chart(&m, &placed, settings, T).unwrap();
    assert_eq!(rings[0].len(), bisected_arcs(1.0, 0.01));
    // A floor of 0.5 stops at the octagon, sides 2 sin(pi/8) > 0.5; the
    // next halving would give 2 sin(pi/16) < 0.5.
    let settings = Deflection {
        chord: 1e-3,
        min_edge: Some(0.5),
        ..Deflection::default()
    };
    let rings = ogeom_mesh::face_boundary_in_chart(&m, &placed, settings, T).unwrap();
    let ring = &rings[0];
    assert_eq!(ring.len(), 8);
    for i in 0..ring.len() {
        let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
        let side = 0.1 * (a.x - b.x).hypot(a.y - b.y);
        assert!(side >= 0.5, "side {side}");
    }
    assert!(
        ogeom_mesh::face_boundary_in_chart_met(&m, &placed, settings, T)
            .unwrap()
            .is_none()
    );
}

/// A circle of radius 10 on the plane, bounded by one vertex standing 0.2
/// off its start along the tangent, with `tolerance`, placed by `at`.
fn off_vertex_disc(m: &mut Model, tolerance: f64, at: Option<Transform>) -> Shape {
    let off = Point::new(10.0, -0.2, 0.0);
    let vertex = match at {
        Some(t) => {
            let local = t.inverse().unwrap().apply(off);
            m.add_vertex(ogeom_topo::VertexData::with_tolerance(local, tolerance).unwrap())
                .located(Location::of(m.add_datum(t)))
        }
        None => m.add_vertex(ogeom_topo::VertexData::with_tolerance(off, tolerance).unwrap()),
    };
    let sid = m.geometry_mut().add_surface(plane());
    let edge = m
        .add_edge(EdgeData::new(), &[vertex.clone(), vertex])
        .unwrap();
    let pc = Circle2d::new(Circle2::centred(Point2::ORIGIN, 10.0, T).unwrap());
    ogeom_algo::attach_pcurve(m, &edge, pc.into(), sid, Location::identity(), (0.0, TAU)).unwrap();
    let wire = m.add_wire(&[edge]).unwrap();
    m.add_face(FaceData::new(sid, Location::identity()), &[wire])
        .unwrap()
}

#[test]
fn a_snapped_pcurve_end_is_refined_to_the_ceiling() {
    let mut m = Model::new();
    let face = off_vertex_disc(&mut m, 0.25, None);
    // A chord of 1 asks for 8 arcs; a ceiling of 4 for 16, sides
    // 20 sin(pi/16) = 3.90. The vertex lengthens the first to 4.10.
    let settings = Deflection {
        chord: 1.0,
        ..sized(4.0)
    };
    let mesh = triangulate_face(&m, &face, settings, T).unwrap();
    assert!(!edges(&mesh, 4.0).is_empty());
    assert!(
        mesh.positions
            .iter()
            .any(|p| *p == Point::new(10.0, -0.2, 0.0))
    );
}

#[test]
fn pcurve_ends_snap_to_their_placed_vertex_within_its_tolerance() {
    let mut m = Model::new();
    let near = |mesh: &Triangulation, within: f64| {
        mesh.positions
            .iter()
            .all(|p| (p.x.hypot(p.y) - 10.0).abs() <= within)
    };
    // Placed: the vertex is where its location puts it, inside its
    // tolerance of the pcurve's end, and the face is drawn to it.
    let shift = Transform::translation(Vector::new(3.0, -4.0, 0.0));
    let face = off_vertex_disc(&mut m, 0.25, Some(shift));
    let mesh = triangulate_face(&m, &face, Deflection::default(), T).unwrap();
    assert!(near(&mesh, 0.25));
    assert!(
        mesh.positions
            .iter()
            .any(|p| p.distance(Point::new(10.0, -0.2, 0.0)) <= 1e-12)
    );
    // Beyond its tolerance the vertex does not describe the curve's end.
    let face = off_vertex_disc(&mut m, 1e-7, None);
    let mesh = triangulate_face(&m, &face, Deflection::default(), T).unwrap();
    assert!(near(&mesh, 1e-9));
}

#[test]
fn a_floor_that_blocks_nothing_keeps_the_verdict() {
    let mut m = Model::new();
    let ball = ogeom_algo::make_sphere(&mut m, Frame::WORLD, 2.0, T)
        .unwrap()
        .shape;
    let ring = ogeom_algo::make_torus(&mut m, Frame::WORLD, 10.0, 3.0, T)
        .unwrap()
        .shape;
    let rod = ogeom_algo::make_cylinder(&mut m, Frame::WORLD, 0.1, 1.0, T)
        .unwrap()
        .shape;
    for (shape, chord, angular) in [(ball, 1.0, 0.5), (ring, 10.0, 0.5), (rod, 0.1, 0.1)] {
        let plain = Deflection {
            chord,
            angular,
            ..Deflection::default()
        };
        let floored = Deflection {
            min_edge: Some(1e-9),
            ..plain
        };
        let a = triangulate(&m, &shape, plain, T).unwrap();
        let b = triangulate(&m, &shape, floored, T).unwrap();
        assert_eq!(a.positions, b.positions, "chord {chord}");
        assert_eq!(a.triangles, b.triangles, "chord {chord}");
        assert_eq!(a.deflection_met, b.deflection_met, "chord {chord}");
    }
}

/// Vertices at `corners`, each with `tolerance`.
fn loose_vertices<const N: usize>(
    m: &mut Model,
    corners: [(f64, f64, f64); N],
    tolerance: Option<f64>,
) -> [Shape; N] {
    corners.map(|(x, y, z)| {
        let p = Point::new(x, y, z);
        match tolerance {
            Some(t) => m.add_vertex(ogeom_topo::VertexData::with_tolerance(p, t).unwrap()),
            None => ogeom_algo::make_vertex(m, p).shape,
        }
    })
}

#[test]
fn welding_faces_apart_keeps_to_the_ceiling() {
    // The top and bottom of a 1 x 1 x 0.15 box, every vertex loose by 0.5:
    // the weld reaches across the gap, and any merge there stretches an
    // edge to at least 0.15.
    let mut m = Model::new();
    let v = loose_vertices(
        &mut m,
        [
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (1.0, 1.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 0.15),
            (1.0, 0.0, 0.15),
            (1.0, 1.0, 0.15),
            (0.0, 1.0, 0.15),
        ],
        Some(0.5),
    );
    let bottom = quad(&mut m, Frame::WORLD, [&v[0], &v[1], &v[2], &v[3]]);
    let up = Frame::about(
        Point::new(0.0, 0.0, 0.15),
        Direction::new(Vector::new(0.0, 0.0, 1.0), T).unwrap(),
    );
    let top = quad(&mut m, up, [&v[4], &v[5], &v[6], &v[7]]);
    let both = ogeom_algo::make_compound(&mut m, &[bottom.clone(), top.clone()])
        .unwrap()
        .shape;
    let settings = Deflection {
        chord: 0.1,
        ..sized(0.1)
    };
    let mesh = triangulate(&m, &both, settings, T).unwrap();
    assert!(edges(&mesh, 0.1).values().all(|&n| n <= 2));
    assert!((area(&mesh) - 2.0).abs() <= 1e-12);
    let alone: usize = [bottom, top]
        .iter()
        .map(|f| {
            triangulate_face(&m, f, settings, T)
                .unwrap()
                .triangles
                .len()
        })
        .sum();
    assert_eq!(mesh.triangles.len(), alone);
}

#[test]
fn a_thin_hole_too_long_to_fan_stays_open() {
    // Four mitred faces round a 1 x 0.02 slit: a hole narrower than the
    // chord, which a fan from one corner closes only with edges the
    // length of the slit.
    let mut m = Model::new();
    let v = loose_vertices(
        &mut m,
        [
            (-1.0, -0.5, 0.0),
            (1.0, -0.5, 0.0),
            (1.0, 0.5, 0.0),
            (-1.0, 0.5, 0.0),
            (-0.5, -0.01, 0.0),
            (0.5, -0.01, 0.0),
            (0.5, 0.01, 0.0),
            (-0.5, 0.01, 0.0),
        ],
        None,
    );
    let faces: Vec<Shape> = (0..4)
        .map(|i| {
            let j = (i + 1) % 4;
            quad(&mut m, Frame::WORLD, [&v[i], &v[j], &v[4 + j], &v[4 + i]])
        })
        .collect();
    let frame = ogeom_algo::make_compound(&mut m, &faces).unwrap().shape;
    let settings = Deflection {
        chord: 0.1,
        ..sized(0.1)
    };
    let mesh = triangulate(&m, &frame, settings, T).unwrap();
    let uses = edges(&mesh, 0.1);
    assert!(uses.values().all(|&n| n <= 2));
    assert!(
        (area(&mesh) - (2.0 - 0.02)).abs() <= 1e-12,
        "{}",
        area(&mesh)
    );
    // The slit's own border is still open.
    let open = uses
        .iter()
        .filter(|&(&(i, j), &n)| {
            let (a, b) = (mesh.positions[i as usize], mesh.positions[j as usize]);
            n == 1 && a.y.abs() == 0.01 && b.y.abs() == 0.01
        })
        .count();
    assert!(open >= 20, "{open}");
}

/// The points of every ring.
fn ring_points(rings: &[Vec<Point2>]) -> usize {
    rings.iter().map(Vec::len).sum()
}

/// Unsized, a face's rings keep to the chord in its own frame: callers
/// measure a ring's sag against the chord on the unplaced surface, so the
/// rings of a face placed with a scale are its unplaced rings. Sized, they
/// keep to the chord where the face stands, at the points
/// `triangulate_face` draws its border, as unsized `triangulate_face` does.
#[test]
fn unsized_rings_keep_the_chord_in_the_faces_own_frame() {
    let mut m = Model::new();
    let disc = circular_trim(&mut m, plane(), Point2::ORIGIN, 10.0);
    let rod = ogeom_algo::make_cylinder(&mut m, Frame::WORLD, 10.0, 4.0, T)
        .unwrap()
        .shape;
    let cap = |m: &Model, rod: &Shape| {
        ogeom_topo::explore(
            m,
            rod,
            ogeom_topo::Filter::OfType(ogeom_topo::ShapeType::Face),
        )
        .unwrap()
        .into_iter()
        .find(|f| {
            let data = m.node(f).unwrap().data().as_face().unwrap().surface;
            matches!(
                m.geometry().surface(data).unwrap().kind(),
                ogeom_geom::SurfaceKind::Plane
            )
        })
        .unwrap()
    };
    let own = Deflection::default();
    for factor in [5.0, 0.1] {
        let placed_rod = scaled(&mut m, &rod, factor);
        let faces = [
            (disc.clone(), scaled(&mut m, &disc, factor)),
            (cap(&m, &rod), cap(&m, &placed_rod)),
        ];
        for (unplaced, face) in faces {
            let wire = ogeom_topo::explore(
                &m,
                &face,
                ogeom_topo::Filter::OfType(ogeom_topo::ShapeType::Wire),
            )
            .unwrap()
            .remove(0);
            let at = format!("scale {factor}");
            let rings = ogeom_mesh::face_boundary(&m, &unplaced, own, T).unwrap();
            assert_eq!(
                ogeom_mesh::face_boundary(&m, &face, own, T).unwrap(),
                rings,
                "{at}"
            );
            let rings = ogeom_mesh::face_boundary_in_chart(&m, &unplaced, own, T).unwrap();
            assert_eq!(
                ogeom_mesh::face_boundary_in_chart(&m, &face, own, T).unwrap(),
                rings,
                "{at}"
            );
            assert_eq!(
                ogeom_mesh::face_boundary_in_chart_met(&m, &face, own, T).unwrap(),
                Some(rings.clone()),
                "{at}"
            );
            assert_eq!(
                ogeom_mesh::open_chart_ring(&m, &face, &wire, true, own, T).unwrap(),
                Some(rings[0].clone()),
                "{at}"
            );
            let settings = sized(1e6);
            let want = border(&triangulate_face(&m, &face, own, T).unwrap()).len();
            let rings = ogeom_mesh::face_boundary(&m, &face, settings, T).unwrap();
            assert_eq!(ring_points(&rings), want, "{at}");
            let rings = ogeom_mesh::face_boundary_in_chart(&m, &face, settings, T).unwrap();
            assert_eq!(ring_points(&rings), want, "{at}");
            let rings = ogeom_mesh::face_boundary_in_chart_met(&m, &face, settings, T)
                .unwrap()
                .unwrap();
            assert_eq!(ring_points(&rings), want, "{at}");
            let ring = ogeom_mesh::open_chart_ring(&m, &face, &wire, true, settings, T)
                .unwrap()
                .unwrap();
            assert_eq!(ring.len(), want, "{at}");
        }
    }
}

/// Two triangles a hair apart, 5e-8 between a corner of one at
/// `(1 + 5e-8, 0)` and a corner of the other at `(1, 0)`, inside the
/// confusion distance. Moved onto the first, the second's corner would
/// stretch its side from the origin to 1 + 5e-8, past a ceiling of 1, so
/// the two stay apart; no side of either is longer than 1 as drawn.
#[test]
fn joining_faces_within_confusion_keeps_to_the_ceiling() {
    let mut m = Model::new();
    let right = triangle(&mut m, [(1.0 + 5e-8, 0.0), (2.0, 0.0), (1.5, 0.5)]);
    let left = triangle(&mut m, [(0.0, 0.0), (1.0, 0.0), (0.5, 0.5)]);
    let both = ogeom_algo::make_compound(&mut m, &[right, left])
        .unwrap()
        .shape;
    let mesh = triangulate(&m, &both, sized(1.0), T).unwrap();
    assert_eq!(mesh.triangles.len(), 2);
    let far = Point::new(1.0 + 5e-8, 0.0, 0.0);
    for t in &mesh.triangles {
        let corners = t.map(|i| mesh.positions[i as usize]);
        assert!(
            !(corners.contains(&Point::ORIGIN) && corners.contains(&far)),
            "{corners:?}"
        );
    }
}

/// A lone triangle with sides 5e-8 and 2.5e-8 sqrt(2) twice, under the
/// confusion distance, placed at a millionth: sized, it keeps the triangle
/// `triangulate_face` draws, of area 0.5 * 5e-8 * 2.5e-8, where joining
/// its corners within the confusion distance would fold it away.
#[test]
fn a_lone_face_under_the_confusion_distance_is_kept() {
    let mut m = Model::new();
    let face = triangle(&mut m, [(0.0, 0.0), (0.05, 0.0), (0.025, 0.025)]);
    let tiny = scaled(&mut m, &face, 1e-6);
    for min_edge in [None, Some(1e-9)] {
        let settings = Deflection {
            chord: 1e-9,
            min_edge,
            max_edge: Some(5e-8),
            ..Deflection::default()
        };
        let alone = triangulate_face(&m, &tiny, settings, T).unwrap();
        let mesh = triangulate(&m, &tiny, settings, T).unwrap();
        assert_eq!(mesh.triangles.len(), 1, "{min_edge:?}");
        assert_eq!(mesh.positions, alone.positions, "{min_edge:?}");
        let want = 0.5 * 5e-8 * 2.5e-8;
        assert!((area(&mesh) - want).abs() <= 1e-9 * want, "{min_edge:?}");
    }
}

/// The side of a drum of radius 10 and height 0.5, at a chord of 0.1: each
/// rim is 32 arcs (16 sag 10 (1 - cos(pi / 16)) = 0.19), and the side is the
/// band of 64 triangles between them, straight along the drum, with no
/// row inside. A floor of 0.4 would drop a middle row's points 0.25 from
/// each rim, but nothing asks for that row: a ceiling of 10, which every
/// side keeps, leaves the band and its verdict as they are without one.
#[test]
fn a_ceiling_adds_no_row_to_a_short_drum() {
    let mut m = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut m, Frame::WORLD, 10.0, 0.5, T)
        .unwrap()
        .shape;
    let side = ogeom_topo::explore(
        &m,
        &drum,
        ogeom_topo::Filter::OfType(ogeom_topo::ShapeType::Face),
    )
    .unwrap()
    .into_iter()
    .find(|f| {
        let surface = m.node(f).unwrap().data().as_face().unwrap().surface;
        matches!(
            m.geometry().surface(surface).unwrap().kind(),
            ogeom_geom::SurfaceKind::Cylinder
        )
    })
    .unwrap();
    let floor = Deflection {
        chord: 0.1,
        angular: 0.5,
        min_edge: Some(0.4),
        ..Deflection::default()
    };
    let without = triangulate_face(&m, &side, floor, T).unwrap();
    assert_eq!(without.triangles.len(), 2 * bisected_arcs(10.0, 0.1));
    assert_eq!(without.triangles.len(), 64);
    assert!(without.deflection_met);
    let ceiling = Deflection {
        max_edge: Some(10.0),
        ..floor
    };
    let mesh = triangulate_face(&m, &side, ceiling, T).unwrap();
    assert!(mesh.deflection_met);
    assert_eq!(mesh.positions, without.positions);
    assert_eq!(mesh.triangles, without.triangles);
}

/// A half cylinder of radius 1, `u` over `0..PI` and `v` over `0..1`,
/// bounded by pcurves alone: no edge has a curve in space.
fn bare_half_cylinder(m: &mut Model) -> Shape {
    let surface: SurfaceGeometry =
        CylinderSurface::new(Cylinder::new(Frame::WORLD, 1.0, T).unwrap(), (0.0, 1.0))
            .unwrap()
            .into();
    let sid = m.geometry_mut().add_surface(surface);
    let corners = [
        Point2::new(0.0, 0.0),
        Point2::new(PI, 0.0),
        Point2::new(PI, 1.0),
        Point2::new(0.0, 1.0),
    ];
    let mut sides = Vec::with_capacity(4);
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let line = Line2d::segment(a, b, T).unwrap();
        let edge = m.add_edge(EdgeData::new(), &[]).unwrap();
        ogeom_algo::attach_pcurve(
            m,
            &edge,
            line.into(),
            sid,
            Location::identity(),
            (0.0, (b - a).magnitude()),
        )
        .unwrap();
        sides.push(edge);
    }
    let wire = m.add_wire(&sides).unwrap();
    m.add_face(FaceData::new(sid, Location::identity()), &[wire])
        .unwrap()
}

/// A floor of 0.5 on a radius of 1 drops every column an angle of 0.1
/// asks for (0.1 of turn is 0.1 of arc). Whatever the ceiling, the face
/// either keeps the angle or says it does not. On this cylinder the
/// normals at `u0` and `u1` are `|u1 - u0|` apart, whatever `v`.
#[test]
fn a_ceiling_does_not_hide_a_half_cylinders_missed_angle() {
    let mut m = Model::new();
    let face = bare_half_cylinder(&mut m);
    let angular = 0.1;
    for max_edge in [None, Some(10.0), Some(1e6)] {
        let settings = Deflection {
            chord: 10.0,
            angular,
            min_edge: Some(0.5),
            max_edge,
            ..Deflection::default()
        };
        let mesh = triangulate_face(&m, &face, settings, T).unwrap();
        let widest = mesh
            .corner_parameters
            .iter()
            .flat_map(|c| (0..3).map(move |k| (c[k].0 - c[(k + 1) % 3].0).abs()))
            .fold(0.0_f64, f64::max);
        assert!(
            !mesh.deflection_met || widest <= angular,
            "max_edge {max_edge:?}: a side turns {widest} and the angle is reported met"
        );
        assert!(!mesh.deflection_met, "max_edge {max_edge:?}");
    }
}

/// A flat ring 0.039 wide between rims of radius 2.8448 and 2.80543, the
/// hole's circle turned and running the other way, as an imported part
/// has it. At a chord of 0.1 each rim is 16 chords sagging 0.055, past
/// the ring's width: the first pass encloses nothing and the edges are
/// drawn finer. A floor of a billionth blocks none of that.
#[test]
fn a_floor_leaves_a_crossing_boundary_to_its_finer_pass() {
    let mut m = Model::new();
    let outer = Frame::new(
        Point::ORIGIN,
        Direction::Z,
        Direction::new(Vector::new(-1.0, 0.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    let inner = Frame::new(
        Point::ORIGIN,
        Direction::new(Vector::new(0.0, 0.0, -1.0), T).unwrap(),
        Direction::new(
            Vector::new(0.850_281_082_231_099, -0.526_328_871_714_17, 0.0),
            T,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    let rim = CircleCurve::new(Circle::new(outer, 2.8448, T).unwrap());
    let rim = ogeom_algo::make_edge(&mut m, rim.into(), (0.0, TAU), T)
        .unwrap()
        .shape;
    let hole = CircleCurve::new(Circle::new(inner, 2.80543, T).unwrap());
    let hole = ogeom_algo::make_edge(&mut m, hole.into(), (0.0, TAU), T)
        .unwrap()
        .shape;
    let ring = ogeom_algo::make_face_with_pcurves(&mut m, plane(), &[vec![rim], vec![hole]], T)
        .unwrap()
        .shape;
    let plain = Deflection::default();
    let floored = Deflection {
        min_edge: Some(1e-9),
        ..plain
    };
    let a = triangulate_face(&m, &ring, plain, T).unwrap();
    let b = triangulate_face(&m, &ring, floored, T).unwrap();
    assert!(!a.triangles.is_empty());
    assert_eq!(a.positions, b.positions);
    assert_eq!(a.triangles, b.triangles);
    assert_eq!(a.deflection_met, b.deflection_met);
    let a = triangulate(&m, &ring, plain, T).unwrap();
    let b = triangulate(&m, &ring, floored, T).unwrap();
    assert!(!a.triangles.is_empty());
    assert_eq!(a.positions, b.positions);
    assert_eq!(a.triangles, b.triangles);
}
