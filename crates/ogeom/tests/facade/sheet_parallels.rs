//! Flat sheets laid along a surface of revolution's parallels and
//! meridians, measured against closed forms: a frustum's parallels and
//! meridians, a sphere's equator, a torus's tube circles, a cylinder's
//! development, and a revolved straight profile against the cone it
//! sweeps, and the cone a ruled loft between coaxial circles builds.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use ogeom::algo::{
    SheetMethod, SheetPlacement, SurfaceSheet, check, curve_length, make_box, make_cone,
    make_cylinder, make_edge, make_natural_face, make_sphere, make_torus, surface_properties,
};
use ogeom::core::Tolerances;
use ogeom::geom::{
    BSplineCurve, CircleCurve, Curve, Curve2d as _, Curve3d as _, Line2d, PlanarCurve,
    RevolutionSurface, Surface as _,
};
use ogeom::heal::{Projection, split_face};
use ogeom::math::{Axis, Direction, Frame, KnotVector, Point, Point2, Vector};
use ogeom::mesh::Deflection;
use ogeom::offset::make_loft_solid;
use ogeom::topo::{EdgeRepr, Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The fit tolerance asked of every carried curve.
const FIT: f64 = 1e-7;

/// The round trip asked of every sheet, on the sheet, in millimetres.
const ROUND_TRIP: f64 = 1e-9;

fn faces(model: &Model, shape: &Shape) -> Vec<Shape> {
    explore_unique(model, shape, ShapeType::Face).unwrap()
}

/// The face of `shape` whose normal's `z` is under `below` in size: a
/// drum's or a cone's wall.
fn wall(model: &Model, shape: &Shape, below: f64) -> Shape {
    faces(model, shape)
        .into_iter()
        .find(|f| ogeom::algo::face_normal(model, f, T).is_ok_and(|(_, n)| n.z.abs() < below))
        .unwrap()
}

fn placed(at: Point, x: Direction, method: SheetMethod) -> SheetPlacement {
    SheetPlacement {
        at,
        x_direction: x,
        method,
    }
}

fn parallels(model: &Model, face: &Shape, at: Point, reach: f64) -> SurfaceSheet {
    SurfaceSheet::new(
        model,
        face,
        &placed(at, Direction::X, SheetMethod::Parallels),
        reach,
        T,
    )
    .unwrap()
}

/// The frustum about `z`: radius 12 at `z = 0`, 6 at `z = 20`; and its
/// side.
fn frustum(model: &mut Model) -> (Shape, Shape) {
    let cone = make_cone(model, Frame::WORLD, 12.0, 6.0, 20.0, T)
        .unwrap()
        .shape;
    let side = wall(model, &cone, 0.9);
    (cone, side)
}

/// The frustum's origin: on its side at `z = 10`, where `r = 9`, facing
/// `-y`.
const ON_FRUSTUM: Point = Point::new(0.0, -9.0, 10.0);

/// The frustum's half angle's sine: its radius falls 6 over a slant of
/// `sqrt(6^2 + 20^2)`.
fn frustum_sin() -> f64 {
    6.0 / 6.0_f64.hypot(20.0)
}

fn lift(sheet: &SurfaceSheet, s: Point2) -> Point {
    let uv = sheet.chart_point(s).unwrap();
    sheet.surface().point_at(uv.x, uv.y, T).unwrap()
}

fn segment(a: (f64, f64), b: (f64, f64)) -> PlanarCurve {
    Line2d::segment(Point2::new(a.0, a.1), Point2::new(b.0, b.1), T)
        .unwrap()
        .into()
}

/// The space curves of `edges` and their ranges.
fn curves(model: &Model, edges: &[Shape]) -> Vec<(Curve, (f64, f64))> {
    edges
        .iter()
        .map(|edge| {
            let data = model.node(edge).unwrap().data().as_edge().unwrap();
            match data.curve3d().unwrap() {
                EdgeRepr::Curve3d { curve, range, .. } => {
                    (model.geometry().curve(*curve).unwrap().clone(), *range)
                }
                _ => unreachable!(),
            }
        })
        .collect()
}

/// 201 points along each of `edges`, in order.
fn along(model: &Model, edges: &[Shape]) -> Vec<Point> {
    let mut out = Vec::new();
    for (curve, range) in curves(model, edges) {
        for k in 0..=200 {
            let t = (range.1 - range.0).mul_add(f64::from(k) / 200.0, range.0);
            out.push(curve.point_at(t, T).unwrap());
        }
    }
    out
}

/// An angle brought into `(-pi, pi]`.
fn wrapped(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TAU) - PI
}

/// The angle about `z` the points turn through, in order.
fn turn_about_z(points: &[Point]) -> f64 {
    points
        .windows(2)
        .map(|w| wrapped(w[1].y.atan2(w[1].x) - w[0].y.atan2(w[0].x)))
        .sum()
}

#[test]
fn a_line_along_x_runs_round_a_frustum_on_its_origins_parallel() {
    let mut model = Model::new();
    let (_, side) = frustum(&mut model);
    let sheet = parallels(&model, &side, ON_FRUSTUM, 15.0);
    let line = segment((-12.0, 0.0), (12.0, 0.0));
    let edges = sheet
        .chart_edges(&mut model, &line, (0.0, 24.0), 1e-4)
        .unwrap();
    let points = along(&model, &edges);
    for p in &points {
        assert!((p.z - 10.0).abs() <= 1e-6, "{p:?}");
        assert!((p.x.hypot(p.y) - 9.0).abs() <= 1e-6, "{p:?}");
    }
    let turn = turn_about_z(&points);
    assert!((turn - 24.0 / 9.0).abs() <= 1e-6, "{turn}");
}

#[test]
fn a_line_along_y_runs_down_a_frustums_meridian_its_length_kept() {
    let mut model = Model::new();
    let (_, side) = frustum(&mut model);
    let sheet = parallels(&model, &side, ON_FRUSTUM, 15.0);
    let line = segment((0.0, -5.0), (0.0, 5.0));
    let edges = sheet
        .chart_edges(&mut model, &line, line.domain(), FIT)
        .unwrap();
    for p in along(&model, &edges) {
        assert!(wrapped(p.y.atan2(p.x) + FRAC_PI_2).abs() <= 1e-9, "{p:?}");
    }
    let length: f64 = curves(&model, &edges)
        .iter()
        .map(|(curve, range)| curve_length(curve, *range, T).unwrap())
        .sum();
    assert!((length - 10.0).abs() <= 1e-6, "{length}");
    // Towards +y is up the slope, the outward normal turned against +x.
    let top = lift(&sheet, Point2::new(0.0, 5.0));
    let cos = 20.0 / 6.0_f64.hypot(20.0);
    assert!((top.z - 5.0f64.mul_add(cos, 10.0)).abs() <= 1e-9, "{top:?}");
}

#[test]
fn a_line_at_x_three_runs_three_ninths_of_a_radian_round_a_frustum() {
    let mut model = Model::new();
    let (_, side) = frustum(&mut model);
    let sheet = parallels(&model, &side, ON_FRUSTUM, 15.0);
    let line = segment((3.0, -5.0), (3.0, 5.0));
    let edges = sheet
        .chart_edges(&mut model, &line, line.domain(), FIT)
        .unwrap();
    for p in along(&model, &edges) {
        let from = wrapped(p.y.atan2(p.x) + FRAC_PI_2);
        assert!((from - 3.0 / 9.0).abs() <= 1e-9, "{p:?}");
    }
}

fn area(model: &Model, face: &Shape) -> f64 {
    let fine = Deflection {
        chord: 1e-4,
        angular: 0.01,
        ..Deflection::default()
    };
    surface_properties(model, face, fine, T).unwrap().mass
}

/// The total area of the pieces of `face` split by the closed polygon
/// `corners` carried onto it, the largest piece left out.
fn inside_area(
    model: &mut Model,
    shape: &Shape,
    face: &Shape,
    sheet: &SurfaceSheet,
    corners: &[(f64, f64)],
) -> f64 {
    let mut edges = Vec::new();
    for k in 0..corners.len() {
        let line = segment(corners[k], corners[(k + 1) % corners.len()]);
        edges.extend(sheet.chart_edges(model, &line, line.domain(), FIT).unwrap());
    }
    let whole = area(model, face);
    let built = split_face(model, shape, face, &edges, Projection::OnFace, T).unwrap();
    assert!(check(model, &built.shape, T).unwrap().is_usable());
    let mut areas: Vec<f64> = built
        .history
        .trace(face)
        .iter()
        .map(|p| area(model, p))
        .collect();
    assert!(areas.len() >= 2, "the polygon cuts the face");
    let sum: f64 = areas.iter().sum();
    assert!((sum - whole).abs() <= whole * 1e-6, "{sum} of {whole}");
    areas.sort_by(f64::total_cmp);
    areas.pop();
    areas.iter().sum()
}

#[test]
fn a_strip_along_a_frustums_parallel_keeps_its_area() {
    // The strip is symmetric about the origin's parallel, and the parallel
    // at height y stretches by r / r0, linear in y: the stretch averages to
    // one over it.
    let mut model = Model::new();
    let (cone, side) = frustum(&mut model);
    let sheet = parallels(&model, &side, ON_FRUSTUM, 15.0);
    let strip = [(-12.0, -1.0), (12.0, -1.0), (12.0, 1.0), (-12.0, 1.0)];
    let a = inside_area(&mut model, &cone, &side, &sheet, &strip);
    assert!((a - 48.0).abs() <= 48.0 * 1e-3, "{a}");
}

#[test]
fn on_a_sphere_the_sheets_axes_run_along_the_equator_and_a_meridian() {
    let mut model = Model::new();
    let sphere = make_sphere(&mut model, Frame::WORLD, 10.0, T)
        .unwrap()
        .shape;
    let face = faces(&model, &sphere)[0].clone();
    let sheet = parallels(&model, &face, Point::new(0.0, -10.0, 0.0), 16.0);
    let equator = segment((-10.0, 0.0), (10.0, 0.0));
    let edges = sheet
        .chart_edges(&mut model, &equator, equator.domain(), FIT)
        .unwrap();
    let points = along(&model, &edges);
    for p in &points {
        assert!(p.z.abs() <= 1e-6, "{p:?}");
    }
    assert!((turn_about_z(&points) - 2.0).abs() <= 1e-6);
    let meridian = segment((0.0, -8.0), (0.0, 8.0));
    let edges = sheet
        .chart_edges(&mut model, &meridian, meridian.domain(), FIT)
        .unwrap();
    for p in along(&model, &edges) {
        assert!(p.x.abs() <= 1e-6 && p.y < 0.0, "{p:?}");
    }
    // Lengths along the meridian are kept: y = 8 is 0.8 rad of latitude.
    let up = lift(&sheet, Point2::new(0.0, 8.0));
    assert!((up.z - 10.0 * 0.8_f64.sin()).abs() <= 1e-9, "{up:?}");
    // Past the pole the meridian has met the axis.
    assert!(sheet.chart_point(Point2::new(0.0, 15.0)).is_ok());
    let past = sheet.chart_point(Point2::new(0.0, 16.0)).unwrap_err();
    assert!(past.to_string().contains("axis"), "{past}");
}

/// A bicubic patch through a twisted saddle: curved, not a plane and not
/// a surface of revolution.
fn saddle_face(model: &mut Model) -> Shape {
    let saddle = |x: f64, y: f64| Point::new(x, y, (x * x - y * y) / 40.0 + x * y / 60.0);
    let n = 9;
    let rows: Vec<Vec<Point>> = (0..n)
        .map(|j| {
            let y = -10.0 + 20.0 * f64::from(j) / f64::from(n - 1);
            (0..n)
                .map(|i| saddle(-10.0 + 20.0 * f64::from(i) / f64::from(n - 1), y))
                .collect()
        })
        .collect();
    let patch = ogeom::geom::fit::fit_surface_grid(&rows, 3, 1e-8, T)
        .unwrap()
        .curve;
    make_natural_face(model, patch.into()).unwrap().shape
}

#[test]
fn a_surface_not_of_revolution_is_refused_by_name() {
    let mut model = Model::new();
    let face = saddle_face(&mut model);
    let refused = SurfaceSheet::new(
        &model,
        &face,
        &placed(
            Point::new(0.0, 0.0, 0.0),
            Direction::X,
            SheetMethod::Parallels,
        ),
        5.0,
        T,
    )
    .unwrap_err();
    let message = refused.to_string();
    assert!(
        message.contains("surface of revolution") && message.contains("BSpline"),
        "{message}"
    );
    // A plane is not one either.
    let block = make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let top = faces(&model, &block)
        .into_iter()
        .find(|f| ogeom::algo::face_normal(&model, f, T).is_ok_and(|(_, n)| n.z > 0.5))
        .unwrap();
    let refused = SurfaceSheet::new(
        &model,
        &top,
        &placed(
            Point::new(5.0, 5.0, 10.0),
            Direction::X,
            SheetMethod::Parallels,
        ),
        4.0,
        T,
    )
    .unwrap_err();
    assert!(refused.to_string().contains("Plane"), "{refused}");
}

#[test]
fn an_origin_on_the_axis_or_an_x_direction_along_the_meridian_is_refused() {
    let mut model = Model::new();
    let sphere = make_sphere(&mut model, Frame::WORLD, 10.0, T)
        .unwrap()
        .shape;
    let face = faces(&model, &sphere)[0].clone();
    let pole = SurfaceSheet::new(
        &model,
        &face,
        &placed(
            Point::new(0.0, 0.0, 10.0),
            Direction::X,
            SheetMethod::Parallels,
        ),
        5.0,
        T,
    )
    .unwrap_err();
    assert!(pole.to_string().contains("axis"), "{pole}");
    let cone = make_cone(&mut model, Frame::WORLD, 10.0, 0.0, 10.0, T)
        .unwrap()
        .shape;
    let side = wall(&model, &cone, 0.9);
    let apex = SurfaceSheet::new(
        &model,
        &side,
        &placed(
            Point::new(0.0, 0.0, 10.0),
            Direction::X,
            SheetMethod::Parallels,
        ),
        5.0,
        T,
    )
    .unwrap_err();
    assert!(apex.to_string().contains("axis"), "{apex}");
    let (_, frustum_side) = frustum(&mut model);
    let up = SurfaceSheet::new(
        &model,
        &frustum_side,
        &placed(ON_FRUSTUM, Direction::Z, SheetMethod::Parallels),
        5.0,
        T,
    )
    .unwrap_err();
    assert!(up.to_string().contains("meridian"), "{up}");
}

#[test]
fn an_x_direction_off_the_parallel_picks_only_the_way_along_it() {
    let mut model = Model::new();
    let (_, side) = frustum(&mut model);
    let along = parallels(&model, &side, ON_FRUSTUM, 6.0);
    let leaning = Direction::new(Vector::new(1.0, 0.3, 0.8), T).unwrap();
    let leaning = SurfaceSheet::new(
        &model,
        &side,
        &placed(ON_FRUSTUM, leaning, SheetMethod::Parallels),
        6.0,
        T,
    )
    .unwrap();
    let back = SurfaceSheet::new(
        &model,
        &side,
        &placed(ON_FRUSTUM, -Direction::X, SheetMethod::Parallels),
        6.0,
        T,
    )
    .unwrap();
    for (x, y) in [(1.0, 2.0), (-4.0, 0.5), (3.0, -3.0)] {
        let p = lift(&along, Point2::new(x, y));
        assert!(lift(&leaning, Point2::new(x, y)).distance(p) <= 1e-12);
        // Turned half a turn on the sheet: +y is the normal turned against
        // +x, so both axes reverse.
        assert!(lift(&back, Point2::new(-x, -y)).distance(p) <= 1e-12);
    }
}

#[test]
fn on_a_cylinder_it_is_the_geodesic_sheet() {
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 10.0, 20.0, T)
        .unwrap()
        .shape;
    let side = wall(&model, &drum, 0.5);
    let at = Point::new(0.0, -10.0, 10.0);
    let along = parallels(&model, &side, at, 9.0);
    let geodesic = SurfaceSheet::new(
        &model,
        &side,
        &placed(at, Direction::X, SheetMethod::Geodesic),
        9.0,
        T,
    )
    .unwrap();
    for k in 0..24 {
        let angle = f64::from(k).mul_add(PI / 12.0, 0.1);
        for r in [1.0, 4.5, 9.0] {
            let s = Point2::new(r * angle.cos(), r * angle.sin());
            let (a, b) = (
                along.chart_point(s).unwrap(),
                geodesic.chart_point(s).unwrap(),
            );
            assert!((a - b).magnitude() <= 1e-14, "{s:?}: {a:?} against {b:?}");
            let p = lift(&along, s);
            let back = along.sheet_point(p).unwrap().unwrap();
            assert!((back - s).magnitude() <= ROUND_TRIP, "{s:?}: {back:?}");
        }
    }
    // A slanted line is carried exactly, as on the geodesic sheet.
    let line = segment((-6.0, -4.0), (6.0, 4.0));
    let (a, b) = (
        along.chart_curve(&line, line.domain(), FIT).unwrap(),
        geodesic.chart_curve(&line, line.domain(), FIT).unwrap(),
    );
    for t in [0.0, 0.3, 0.9, 1.0] {
        let t = t * line.domain().1;
        assert!((a.point_at(t, T).unwrap() - b.point_at(t, T).unwrap()).magnitude() <= 1e-14);
    }
}

/// The frustum's profile revolved about `z`: a straight line from radius
/// 12 at `z = 0` to 6 at `z = 20`, as a quadratic whose middle control
/// point stands four fifths of the way along, so its speed varies along
/// the line.
fn revolved_frustum(model: &mut Model) -> Shape {
    let profile = BSplineCurve::new(
        KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap(),
        vec![
            Point::new(12.0, 0.0, 0.0),
            Point::new(7.2, 0.0, 16.0),
            Point::new(6.0, 0.0, 20.0),
        ],
        T,
    )
    .unwrap();
    let surface = RevolutionSurface::new(profile.into(), Axis::Z, TAU).unwrap();
    make_natural_face(model, surface.into()).unwrap().shape
}

#[test]
fn a_revolved_straight_profile_lays_as_the_cone_it_sweeps() {
    let mut model = Model::new();
    let (_, side) = frustum(&mut model);
    let revolved = revolved_frustum(&mut model);
    let cone = parallels(&model, &side, ON_FRUSTUM, 8.0);
    let swept = parallels(&model, &revolved, ON_FRUSTUM, 8.0);
    let mut worst: f64 = 0.0;
    for k in 0..24 {
        let angle = f64::from(k).mul_add(PI / 12.0, 0.1);
        for r in [0.5, 3.0, 6.0, 8.0] {
            let s = Point2::new(r * angle.cos(), r * angle.sin());
            worst = worst.max(lift(&cone, s).distance(lift(&swept, s)));
        }
    }
    assert!(worst <= 1e-9, "{worst}");
    // The profile ends at z = 20, half its slant of 20.88 above the
    // origin.
    let wide = parallels(&model, &revolved, ON_FRUSTUM, 12.0);
    let off = wide.chart_point(Point2::new(0.0, 11.0)).unwrap_err();
    assert!(off.to_string().contains("domain"), "{off}");
}

#[test]
fn a_torus_lays_its_meridians_round_the_tube() {
    // On the outer equator of a torus 20 / 5, +y runs up the tube: y = 5
    // is one radian round it, x along the parallel of radius 25.
    let mut model = Model::new();
    let torus = make_torus(&mut model, Frame::WORLD, 20.0, 5.0, T)
        .unwrap()
        .shape;
    let face = faces(&model, &torus)[0].clone();
    let sheet = parallels(&model, &face, Point::new(0.0, -25.0, 0.0), 16.0);
    let (s, c) = 1.0_f64.sin_cos();
    let up = lift(&sheet, Point2::new(0.0, 5.0));
    let want = Point::new(0.0, -5.0f64.mul_add(c, 20.0), 5.0 * s);
    assert!(up.distance(want) <= 1e-9, "{up:?}");
    // Past the top of the tube, over the inner equator, and back round.
    let round = lift(&sheet, Point2::new(0.0, 5.0 * PI));
    assert!(
        round.distance(Point::new(0.0, -15.0, 0.0)) <= 1e-9,
        "{round:?}"
    );
    let turn = lift(&sheet, Point2::new(10.0, 0.0));
    let want = Point::new(25.0 * 0.4_f64.sin(), -25.0 * 0.4_f64.cos(), 0.0);
    assert!(turn.distance(want) <= 1e-9, "{turn:?}");
}

/// Sheet points over the disc of radius `reach`: the origin and 24 rays
/// at six radii out to the rim.
fn disc(reach: f64) -> Vec<Point2> {
    let mut out = vec![Point2::new(0.0, 0.0)];
    for k in 0..24 {
        let angle = f64::from(k).mul_add(PI / 12.0, 0.1);
        for i in 1..=6 {
            let r = reach * f64::from(i) / 6.0;
            out.push(Point2::new(r * angle.cos(), r * angle.sin()));
        }
    }
    out
}

#[test]
fn every_surface_of_revolution_comes_back_to_its_sheet_points() {
    let mut model = Model::new();
    let (_, side) = frustum(&mut model);
    let revolved = revolved_frustum(&mut model);
    let sphere = make_sphere(&mut model, Frame::WORLD, 10.0, T)
        .unwrap()
        .shape;
    let ball = faces(&model, &sphere)[0].clone();
    let torus = make_torus(&mut model, Frame::WORLD, 20.0, 5.0, T)
        .unwrap()
        .shape;
    let ring = faces(&model, &torus)[0].clone();
    let north = 30.0_f64.to_radians();
    let cases = [
        (side, ON_FRUSTUM, 8.0),
        (revolved, ON_FRUSTUM, 8.0),
        (
            ball,
            Point::new(0.0, -10.0 * north.cos(), 10.0 * north.sin()),
            8.0,
        ),
        // Far enough to run over the top of the tube.
        (ring, Point::new(0.0, -25.0, 0.0), 12.0),
    ];
    for (face, at, reach) in cases {
        let sheet = parallels(&model, &face, at, reach);
        assert!(sheet.flattening_error() == 0.0);
        for s in disc(reach) {
            let p = lift(&sheet, s);
            let back = sheet
                .sheet_point(p)
                .unwrap()
                .unwrap_or_else(|| panic!("{s:?} comes back past the reach"));
            assert!(
                (back - s).magnitude() <= ROUND_TRIP,
                "{at:?} {s:?}: {back:?}"
            );
        }
    }
}

#[test]
fn a_frustums_sheet_stretches_its_parallels_by_their_radius() {
    let mut model = Model::new();
    let (_, side) = frustum(&mut model);
    let sheet = parallels(&model, &side, ON_FRUSTUM, 6.0);
    for s in [(0.0, 5.0), (0.0, -5.0), (3.0, 2.0)] {
        sheet.chart_point(Point2::new(s.0, s.1)).unwrap();
    }
    // Up the slope by 5 the radius falls 5 sin(half).
    let (short, long) = (
        5.0f64.mul_add(-frustum_sin(), 9.0) / 9.0,
        5.0f64.mul_add(frustum_sin(), 9.0) / 9.0,
    );
    let distortion = sheet.distortion();
    for (got, want) in [
        (distortion.length.0, short),
        (distortion.length.1, long),
        (distortion.area.0, short),
        (distortion.area.1, long),
    ] {
        assert!((got - want).abs() <= 1e-12, "{distortion:?}");
    }
}

#[test]
fn a_line_across_a_frustums_seam_stays_on_its_parallel() {
    // The origin on the seam, where the chart's angle wraps round.
    let mut model = Model::new();
    let (_, side) = frustum(&mut model);
    let sheet = SurfaceSheet::new(
        &model,
        &side,
        &placed(
            Point::new(9.0, 0.0, 10.0),
            Direction::Y,
            SheetMethod::Parallels,
        ),
        15.0,
        T,
    )
    .unwrap();
    let line = segment((-12.0, 0.0), (12.0, 0.0));
    let edges = sheet
        .chart_edges(&mut model, &line, line.domain(), FIT)
        .unwrap();
    let points = along(&model, &edges);
    for p in &points {
        assert!((p.z - 10.0).abs() <= 1e-6 && (p.x.hypot(p.y) - 9.0).abs() <= 1e-6);
    }
    assert!((turn_about_z(&points) - 24.0 / 9.0).abs() <= 1e-6);
    let back = sheet
        .sheet_point(lift(&sheet, Point2::new(-11.0, 0.5)))
        .unwrap()
        .unwrap();
    assert!(
        (back - Point2::new(-11.0, 0.5)).magnitude() <= ROUND_TRIP,
        "{back:?}"
    );
}

/// The ruled loft between the frustum's two circles is the frustum, its
/// side the cone, so text laid along its parallels runs as on the
/// frustum's: a line along `x` stays on the origin's parallel, and a
/// curve out to a sheet point below and beside the origin is followed.
/// An `x` direction leaning off the parallel lays the same sheet.
#[test]
fn text_lies_along_the_parallels_of_a_ruled_loft_between_coaxial_circles() {
    let mut model = Model::new();
    let rim = |model: &mut Model, radius: f64, z: f64| {
        let frame = Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
        let circle = ogeom::math::Circle::new(frame, radius, T).unwrap();
        make_edge(model, CircleCurve::new(circle).into(), (0.0, TAU), T)
            .unwrap()
            .shape
    };
    let sections = [rim(&mut model, 12.0, 0.0), rim(&mut model, 6.0, 20.0)];
    let solid = make_loft_solid(&mut model, &sections, &[], true, T)
        .unwrap()
        .shape;
    let side = wall(&model, &solid, 0.9);
    let sheet = parallels(&model, &side, ON_FRUSTUM, 3.6);
    let line = segment((-3.0, 0.0), (3.0, 0.0));
    let edges = sheet
        .chart_edges(&mut model, &line, line.domain(), FIT)
        .unwrap();
    for p in along(&model, &edges) {
        assert!((p.z - 10.0).abs() <= 1e-6, "{p:?}");
        assert!((p.x.hypot(p.y) - 9.0).abs() <= 1e-6, "{p:?}");
    }
    let reach = Point2::new(-2.826, -1.047);
    let curve = segment((0.0, 0.0), (reach.x, reach.y));
    let edges = sheet
        .chart_edges(&mut model, &curve, curve.domain(), FIT)
        .unwrap();
    let end = *along(&model, &edges).last().unwrap();
    assert!(end.distance(lift(&sheet, reach)) <= 1e-6, "{end:?}");
    // 1.047 down the meridian, where the frustum widens.
    let r = 1.047f64.mul_add(frustum_sin(), 9.0);
    assert!((end.x.hypot(end.y) - r).abs() <= 1e-9, "{end:?}");
    let leaning = SurfaceSheet::new(
        &model,
        &side,
        &placed(
            ON_FRUSTUM,
            Direction::new(Vector::new(1.0, 0.0, 0.003), T).unwrap(),
            SheetMethod::Parallels,
        ),
        3.6,
        T,
    )
    .unwrap();
    assert!(lift(&leaning, reach).distance(lift(&sheet, reach)) <= 1e-12);
}
