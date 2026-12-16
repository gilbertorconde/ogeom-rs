use super::*;
use ogeom_geom::{Curve2d, Curve3d, CylinderSurface, PlaneSurface, SphereSurface};
use ogeom_math::{Cylinder, Direction, Frame, Plane, Sphere, Vector};

const T: Tolerances = Tolerances::millimetres();

fn sphere(centre: Point, radius: f64) -> SurfaceGeometry {
    SphereSurface::new(Sphere::centred(centre, radius, T).unwrap()).into()
}

fn cylinder(axis: Vector, radius: f64) -> SurfaceGeometry {
    let frame = Frame::new(
        Point::ORIGIN,
        Direction::new(axis, T).unwrap(),
        Direction::from_cross(axis, Vector::new(0.3, 0.5, 0.9), T).unwrap(),
        T,
    )
    .unwrap();
    CylinderSurface::new(Cylinder::new(frame, radius, T).unwrap(), (-4.0, 4.0))
        .unwrap()
        .into()
}

fn plane(origin: Point, normal: Vector) -> SurfaceGeometry {
    PlaneSurface::over(
        Plane::through(origin, Direction::new(normal, T).unwrap()),
        (-6.0, 6.0),
        (-6.0, 6.0),
    )
    .unwrap()
    .into()
}

/// Same-parameter: pcurve lifted through its surface equals the 3D curve,
/// at the same parameter, everywhere sampled.
fn assert_same_parameter(
    section: &SectionCurve,
    surface: &SurfaceGeometry,
    pcurve: &PlanarCurve,
    samples: usize,
) {
    let (lo, hi) = section.curve.domain();
    let (plo, phi) = pcurve.domain();
    assert!(
        (lo - plo).abs() < 1e-9 && (hi - phi).abs() < 1e-9,
        "domains disagree: [{lo}, {hi}] against [{plo}, {phi}]"
    );
    for i in 0..=samples {
        #[allow(clippy::cast_precision_loss)]
        let t = lo + (hi - lo) * i as f64 / samples as f64;
        let on_curve = section.curve.point_at(t, T).unwrap();
        let at = pcurve.point_at(t, T).unwrap();
        let lifted = surface.point_at(at.x, at.y, T).unwrap();
        assert!(
            on_curve.is_equal(lifted, T),
            "at t = {t}: curve {on_curve:?}, lifted {lifted:?}"
        );
    }
}

/// A straight side from `(√2, 0)` to `(0, √2)` as a clamped cubic
/// B-spline, its control points even along it, extruded 3 along `z`
/// from `z = 0` and over `z` in `[1, 4]`; and the same side as a
/// cubic-by-linear spline patch from `z = 0`.
fn straight_spline_sides() -> [SurfaceGeometry; 3] {
    let (from, to) = (
        Point::new(2.0_f64.sqrt(), 0.0, 0.0),
        Point::new(0.0, 2.0_f64.sqrt(), 0.0),
    );
    let along = |k: u32| from + (to - from) * (f64::from(k) / 3.0);
    let knots = || ogeom_math::KnotVector::clamped_uniform(3, 4).unwrap();
    let side = ogeom_geom::BSplineCurve::new(knots(), (0..4).map(along).collect(), T).unwrap();
    let lowered =
        ogeom_geom::ExtrusionSurface::over(side.clone().into(), Direction::Z, (1.0, 4.0)).unwrap();
    let extruded = ogeom_geom::ExtrusionSurface::new(side.into(), Direction::Z, 3.0).unwrap();
    let rows: Vec<Point> = (0..4)
        .flat_map(|k| [along(k), along(k) + Vector::new(0.0, 0.0, 3.0)])
        .collect();
    let patch = ogeom_geom::BSplineSurface::new(
        knots(),
        ogeom_math::KnotVector::clamped_uniform(1, 2).unwrap(),
        &ogeom_math::ControlGrid::new(rows, 4, 2).unwrap(),
        T,
    )
    .unwrap();
    [extruded.into(), lowered.into(), patch.into()]
}

/// A plane holding the extrusion direction through either end of a
/// spline side meets the side in the straight ruling at that border,
/// exactly, as a plane through a planar side's edge does; through the
/// side's inside, in the ruling there. A border the surface leaves
/// tangentially is not stated as a crossing.
#[test]
fn a_plane_through_a_spline_patch_s_border_ruling_meets_it_there() {
    let r = 2.0_f64.sqrt();
    for side in straight_spline_sides() {
        for (through, normal, u) in [
            (Point::ORIGIN, Vector::Y, 0.0),
            (Point::ORIGIN, Vector::X, 1.0),
            (Point::new(0.5, 0.0, 0.0), Vector::X, 1.0 - 0.5 / r),
        ] {
            let cut = plane(through, normal);
            for (a, b, cut_first) in [(&cut, &side, true), (&side, &cut, false)] {
                let met = intersect_surfaces(a, b, IntersectOptions::default(), T).unwrap();
                let SurfaceIntersection::Along(sections) = met else {
                    panic!("the plane through {through:?} holds a ruling: {met:?}");
                };
                assert_eq!(sections.len(), 1, "{through:?}, {normal:?}");
                let section = &sections[0];
                assert!(section.exact && !section.tangential, "{section:?}");
                let (_, (v0, v1)) = side.domain();
                let want = [
                    side.point_at(u, v0, T).unwrap(),
                    side.point_at(u, v1, T).unwrap(),
                ];
                let (lo, hi) = section.curve.domain();
                let ends = [
                    section.curve.point_at(lo, T).unwrap(),
                    section.curve.point_at(hi, T).unwrap(),
                ];
                assert!(
                    ends[0].is_equal(want[0], T) && ends[1].is_equal(want[1], T),
                    "{through:?}: the ruling at u = {u}, {want:?}, got {ends:?}"
                );
                let (on_side, on_cut) = if cut_first {
                    (&section.on_b, &section.on_a)
                } else {
                    (&section.on_a, &section.on_b)
                };
                assert_same_parameter(section, &side, on_side.as_ref().unwrap(), 16);
                assert_same_parameter(section, &cut, on_cut.as_ref().unwrap(), 16);
            }
        }
    }

    // A side leaving `(0, 0)` along `x` and bending away: the plane
    // `y = 0` holds its first ruling, tangent to it there.
    let bend = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.5), (2.0, 2.0)]
        .map(|(x, y)| Point::new(x, y, 0.0))
        .to_vec();
    let knots = ogeom_math::KnotVector::clamped_uniform(3, 4).unwrap();
    let side = ogeom_geom::BSplineCurve::new(knots, bend, T).unwrap();
    let bent: SurfaceGeometry = ogeom_geom::ExtrusionSurface::new(side.into(), Direction::Z, 3.0)
        .unwrap()
        .into();
    let cut = plane(Point::ORIGIN, Vector::Y);
    if let SurfaceIntersection::Along(sections) =
        intersect_surfaces(&cut, &bent, IntersectOptions::default(), T).unwrap()
    {
        assert!(
            sections.iter().all(|s| !s.exact || s.tangential),
            "a tangent border is no crossing: {sections:?}"
        );
    }
}

/// A side running from the corner `(√2, 0)` toward `(0, √2)`, stood
/// up three tall, in each spelling no closed form or iso-line path
/// reads: an extrusion of half an ellipse bulging outward, trimmed; of
/// a B-spline line, trimmed; of a B-spline line offset onto the side;
/// a spline patch; an extrusion of a B-spline line. Each starts on the
/// ruling through the corner, a border of its chart, and leaves it
/// along `(1, 1)` or `(-1, 1)`, into `y > 0`.
fn sides_from_the_corner() -> Vec<SurfaceGeometry> {
    use ogeom_geom::{BSplineCurve, EllipseCurve, ExtrusionSurface, OffsetCurve, TrimmedCurve};
    let r = 2.0_f64.sqrt();
    let (from, to) = (Point::new(r, 0.0, 0.0), Point::new(0.0, r, 0.0));
    let line = |from: Point, to: Point| -> Curve {
        let along = |k: u32| from + (to - from) * (f64::from(k) / 3.0);
        let knots = ogeom_math::KnotVector::clamped_uniform(3, 4).unwrap();
        BSplineCurve::new(knots, (0..4).map(along).collect(), T)
            .unwrap()
            .into()
    };
    let middle = from.midpoint(to);
    let frame = Frame::new(
        middle,
        Direction::Z,
        Direction::new(from - to, T).unwrap(),
        T,
    )
    .unwrap();
    let half_ellipse = TrimmedCurve::new(
        EllipseCurve::new(ogeom_math::Ellipse::new(frame, 1.0, 0.4, T).unwrap()).into(),
        0.0,
        core::f64::consts::PI,
        T,
    )
    .unwrap();
    let run = to - from;
    let trimmed_line =
        TrimmedCurve::new(line(from - run * 0.5, to + run * 0.5), 0.25, 0.75, T).unwrap();
    let inset = Vector::new(1.0, 1.0, 0.0) * (0.25 / r);
    let offset = OffsetCurve::new(line(from - inset, to - inset), 0.25, Direction::Z).unwrap();
    let extruded = |curve: Curve| -> SurfaceGeometry {
        ExtrusionSurface::new(curve, Direction::Z, 3.0)
            .unwrap()
            .into()
    };
    let [_, _, patch] = straight_spline_sides();
    vec![
        extruded(half_ellipse.into()),
        extruded(trimmed_line.into()),
        extruded(Curve::Offset(Box::new(offset))),
        patch,
        extruded(line(from, to)),
    ]
}

/// Where a border of one surface's chart lies in the other surface
/// and the two leave each other there at an angle, they meet along
/// it, whichever surface comes first: here the ruling `x = √2, y = 0`
/// of each side, met by the plane `y = 0` and by the drum of radius
/// one about `(√2, -1)`, which rests on the ruling from below. Every
/// side lies in `y >= 0`, so the ruling is all they share.
#[test]
fn a_border_lying_in_the_other_surface_is_a_section_along_it() {
    let r = 2.0_f64.sqrt();
    let drum: SurfaceGeometry = CylinderSurface::new(
        Cylinder::new(
            Frame::new(Point::new(r, -1.0, -1.0), Direction::Z, Direction::X, T).unwrap(),
            1.0,
            T,
        )
        .unwrap(),
        (0.0, 5.0),
    )
    .unwrap()
    .into();
    let cutters = [
        ("the plane y = 0", plane(Point::ORIGIN, Vector::Y)),
        ("the drum", drum),
    ];
    for (k, side) in sides_from_the_corner().iter().enumerate() {
        for (name, cutter) in &cutters {
            for (a, b) in [(cutter, side), (side, cutter)] {
                let met = intersect_surfaces(a, b, IntersectOptions::default(), T).unwrap();
                let SurfaceIntersection::Along(sections) = met else {
                    panic!("side {k}, {name}: the ruling is shared, got {met:?}");
                };
                assert_eq!(sections.len(), 1, "side {k}, {name}: {sections:?}");
                let section = &sections[0];
                assert!(!section.tangential, "side {k}, {name}: {section:?}");
                // Each point of the section within its stated tolerance
                // of the ruling, the ends on its ends.
                let (lo, hi) = section.curve.domain();
                let near = section.tolerance + T.confusion();
                for i in 0..=16 {
                    let p = section
                        .curve
                        .point_at(lo + (hi - lo) * f64::from(i) / 16.0, T)
                        .unwrap();
                    let off = (p.x - r).hypot(p.y);
                    assert!(
                        off <= near,
                        "side {k}, {name}: {p:?} is {off} off the ruling"
                    );
                }
                let ends = [
                    section.curve.point_at(lo, T).unwrap(),
                    section.curve.point_at(hi, T).unwrap(),
                ];
                let mut heights = [ends[0].z, ends[1].z];
                heights.sort_by(f64::total_cmp);
                assert!(
                    heights[0].abs() <= near && (heights[1] - 3.0).abs() <= near,
                    "side {k}, {name}: the section runs {heights:?}"
                );
            }
        }
    }

    // The drum of radius one about `(√2 - 1/√2, -1/√2)` touches the
    // spline patch's plane along the ruling, from outside: the ruling
    // lies in it, and the two leave each other tangentially there.
    // That is a contact, not a crossing.
    let [_, _, patch] = straight_spline_sides();
    let resting: SurfaceGeometry = CylinderSurface::new(
        Cylinder::new(
            Frame::new(
                Point::new(r - 1.0 / r, -1.0 / r, -1.0),
                Direction::Z,
                Direction::X,
                T,
            )
            .unwrap(),
            1.0,
            T,
        )
        .unwrap(),
        (0.0, 5.0),
    )
    .unwrap()
    .into();
    for (a, b) in [(&resting, &patch), (&patch, &resting)] {
        if let SurfaceIntersection::Along(sections) =
            intersect_surfaces(a, b, IntersectOptions::default(), T).unwrap()
        {
            assert!(
                sections.iter().all(|s| s.tangential),
                "a border left tangentially is no crossing: {sections:?}"
            );
        }
    }
}

/// The patch over `0 ≤ x ≤ 1`, `0 ≤ y ≤ 12` standing `z = s y + q y²`
/// off the plane `z = 0`, linear along `x`, quadratic along `y` with
/// the middle control point on the start's heading half way: its border
/// `y = 0` lies in the plane, which it leaves there at the sine
/// `s / √(1 + s²)`.
fn wall_leaving(s: f64, q: f64) -> SurfaceGeometry {
    let points: Vec<Point> = [0.0, 1.0]
        .into_iter()
        .flat_map(|x| {
            [(0.0, 0.0), (6.0, 6.0 * s), (12.0, 12.0 * s + 144.0 * q)]
                .map(|(y, z)| Point::new(x, y, z))
        })
        .collect();
    ogeom_geom::BSplineSurface::new(
        ogeom_math::KnotVector::clamped_uniform(1, 2).unwrap(),
        ogeom_math::KnotVector::clamped_uniform(2, 3).unwrap(),
        &ogeom_math::ControlGrid::new(points, 2, 3).unwrap(),
        T,
    )
    .unwrap()
    .into()
}

/// A window of the plane `z = 0` reaching a unit past the wall's border
/// `y = 0` and no further than `y = 1`, short of the wall's next row
/// of samples at `y = 2`, meets the wall along that border however
/// shallowly the wall leaves it: the samples inside the window all lie
/// on the border, which says only that the border lies in the plane,
/// and the wall's rise `s d` a distance `d` in is resolved within a
/// fraction of a millimetre. A wall leaving the plane tangentially there
/// is a contact, never a crossing.
#[test]
fn a_wall_leaving_a_plane_window_shallowly_meets_it_along_its_border() {
    let window: SurfaceGeometry =
        PlaneSurface::over(Plane::new(Frame::WORLD), (-1.0, 2.0), (-1.0, 1.0))
            .unwrap()
            .into();
    for s in [0.005, 0.012, 0.023] {
        let wall = wall_leaving(s, 0.002);
        for (a, b) in [(&window, &wall), (&wall, &window)] {
            let met = intersect_surfaces(a, b, IntersectOptions::default(), T).unwrap();
            let SurfaceIntersection::Along(sections) = met else {
                panic!("sine {s}: the border is shared, got {met:?}");
            };
            assert_eq!(sections.len(), 1, "sine {s}: {sections:?}");
            let section = &sections[0];
            assert!(!section.tangential, "sine {s}: {section:?}");
            let (lo, hi) = section.curve.domain();
            let near = section.tolerance + T.confusion();
            for i in 0..=16 {
                let p = section
                    .curve
                    .point_at(lo + (hi - lo) * f64::from(i) / 16.0, T)
                    .unwrap();
                assert!(
                    p.y.hypot(p.z) <= near && (-near..=1.0 + near).contains(&p.x),
                    "sine {s}: {p:?} is off the border"
                );
            }
            let mut xs = [lo, hi].map(|t| section.curve.point_at(t, T).unwrap().x);
            xs.sort_by(f64::total_cmp);
            assert!(
                xs[0].abs() <= near && (xs[1] - 1.0).abs() <= near,
                "sine {s}: the section runs {xs:?}"
            );
        }
    }
    let resting = wall_leaving(0.0, 0.002);
    for (a, b) in [(&window, &resting), (&resting, &window)] {
        if let SurfaceIntersection::Along(sections) =
            intersect_surfaces(a, b, IntersectOptions::default(), T).unwrap()
        {
            assert!(
                sections.iter().all(|s| s.tangential),
                "a border left tangentially is no crossing: {sections:?}"
            );
        }
    }
}

#[test]
fn an_analytic_pair_comes_back_exact_with_matching_pcurves() {
    // A plane through a cylinder's axis: two lines, and every description
    // agrees at the same parameter, which is the claim edges carry and
    // booleans rely on.
    let drum = cylinder(Vector::Z, 2.0);
    let cut = plane(Point::ORIGIN, Vector::X);
    let SurfaceIntersection::Along(curves) =
        intersect_surfaces(&drum, &cut, IntersectOptions::default(), T).unwrap()
    else {
        panic!("a plane through a cylinder meets it along curves");
    };
    assert_eq!(curves.len(), 2);
    for section in &curves {
        assert!(section.exact);
        assert!((section.tolerance - 0.0).abs() < f64::EPSILON);
        let on_a = section.on_a.as_ref().expect("a line has a cylinder pcurve");
        let on_b = section.on_b.as_ref().expect("and a plane pcurve");
        assert_same_parameter(section, &drum, on_a, 50);
        assert_same_parameter(section, &cut, on_b, 50);
    }
}

#[test]
fn an_oblique_cut_gives_the_ellipse_a_trig_pcurve_on_the_drum() {
    // The oblique ellipse's pcurve runs linearly in the chart angle and
    // sinusoidally in height (the trig-affine family), exactly,
    // same-parameter, both sides.
    let drum = cylinder(Vector::Z, 2.0);
    let angle: f64 = 0.5;
    let cut = plane(Point::ORIGIN, Vector::new(0.0, angle.sin(), angle.cos()));
    let SurfaceIntersection::Along(curves) =
        intersect_surfaces(&drum, &cut, IntersectOptions::default(), T).unwrap()
    else {
        panic!("an oblique plane meets the cylinder along its ellipse");
    };
    assert_eq!(curves.len(), 1);
    let section = &curves[0];
    assert!(section.exact);
    assert!(matches!(section.curve, Curve::Ellipse(_)));
    let on_drum = section
        .on_a
        .as_ref()
        .expect("the oblique ellipse now carries its cylinder pcurve");
    assert!(
        matches!(on_drum, PlanarCurve::Trig(_)),
        "the chart trace is trig-affine: {on_drum:?}"
    );
    assert_same_parameter(section, &drum, on_drum, 60);
    let on_plane = section.on_b.as_ref().expect("and its plane pcurve");
    assert_same_parameter(section, &cut, on_plane, 60);
}

#[test]
fn a_perpendicular_cut_gives_a_circle_with_a_straight_pcurve() {
    let drum = cylinder(Vector::Z, 2.0);
    let cut = plane(Point::new(0.0, 0.0, 1.0), Vector::Z);
    let SurfaceIntersection::Along(curves) =
        intersect_surfaces(&drum, &cut, IntersectOptions::default(), T).unwrap()
    else {
        panic!("expected curves");
    };
    assert_eq!(curves.len(), 1);
    let section = &curves[0];
    assert!(section.closed);
    assert!(matches!(section.curve, Curve::Circle(_)));
    // On the cylinder the circle is a horizontal line in (u, v).
    assert!(matches!(
        section.on_a.as_ref().unwrap(),
        PlanarCurve::Line(_)
    ));
    assert_same_parameter(section, &drum, section.on_a.as_ref().unwrap(), 60);
    assert_same_parameter(section, &cut, section.on_b.as_ref().unwrap(), 60);
}

#[test]
fn coaxial_cylinder_and_sphere_give_circles_with_pcurves_on_both() {
    let drum = cylinder(Vector::Z, 1.5);
    let ball = sphere(Point::ORIGIN, 3.0);
    let SurfaceIntersection::Along(curves) =
        intersect_surfaces(&drum, &ball, IntersectOptions::default(), T).unwrap()
    else {
        panic!("expected curves");
    };
    assert_eq!(curves.len(), 2);
    for section in &curves {
        assert!(section.exact);
        assert_same_parameter(section, &drum, section.on_a.as_ref().unwrap(), 40);
        assert_same_parameter(section, &ball, section.on_b.as_ref().unwrap(), 40);
    }
}

fn torus(origin: Point, axis: Vector, major: f64, minor: f64) -> SurfaceGeometry {
    let frame = Frame::new(
        origin,
        Direction::new(axis, T).unwrap(),
        Direction::from_cross(axis, Vector::new(0.3, 0.5, 0.9), T).unwrap(),
        T,
    )
    .unwrap();
    ogeom_geom::TorusSurface::new(ogeom_math::Torus::new(frame, major, minor, T).unwrap()).into()
}

#[test]
fn an_axis_normal_plane_meets_a_torus_in_two_parallels_with_pcurves() {
    let ring = torus(Point::ORIGIN, Vector::Z, 2.0, 0.5);
    let cut = plane(Point::new(0.0, 0.0, 0.3), Vector::Z);
    let SurfaceIntersection::Along(curves) =
        intersect_surfaces(&ring, &cut, IntersectOptions::default(), T).unwrap()
    else {
        panic!("an axis-normal plane through the tube meets it along curves");
    };
    assert_eq!(curves.len(), 2);
    let spread = 0.5_f64.mul_add(0.5, -(0.3 * 0.3)).sqrt();
    let mut radii: Vec<f64> = curves
        .iter()
        .map(|s| {
            let Curve::Circle(c) = &s.curve else {
                panic!("a parallel is a circle");
            };
            c.circle().radius()
        })
        .collect();
    radii.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert!((radii[0] - (2.0 - spread)).abs() < 1e-12);
    assert!((radii[1] - (2.0 + spread)).abs() < 1e-12);
    for section in &curves {
        assert!(section.exact);
        assert_same_parameter(section, &ring, section.on_a.as_ref().unwrap(), 48);
        assert_same_parameter(section, &cut, section.on_b.as_ref().unwrap(), 48);
    }
}

#[test]
fn the_plane_a_ball_rolls_on_touches_its_torus_along_the_circle_it_rolled() {
    // Tangency with length is reported as the curve it is (the way a
    // tangent plane reports its line on a cylinder), because the blend
    // machinery builds faces whose boundaries are exactly these circles,
    // and a Touching with no curve in it would read as a refusal upstream.
    let ring = torus(Point::ORIGIN, Vector::Z, 2.0, 0.5);
    let cut = plane(Point::new(0.0, 0.0, 0.5), Vector::Z);
    let SurfaceIntersection::Along(curves) =
        intersect_surfaces(&ring, &cut, IntersectOptions::default(), T).unwrap()
    else {
        panic!("the rolling plane touches along a circle, not at points");
    };
    assert_eq!(curves.len(), 1);
    let Curve::Circle(c) = &curves[0].curve else {
        panic!("the tangency is a circle");
    };
    assert!((c.circle().radius() - 2.0).abs() < 1e-12);
    assert_same_parameter(&curves[0], &ring, curves[0].on_a.as_ref().unwrap(), 48);
    assert_same_parameter(&curves[0], &cut, curves[0].on_b.as_ref().unwrap(), 48);
}

#[test]
fn a_coaxial_cylinder_meets_a_torus_in_two_parallels_and_touches_in_one() {
    let ring = torus(Point::ORIGIN, Vector::Z, 2.0, 0.5);
    let drum = cylinder(Vector::Z, 2.2);
    let SurfaceIntersection::Along(curves) =
        intersect_surfaces(&drum, &ring, IntersectOptions::default(), T).unwrap()
    else {
        panic!("a coaxial cylinder through the tube meets it along curves");
    };
    assert_eq!(curves.len(), 2);
    for section in &curves {
        assert!(section.exact);
        let Curve::Circle(c) = &section.curve else {
            panic!("a parallel is a circle");
        };
        assert!((c.circle().radius() - 2.2).abs() < 1e-12);
        assert_same_parameter(section, &drum, section.on_a.as_ref().unwrap(), 48);
        assert_same_parameter(section, &ring, section.on_b.as_ref().unwrap(), 48);
    }

    // Tangent at the tube's outer equator: one circle, with both pcurves.
    let grazing = cylinder(Vector::Z, 2.5);
    let SurfaceIntersection::Along(touch) =
        intersect_surfaces(&grazing, &ring, IntersectOptions::default(), T).unwrap()
    else {
        panic!("the grazing cylinder touches along the equator");
    };
    assert_eq!(touch.len(), 1);
    assert_same_parameter(&touch[0], &grazing, touch[0].on_a.as_ref().unwrap(), 48);
    assert_same_parameter(&touch[0], &ring, touch[0].on_b.as_ref().unwrap(), 48);
}

#[test]
fn coaxial_tori_are_the_same_or_meet_in_parallels() {
    let ring = torus(Point::ORIGIN, Vector::Z, 2.0, 0.5);
    assert!(matches!(
        intersect_surfaces(&ring, &ring.clone(), IntersectOptions::default(), T).unwrap(),
        SurfaceIntersection::Same
    ));

    // The same tube lifted half a radius: the profile circles cross
    // twice, and each crossing revolves into a parallel shared exactly.
    let lifted = torus(Point::new(0.0, 0.0, 0.5), Vector::Z, 2.0, 0.5);
    let SurfaceIntersection::Along(curves) =
        intersect_surfaces(&ring, &lifted, IntersectOptions::default(), T).unwrap()
    else {
        panic!("lifted coaxial tori meet along curves");
    };
    assert_eq!(curves.len(), 2);
    for section in &curves {
        assert!(section.exact);
        assert_same_parameter(section, &ring, section.on_a.as_ref().unwrap(), 48);
        assert_same_parameter(section, &lifted, section.on_b.as_ref().unwrap(), 48);
    }
}

#[test]
fn a_pair_with_no_closed_form_comes_back_fitted_with_pcurves() {
    // Crossed cylinders: the marched path, end to end through one call.
    let a = cylinder(Vector::Z, 1.0);
    let b = cylinder(Vector::X, 1.6);
    let options = IntersectOptions {
        tolerance: 1e-5,
        marching: Marching {
            chord: 1e-5,
            ..Marching::default()
        },
    };
    let SurfaceIntersection::Along(curves) = intersect_surfaces(&a, &b, options, T).unwrap() else {
        panic!("crossed cylinders meet along curves");
    };
    assert_eq!(curves.len(), 2);
    for section in &curves {
        assert!(!section.exact);
        assert!(section.closed);
        assert!(
            section.tolerance <= 1e-5 + 1e-4,
            "got {}",
            section.tolerance
        );
        assert!(section.on_a.is_some() && section.on_b.is_some());

        // The fitted curve lies on both cylinders to its stated tolerance.
        let (lo, hi) = section.curve.domain();
        for i in 0..=200 {
            #[allow(clippy::cast_precision_loss)]
            let t = lo + (hi - lo) * f64::from(i) / 200.0;
            let p = section.curve.point_at(t, T).unwrap();
            let (SurfaceGeometry::Cylinder(x), SurfaceGeometry::Cylinder(y)) = (&a, &b) else {
                unreachable!()
            };
            let off = x
                .cylinder()
                .distance_to(p)
                .abs()
                .max(y.cylinder().distance_to(p).abs());
            assert!(
                off <= section.tolerance * 2.0,
                "at t = {t} the fitted curve is {off:e} off, tolerance {}",
                section.tolerance
            );
        }
    }
}

/// A plane all but parallel to a drum's axis meets it in an ellipse ten
/// metres long, which crosses the drum's few units of height only in a
/// sliver of its turn. It is still a section of the two.
#[test]
fn a_plane_all_but_along_the_axis_still_meets_a_short_drum() {
    let drum = cylinder(Vector::Z, 1.0);
    let wall: SurfaceGeometry = PlaneSurface::over(
        Plane::through(
            Point::new(0.0, 0.6, 0.0),
            Direction::new(Vector::new(0.0, 1.0, 1e-4), T).unwrap(),
        ),
        (-1e9, 1e9),
        (-1e9, 1e9),
    )
    .unwrap()
    .into();
    let met = intersect_surfaces(&wall, &drum, IntersectOptions::default(), T).unwrap();
    let SurfaceIntersection::Along(sections) = met else {
        panic!("the wall crosses the drum: {met:?}");
    };
    assert_eq!(sections.len(), 1);
    let curve = &sections[0].curve;
    let (lo, hi) = curve.domain();
    let inside = (0..=100_000).any(|k| {
        let p = curve
            .point_at(lo + (hi - lo) * f64::from(k) / 100_000.0, T)
            .unwrap();
        p.z.abs() <= 4.0
    });
    assert!(inside, "and the section runs through the drum's height");
}

/// Every point of a section within its stated tolerance of both
/// surfaces, sampled along it.
fn on_both(section: &SectionCurve, a: &SurfaceGeometry, b: &SurfaceGeometry) {
    let (lo, hi) = section.curve.domain();
    for k in 0..=64 {
        let p = section
            .curve
            .point_at(lo + (hi - lo) * f64::from(k) / 64.0, T)
            .unwrap();
        for surface in [a, b] {
            let off = match surface {
                SurfaceGeometry::Plane(plane) => plane.plane().signed_distance_to(p).abs(),
                SurfaceGeometry::Cylinder(drum) => {
                    let axis = drum.cylinder().axis();
                    let rel = p - axis.location;
                    let d = axis.direction.vector();
                    ((rel - d * rel.dot(d)).magnitude() - drum.cylinder().radius()).abs()
                }
                _ => unreachable!("planes and drums only"),
            };
            assert!(
                off <= section.tolerance + 1e-9,
                "{p:?} is {off:e} off, stated {:e}",
                section.tolerance
            );
        }
    }
}

/// A plane leaning two hundred-thousandths off a drum's axis, grazing
/// it: the closed form's ellipse is fifty metres long, its parameter
/// too coarse for the drum's eight units of height. The two sections
/// come back as curves along that height, within their stated
/// tolerance of both surfaces.
#[test]
fn a_plane_all_but_along_a_drums_axis_meets_it_in_two_near_lines() {
    let drum = cylinder(Vector::Z, 1.0);
    let wall: SurfaceGeometry = PlaneSurface::over(
        Plane::through(
            Point::new(0.0, 0.99, 0.0),
            Direction::new(Vector::new(0.0, 1.0, 2e-5), T).unwrap(),
        ),
        (-1e9, 1e9),
        (-1e9, 1e9),
    )
    .unwrap()
    .into();
    let met = intersect_surfaces(&wall, &drum, IntersectOptions::default(), T).unwrap();
    let SurfaceIntersection::Along(sections) = met else {
        panic!("the wall crosses the drum: {met:?}");
    };
    assert_eq!(sections.len(), 2);
    for section in &sections {
        assert!(section.tolerance > 0.0 && section.tolerance <= 1e-5);
        on_both(section, &wall, &drum);
    }
}

/// Two drums whose axes lean five hundred-thousandths apart meet in two
/// curves all but straight, returned as such over the height they share
/// rather than marched.
#[test]
fn drums_all_but_parallel_meet_in_two_near_lines() {
    let drill = cylinder(Vector::Z, 1.0);
    let frame = Frame::new(
        Point::new(1.5, 0.0, 0.0),
        Direction::new(Vector::new(5e-5, 0.0, 1.0), T).unwrap(),
        Direction::X,
        T,
    )
    .unwrap();
    let bore: SurfaceGeometry =
        CylinderSurface::new(Cylinder::new(frame, 1.0, T).unwrap(), (-3.0, 3.0))
            .unwrap()
            .into();
    let met = intersect_surfaces(&drill, &bore, IntersectOptions::default(), T).unwrap();
    let SurfaceIntersection::Along(sections) = met else {
        panic!("the drums cross: {met:?}");
    };
    assert_eq!(sections.len(), 2);
    for section in &sections {
        assert!(!section.exact && section.tolerance <= 1e-5);
        let (lo, hi) = section.curve.domain();
        let (p, q) = (
            section.curve.point_at(lo, T).unwrap(),
            section.curve.point_at(hi, T).unwrap(),
        );
        assert!(
            (p.z - q.z).abs() > 5.9,
            "over the shared height: {p:?} {q:?}"
        );
        on_both(section, &drill, &bore);
    }
}

/// The near-parallel drums above, built in micrometres, millimetres,
/// inches and metres: each time two curves over the whole shared height,
/// stated to the same tolerance in millimetres. The bound they are held
/// to follows the unit.
#[test]
fn drums_all_but_parallel_meet_alike_in_every_unit() {
    let meet = |mm_per_unit: f64| -> Vec<(f64, f64)> {
        let tol = Tolerances::with_scale(mm_per_unit).unwrap();
        let u = |mm: f64| mm / mm_per_unit;
        let drill_frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, tol).unwrap();
        let drill: SurfaceGeometry = CylinderSurface::new(
            Cylinder::new(drill_frame, u(1.0), tol).unwrap(),
            (u(-4.0), u(4.0)),
        )
        .unwrap()
        .into();
        let frame = Frame::new(
            Point::new(u(1.5), 0.0, 0.0),
            Direction::new(Vector::new(5e-5, 0.0, 1.0), tol).unwrap(),
            Direction::X,
            tol,
        )
        .unwrap();
        let bore: SurfaceGeometry = CylinderSurface::new(
            Cylinder::new(frame, u(1.0), tol).unwrap(),
            (u(-3.0), u(3.0)),
        )
        .unwrap()
        .into();
        let options = IntersectOptions {
            tolerance: tol.confusion(),
            marching: crate::march::Marching {
                chord: tol.confusion() * 10.0,
                ..Default::default()
            },
        };
        let met = intersect_surfaces(&drill, &bore, options, tol).unwrap();
        let SurfaceIntersection::Along(sections) = met else {
            panic!("{mm_per_unit} mm per unit: the drums cross: {met:?}");
        };
        sections
            .iter()
            .map(|section| {
                let (lo, hi) = section.curve.domain();
                let (p, q) = (
                    section.curve.point_at(lo, tol).unwrap(),
                    section.curve.point_at(hi, tol).unwrap(),
                );
                (
                    section.tolerance * mm_per_unit,
                    (p.z - q.z).abs() * mm_per_unit,
                )
            })
            .collect()
    };
    let at_mm = meet(1.0);
    assert_eq!(at_mm.len(), 2);
    for mm_per_unit in [1e-3, 25.4, 1e3] {
        let here = meet(mm_per_unit);
        assert_eq!(here.len(), 2, "{mm_per_unit} mm per unit: {here:?}");
        for (&(stated, height), &(stated_mm, _)) in here.iter().zip(&at_mm) {
            assert!(
                height > 5.9,
                "{mm_per_unit} mm per unit: a section over {height} mm of the 6"
            );
            assert!(
                (stated - stated_mm).abs() <= stated_mm * 1e-3,
                "{mm_per_unit} mm per unit: stated {stated:e} mm, against {stated_mm:e}"
            );
        }
    }
}

#[test]
fn exact_lines_are_clipped_to_the_surfaces_extents() {
    // The analytic layer answers for the unbounded geometry; the surfaces
    // are finite. A section line a billion units long is not something an
    // edge can be built on, and one wholly outside the extents is a
    // phantom.
    let drum = cylinder(Vector::Z, 2.0);
    let cut = plane(Point::ORIGIN, Vector::X);
    let SurfaceIntersection::Along(curves) =
        intersect_surfaces(&drum, &cut, IntersectOptions::default(), T).unwrap()
    else {
        panic!("expected curves");
    };
    for section in &curves {
        let (lo, hi) = section.curve.domain();
        // Bounded by the cylinder's height, not by LINE_EXTENT.
        assert!(
            hi - lo <= 8.0 + 1e-9,
            "the line was not clipped: [{lo}, {hi}]"
        );
        let start = section.curve.point_at(lo, T).unwrap();
        let end = section.curve.point_at(hi, T).unwrap();
        assert!(start.z >= -4.0 - 1e-9 && end.z <= 4.0 + 1e-9);
    }

    // A circle at a height the bounded cylinder does not reach is not an
    // intersection of these surfaces, however truly the unbounded ones
    // meet there.
    let high = plane(Point::new(0.0, 0.0, 10.0), Vector::Z);
    assert_eq!(
        intersect_surfaces(&drum, &high, IntersectOptions::default(), T).unwrap(),
        SurfaceIntersection::Apart
    );
}

#[test]
fn the_degenerate_answers_pass_through() {
    assert_eq!(
        intersect_surfaces(
            &sphere(Point::ORIGIN, 1.0),
            &sphere(Point::new(5.0, 0.0, 0.0), 1.0),
            IntersectOptions::default(),
            T
        )
        .unwrap(),
        SurfaceIntersection::Apart
    );
    assert_eq!(
        intersect_surfaces(
            &sphere(Point::ORIGIN, 1.0),
            &sphere(Point::ORIGIN, 1.0),
            IntersectOptions::default(),
            T
        )
        .unwrap(),
        SurfaceIntersection::Same
    );
    assert!(matches!(
        intersect_surfaces(
            &plane(Point::ORIGIN, Vector::Z),
            &sphere(Point::new(0.0, 0.0, 2.0), 2.0),
            IntersectOptions::default(),
            T
        )
        .unwrap(),
        SurfaceIntersection::Touching(ref p) if p.len() == 1
    ));
}

#[test]
fn unusable_options_are_refused() {
    let a = sphere(Point::ORIGIN, 1.0);
    let b = plane(Point::ORIGIN, Vector::Z);
    for tolerance in [0.0, -1.0, f64::NAN] {
        let options = IntersectOptions {
            tolerance,
            ..IntersectOptions::default()
        };
        assert!(intersect_surfaces(&a, &b, options, T).is_err());
    }
}

#[test]
fn a_circle_wound_against_the_axis_keeps_its_pcurve_same_parameter() {
    // A plane whose normal opposes the cylinder's axis cuts a circle
    // wound against the cylinder's `u`, and the pcurve must run in `-u`
    // with it. Written `+u` unconditionally, the pcurve evaluates half a
    // turn away from the curve and every face built on the section tears
    // in parameter space. Both windings are pinned by lifting the pcurve
    // through the surface and demanding the curve's own point back.
    let drum: SurfaceGeometry = CylinderSurface::new(
        Cylinder::new(
            Frame::new(Point::new(2.0, 2.0, -1.0), Direction::Z, Direction::X, T).unwrap(),
            0.5,
            T,
        )
        .unwrap(),
        (0.0, 3.0),
    )
    .unwrap()
    .into();
    for normal in [Direction::Z, -Direction::Z] {
        let frame = Frame::new(Point::ORIGIN, normal, Direction::X, T).unwrap();
        let ground: SurfaceGeometry =
            PlaneSurface::over(Plane::new(frame), (-4.0, 4.0), (-4.0, 4.0))
                .unwrap()
                .into();
        let met = intersect_surfaces(&ground, &drum, IntersectOptions::default(), T).unwrap();
        let SurfaceIntersection::Along(curves) = met else {
            panic!("a plane through a cylinder sections it");
        };
        for sc in &curves {
            let pcurve = sc
                .on_b
                .as_ref()
                .expect("a circle on its cylinder has a pcurve");
            let (lo, hi) = sc.curve.domain();
            for i in 0..8 {
                let t = lo + (hi - lo) * f64::from(i) / 8.0;
                let p3 = sc.curve.point_at(t, T).unwrap();
                let uv = pcurve.point_at(t, T).unwrap();
                let lifted = drum
                    .point_at(uv.x.rem_euclid(core::f64::consts::TAU), uv.y, T)
                    .unwrap();
                assert!(
                    p3.distance(lifted) < 1e-9,
                    "normal {normal:?}, t {t}: pcurve lifts {lifted:?} against {p3:?}"
                );
            }
        }
    }
}

#[test]
fn a_circle_on_a_left_handed_frame_keeps_its_pcurve_same_parameter() {
    // A mirrored circle stands on a left-handed frame: its parameter
    // runs from `x` towards a `y` that turns clockwise about `z`. Read
    // by `z` alone, its pcurve runs the other way round the axis from
    // the curve, and lifts to the circle's mirror image across its `x`.
    // Each circle is taken on both frames through its `x`, and its
    // pcurve lifted through the surface must give the curve's own point
    // back at every parameter.
    use ogeom_geom::ConeSurface;
    let cone: SurfaceGeometry = ConeSurface::new(
        ogeom_math::Cone::new(Frame::WORLD, 1.0, core::f64::consts::FRAC_PI_6, T).unwrap(),
        (-1.0, 3.0),
    )
    .unwrap()
    .into();
    let on = |centre: Point, normal: Direction, radius: f64| {
        (Frame::new(centre, normal, Direction::X, T).unwrap(), radius)
    };
    let cases = [
        (
            cylinder(Vector::Z, 2.0),
            on(Point::new(0.0, 0.0, 1.0), Direction::Z, 2.0),
        ),
        (
            sphere(Point::ORIGIN, 2.0),
            on(Point::new(0.0, 0.0, 1.0), Direction::Z, 3.0_f64.sqrt()),
        ),
        (
            cone.clone(),
            on(
                Point::new(0.0, 0.0, 1.0),
                Direction::Z,
                1.0 + core::f64::consts::FRAC_PI_6.tan(),
            ),
        ),
        (
            torus(Point::ORIGIN, Vector::Z, 2.0, 0.5),
            on(Point::ORIGIN, Direction::Z, 2.5),
        ),
        (
            torus(Point::ORIGIN, Vector::Z, 2.0, 0.5),
            on(Point::new(2.0, 0.0, 0.0), Direction::Y, 0.5),
        ),
    ];
    for (surface, (frame, radius)) in &cases {
        for frame in [*frame, frame.mirrored()] {
            let circle: Curve =
                ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, *radius, T).unwrap())
                    .into();
            let pcurve = exact_pcurve_of(&circle, surface, T)
                .expect("a circle of the surface has a closed-form pcurve");
            for i in 0..=8 {
                let t = core::f64::consts::TAU * f64::from(i) / 8.0;
                let uv = pcurve.point_at(t, T).unwrap();
                let lifted = surface
                    .point_at(uv.x.rem_euclid(core::f64::consts::TAU), uv.y, T)
                    .or_else(|_| surface.point_at(uv.x, uv.y, T))
                    .unwrap();
                let p3 = circle.point_at(t, T).unwrap();
                // Both sides are closed forms of one point: rounding
                // only.
                assert!(
                    p3.distance(lifted) < 1e-9,
                    "{:?} frame, t {t}: pcurve lifts {lifted:?} against {p3:?}",
                    frame.handedness()
                );
            }
        }
    }
}

/// A surface on a left-handed (mirrored) frame turns its angle `u`
/// about `-z`: a circle round its axis that turns about `+z` runs down
/// `u`, not up it. Each surface is taken on both frames through its own
/// `x`, each circle on it on both of its own, and the circle's pcurve
/// lifted through the surface must give the curve's own point back at
/// every parameter.
#[test]
fn a_circle_on_a_left_handed_surface_keeps_its_pcurve_same_parameter() {
    use ogeom_geom::{ConeSurface, TorusSurface};
    let on = |centre: Point, normal: Direction, radius: f64| {
        (Frame::new(centre, normal, Direction::X, T).unwrap(), radius)
    };
    let cylinder = |frame: Frame| -> SurfaceGeometry {
        CylinderSurface::new(Cylinder::new(frame, 2.0, T).unwrap(), (-4.0, 4.0))
            .unwrap()
            .into()
    };
    let cone = |frame: Frame| -> SurfaceGeometry {
        ConeSurface::new(
            ogeom_math::Cone::new(frame, 1.0, core::f64::consts::FRAC_PI_6, T).unwrap(),
            (-1.0, 3.0),
        )
        .unwrap()
        .into()
    };
    let sphere = |frame: Frame| -> SurfaceGeometry {
        SphereSurface::new(Sphere::new(frame, 2.0, T).unwrap()).into()
    };
    let torus = |frame: Frame| -> SurfaceGeometry {
        TorusSurface::new(ogeom_math::Torus::new(frame, 2.0, 0.5, T).unwrap()).into()
    };
    type Make<'a> = &'a dyn Fn(Frame) -> SurfaceGeometry;
    let surfaces: [(Make, Vec<(Frame, f64)>); 4] = [
        (
            &cylinder,
            vec![on(Point::new(0.0, 0.0, 1.0), Direction::Z, 2.0)],
        ),
        (
            &cone,
            vec![on(
                Point::new(0.0, 0.0, 1.0),
                Direction::Z,
                1.0 + core::f64::consts::FRAC_PI_6.tan(),
            )],
        ),
        (
            &sphere,
            vec![
                on(Point::new(0.0, 0.0, 1.0), Direction::Z, 3.0_f64.sqrt()),
                on(Point::ORIGIN, Direction::Y, 2.0),
            ],
        ),
        (
            &torus,
            vec![
                on(Point::ORIGIN, Direction::Z, 2.5),
                on(Point::new(0.0, 0.0, 0.5), Direction::Z, 2.0),
                on(Point::new(2.0, 0.0, 0.0), Direction::Y, 0.5),
            ],
        ),
    ];
    let tau = core::f64::consts::TAU;
    for (make, circles) in &surfaces {
        for surface_frame in [Frame::WORLD, Frame::WORLD.mirrored()] {
            let surface = make(surface_frame);
            for (frame, radius) in circles {
                for frame in [*frame, frame.mirrored()] {
                    let circle: Curve = ogeom_geom::CircleCurve::new(
                        ogeom_math::Circle::new(frame, *radius, T).unwrap(),
                    )
                    .into();
                    // A meridian's half is imaged over its own range.
                    let range = if frame.z().vector().dot(Vector::Z).abs() < 0.5 {
                        let half = core::f64::consts::FRAC_PI_2 - 0.1;
                        (-half, half)
                    } else {
                        (0.0, tau)
                    };
                    let pcurve = exact_pcurve_over(&circle, range, &surface, T)
                        .expect("a circle of the surface has a closed-form pcurve");
                    for i in 0..=8 {
                        let t = (range.1 - range.0).mul_add(f64::from(i) / 8.0, range.0);
                        let uv = pcurve.point_at(t, T).unwrap();
                        let lifted = surface
                            .point_at(uv.x.rem_euclid(tau), uv.y, T)
                            .or_else(|_| {
                                surface.point_at(uv.x.rem_euclid(tau), uv.y.rem_euclid(tau), T)
                            })
                            .unwrap();
                        let p3 = circle.point_at(t, T).unwrap();
                        // Both sides are closed forms of one point:
                        // rounding only.
                        assert!(
                            p3.distance(lifted) < 1e-9,
                            "{:?} surface, {:?} circle {frame:?}, t {t}: pcurve lifts \
                             {lifted:?} against {p3:?}",
                            surface_frame.handedness(),
                            frame.handedness()
                        );
                    }
                }
            }
        }
    }
}

/// A plane through a ball's own axis cuts a meridian. The whole circle has
/// no chart image (its longitude jumps half a turn at each pole), but
/// each half is a straight line in the chart, exactly, at the circle's own
/// parameter. Pinned by lifting the line back through the sphere and
/// demanding the circle's point, on every half of every orientation.
#[test]
fn a_meridian_half_has_an_exact_line_for_a_pcurve() {
    use ogeom_geom::Surface as _;
    let half = core::f64::consts::PI;
    for (centre, radius) in [(Point::ORIGIN, 4.0), (Point::new(1.0, -2.0, 0.5), 1.25)] {
        let ball = sphere(centre, radius);
        let SurfaceGeometry::Sphere(s) = &ball else {
            panic!("a sphere surface");
        };
        // Three planes through the axis, at different azimuths, so the
        // constant longitude is not accidentally zero.
        for azimuth in [0.0_f64, 0.7, 2.4] {
            let normal = Vector::new(-azimuth.sin(), azimuth.cos(), 0.0);
            let cut = plane(centre, normal);
            let SurfaceIntersection::Along(curves) =
                intersect_surfaces(&ball, &cut, IntersectOptions::default(), T).unwrap()
            else {
                panic!("a plane through the centre meets the ball along a circle");
            };
            assert_eq!(curves.len(), 1, "one great circle");
            let circle = &curves[0].curve;
            assert!(curves[0].exact);
            // The whole circle has no chart image; each half does.
            assert!(
                exact_pcurve_over(circle, circle.domain(), &ball, T).is_none(),
                "the whole meridian has no single chart image"
            );
            for (lo, hi) in [(0.0, half), (half, 2.0 * half), (0.3, half - 0.1)] {
                let pcurve = exact_pcurve_over(circle, (lo, hi), &ball, T)
                    .expect("half a meridian has an exact pcurve");
                assert!(
                    matches!(pcurve, PlanarCurve::Line(_)),
                    "and it is a straight line in the chart"
                );
                for i in 0..=16 {
                    let t = (hi - lo).mul_add(f64::from(i) / 16.0, lo);
                    let want = circle.point_at(t, T).unwrap();
                    let uv = pcurve.point_at(t, T).unwrap();
                    assert!(
                        uv.y >= -half.mul_add(0.5, 1e-12) && uv.y <= half.mul_add(0.5, 1e-12),
                        "the latitude stays inside the chart: {}",
                        uv.y
                    );
                    let lifted = ball
                        .point_at(uv.x.rem_euclid(core::f64::consts::TAU), uv.y, T)
                        .unwrap();
                    assert!(
                        want.distance(lifted) < 1e-9,
                        "azimuth {azimuth}, t {t}: {lifted:?} against {want:?}"
                    );
                }
            }
            // A range straddling a pole has none, and says so rather than
            // answering for one side.
            assert!(
                exact_pcurve_over(circle, (half - 0.2, half + 0.2), &ball, T).is_none(),
                "a range across a pole has no one line"
            );
            let _ = s;
        }
    }
}

/// A half meridian whose ends were read off the poles by projection
/// runs a few nanoradians past them. That is the projection's own
/// error, far inside the confusion distance, and the half is still the
/// straight line it is, lifting onto the circle across the whole range.
#[test]
fn a_meridian_half_read_slightly_past_its_poles_is_still_a_line() {
    let half = core::f64::consts::PI;
    let ball = sphere(Point::new(1.0, -2.0, 0.5), 0.2);
    let cut = plane(
        Point::new(1.0, -2.0, 0.5),
        Vector::new(-0.7_f64.sin(), 0.7_f64.cos(), 0.0),
    );
    let SurfaceIntersection::Along(curves) =
        intersect_surfaces(&ball, &cut, IntersectOptions::default(), T).unwrap()
    else {
        panic!("a plane through the centre meets the ball along a circle");
    };
    let circle = &curves[0].curve;
    let SurfaceGeometry::Sphere(s) = &ball else {
        panic!("a sphere surface");
    };
    for over in [2e-9, 1e-8, 1e-7] {
        for (lo, hi) in [(-over, half + over), (half - over, 2.0 * half + over)] {
            let pcurve = exact_pcurve_over(circle, (lo, hi), &ball, T)
                .unwrap_or_else(|| panic!("{over} past the poles: no line"));
            for i in 0..=16 {
                let t = (hi - lo).mul_add(f64::from(i) / 16.0, lo);
                let uv = pcurve.point_at(t, T).unwrap();
                let lifted = ogeom_math::elementary::sphere_at(&s.sphere(), uv.x, uv.y).point;
                let want = circle.point_at(t, T).unwrap();
                assert!(
                    want.distance(lifted) < 1e-9,
                    "{over}, t {t}: {lifted:?} against {want:?}"
                );
            }
        }
    }
}

/// A trim says *where* on a curve, not what it is. The basis carries the
/// shape and the trim shares its parameter, so a trimmed curve's pcurve is
/// the basis's own pcurve trimmed the same way, on every surface, since
/// the answer does not depend on the surface at all.
///
/// A fillet's own end cap is a plane and the edges bounding it are trimmed
/// curves. Without this, the boolean refuses the coincidence because it
/// cannot put a trimmed curve into a chart it plainly lies in.
#[test]
fn a_trimmed_curve_carries_its_basis_pcurve_trimmed_the_same_way() {
    use ogeom_geom::TrimmedCurve;
    let drum = cylinder(Vector::Z, 2.0);
    let ground = plane(Point::new(0.0, 0.0, 1.0), Vector::Z);
    // The circle where they meet, and a quarter of it.
    let SurfaceIntersection::Along(curves) =
        intersect_surfaces(&drum, &ground, IntersectOptions::default(), T).unwrap()
    else {
        panic!("a plane across a cylinder meets it in a circle");
    };
    let whole = curves[0].curve.clone();
    let (lo, hi) = whole.domain();
    let quarter: Curve = TrimmedCurve::new(whole.clone(), lo + 0.3, lo + (hi - lo) / 4.0, T)
        .unwrap()
        .into();

    for surface in [&drum, &ground] {
        let full = exact_pcurve_of(&whole, surface, T).expect("the whole circle has one");
        let part = exact_pcurve_of(&quarter, surface, T).expect("and so does a quarter of it");
        // Same parameter, same point: the trim changed the range and
        // nothing else.
        let (a, b) = quarter.domain();
        for i in 0..=8 {
            let t = (b - a).mul_add(f64::from(i) / 8.0, a);
            let (whole_at, part_at) = (full.point_at(t, T).unwrap(), part.point_at(t, T).unwrap());
            assert!(
                whole_at.distance(part_at) < 1e-12,
                "the trim carries the basis: {whole_at:?} against {part_at:?}"
            );
            // And it lifts back onto the curve it came from.
            let lifted = surface
                .point_at(part_at.x.rem_euclid(core::f64::consts::TAU), part_at.y, T)
                .or_else(|_| surface.point_at(part_at.x, part_at.y, T))
                .unwrap();
            assert!(
                lifted.distance(quarter.point_at(t, T).unwrap()) < 1e-9,
                "same-parameter, still"
            );
        }
    }
}

/// An arc whose range runs past the end of its circle's turn (from late
/// in the turn across the circle's origin) has a pcurve on a surface of
/// revolution over that whole range, the same point at every parameter
/// of it.
#[test]
fn an_arc_across_its_circles_origin_has_a_pcurve_over_its_range() {
    let drum = cylinder(Vector::Z, 2.0);
    let ball = sphere(Point::ORIGIN, 2.0);
    let ground = plane(Point::ORIGIN, Vector::Z);
    for surface in [&drum, &ball] {
        let SurfaceIntersection::Along(curves) =
            intersect_surfaces(surface, &ground, IntersectOptions::default(), T).unwrap()
        else {
            panic!("a plane through the axis's normal meets it in a circle");
        };
        let circle = curves[0].curve.clone();
        let tau = core::f64::consts::TAU;
        for range in [(4.7, tau + 1.0), (-1.0, 1.5)] {
            let pcurve = exact_pcurve_over(&circle, range, surface, T).expect("a parallel");
            for i in 0..=8 {
                let t = (range.1 - range.0).mul_add(f64::from(i) / 8.0, range.0);
                let at = pcurve.point_at(t, T).unwrap();
                let lifted = surface.point_at(at.x.rem_euclid(tau), at.y, T).unwrap();
                assert!(
                    lifted.distance(circle.point_at(t, T).unwrap()) < 1e-9,
                    "{range:?} at {t}"
                );
            }
        }
    }
}

/// A plane through a cone's apex: tangent, it touches along one ruling;
/// steeper, it holds two; shallower, it meets the apex alone. Every
/// ruling lies on both surfaces and stays within the cone's window.
#[test]
fn a_plane_through_a_cones_apex_holds_its_rulings() {
    use ogeom_geom::ConeSurface;
    let frame = Frame::new(
        Point::new(100.0, 200.0, 300.0),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let cone = ogeom_math::Cone::new(frame, 10.0, core::f64::consts::FRAC_PI_4, T).unwrap();
    let surface: SurfaceGeometry = ConeSurface::new(cone, (-5.0, 50.0)).unwrap().into();
    let apex = Point::new(100.0, 200.0, 290.0);
    let plane = |normal: Vector| -> SurfaceGeometry {
        PlaneSurface::new(Plane::through(apex, Direction::new(normal, T).unwrap())).into()
    };
    let cases = [
        (Vector::new(1.0, 0.0, -1.0), 1, true),
        (Vector::new(1.0, 0.0, 0.0), 2, false),
    ];
    for (normal, count, tangent) in cases {
        let cut = plane(normal);
        let SurfaceIntersection::Along(sections) =
            intersect_surfaces(&surface, &cut, IntersectOptions::default(), T).unwrap()
        else {
            panic!("{normal:?}: rulings");
        };
        assert_eq!(sections.len(), count, "{normal:?}");
        for section in &sections {
            assert_eq!(section.tangential, tangent, "{normal:?}");
            let (lo, hi) = section.curve.domain();
            for k in 0..=4 {
                let p = section
                    .curve
                    .point_at(lo + (hi - lo) * f64::from(k) / 4.0, T)
                    .unwrap();
                assert!(cone.distance_to(p) < 1e-9, "{p:?} on the cone");
                let height = p.z - 300.0;
                assert!(
                    (-5.0 - 1e-9..=50.0 + 1e-9).contains(&height),
                    "{p:?} in the window"
                );
            }
        }
    }
    let shallow = plane(Vector::new(0.2, 0.0, 1.0));
    assert!(matches!(
        intersect_surfaces(&surface, &shallow, IntersectOptions::default(), T).unwrap(),
        SurfaceIntersection::Touching(_) | SurfaceIntersection::Apart
    ));
}

#[test]
fn a_far_stated_ruling_reads_its_angle_on_the_used_nappe() {
    use ogeom_geom::ConeSurface;
    // A 45-degree cone opening along +z, reference radius 24 at the
    // frame's origin; a ruling at chart angle 0.01, exactly as a real
    // file states it: the line's own origin parked seven hundred
    // kilometres down the infinite line, past the apex on the other
    // nappe. Only the used range may vote on the angle, or the pcurve
    // lands half a turn away and the face triangulates as a fan across
    // the whole chart.
    let cone = ogeom_math::Cone::new(Frame::WORLD, 24.0, core::f64::consts::FRAC_PI_4, T).unwrap();
    let surface: SurfaceGeometry = ConeSurface::new(cone, (-1e5, 1e5)).unwrap().into();
    let u_true = 0.01_f64;
    let radial = Vector::new(u_true.cos(), u_true.sin(), 0.0);
    // The ruling climbs outward at 45 degrees; its stated origin sits
    // far beyond the apex (z = -24 on this cone), on the other nappe.
    let direction = Direction::new((radial + Vector::new(0.0, 0.0, 1.0)) / 2f64.sqrt(), T).unwrap();
    let far = -7.0e5;
    let origin = Point::ORIGIN + radial * 24.0 + direction.vector() * far;
    let line = ogeom_geom::LineCurve::over(
        ogeom_math::Axis::new(origin, direction),
        far.abs() - 1.0,
        far.abs() + 1.0,
    )
    .unwrap();
    let curve: Curve = line.into();
    let range = ogeom_geom::Curve3d::domain(&curve);
    let pcurve = exact_pcurve_over(&curve, range, &surface, T).expect("a ruling inverts");
    let at = pcurve.point_at(range.0, T).unwrap();
    let tau = core::f64::consts::TAU;
    let gap = (at.x - u_true)
        .rem_euclid(tau)
        .min(tau - (at.x - u_true).rem_euclid(tau));
    assert!(
        gap < 1e-6,
        "the ruling's chart angle must be the used side's: got u {} against {u_true}",
        at.x
    );
}

/// A thin drum crossing a wide one obliquely, its far side passing two
/// hundredths of a millimetre inside the wide wall: two loops (the
/// second cut short by the wide drum's end), each turning sharply at
/// the tip where the drums all but touch. Each comes back as curves
/// within a few microns of both drums; the whole first loop fitted as
/// one misses its trace by millimetres.
#[test]
fn loops_turning_sharply_where_drums_all_but_touch_fit_in_pieces() {
    let drum = |origin: Point, axis: Vector, x: Vector, radius: f64, height: (f64, f64)| {
        let frame = Frame::new(
            origin,
            Direction::new(axis, T).unwrap(),
            Direction::new(x, T).unwrap(),
            T,
        )
        .unwrap();
        let cylinder = Cylinder::new(frame, radius, T).unwrap();
        (
            cylinder,
            SurfaceGeometry::from(CylinderSurface::new(cylinder, height).unwrap()),
        )
    };
    let radius = 3.175;
    let (thin_drum, thin) = drum(
        Point::new(10.994_218_762_109_735, 53.975, -209.55),
        Vector::new(0.0, 0.0, -1.0),
        Vector::new(-1.0, 0.0, 0.0),
        radius,
        (-1000.0, 1000.0),
    );
    let (wide_drum, wide) = drum(
        Point::new(
            -14.478_610_818_124_423,
            3.999_371_635_181_902,
            -277.138_401_510_994_7,
        ),
        Vector::new(
            -0.565_016_635_381_368_8,
            0.528_780_602_945_684_7,
            0.633_361_883_673_714_3,
        ),
        Vector::new(0.0, 0.767_637_390_304_296_3, -0.640_884_417_821_817),
        57.088_766_757_544_09,
        (0.0, 171.306_147_621_762_6),
    );
    let options = IntersectOptions {
        tolerance: 1e-5,
        marching: crate::Marching {
            chord: 1e-5,
            ..crate::Marching::default()
        },
    };
    let SurfaceIntersection::Along(curves) = intersect_surfaces(&thin, &wide, options, T).unwrap()
    else {
        panic!("the drums cross");
    };
    let mut length = 0.0;
    for section in &curves {
        assert!(!section.tangential);
        assert!(
            section.tolerance < 1e-3,
            "a section states {} of doubt",
            section.tolerance
        );
        let (lo, hi) = section.curve.domain();
        let mut previous = section.curve.point_at(lo, T).unwrap();
        for i in 1..=400 {
            let t = lo + (hi - lo) * f64::from(i) / 400.0;
            let p = section.curve.point_at(t, T).unwrap();
            let off = thin_drum
                .distance_to(p)
                .abs()
                .max(wide_drum.distance_to(p).abs());
            assert!(off < 1e-3, "a section stands {off} off the drums");
            length += previous.distance(p);
            previous = p;
        }
    }
    // Each loop runs the thin drum's girth stretched along the wide
    // wall: the two together far longer than two girths.
    assert!(
        length > 4.0 * core::f64::consts::PI * radius,
        "the sections cover {length}"
    );
}

#[test]
fn coincidence_is_measured_over_the_overlap_and_nowhere_else() {
    // Patches restated from planes: the geometry no longer says "plane",
    // which is the whole reason this measurement exists.
    let patch = |plane: ogeom_math::Plane, u: (f64, f64), v: (f64, f64)| {
        let surface: SurfaceGeometry = PlaneSurface::over(plane, u, v).unwrap().into();
        SurfaceGeometry::from(surface.to_bspline(T).unwrap())
    };
    let reach = T.confusion() * 1e2;

    // Two windows on one plane, overlapping over a quarter of each. They
    // are the same surface exactly where they meet, which is the claim.
    let here = patch(ogeom_math::Plane::XY, (0.0, 10.0), (0.0, 10.0));
    let over = patch(ogeom_math::Plane::XY, (5.0, 15.0), (5.0, 15.0));
    assert!(surfaces_coincide(&here, &over, reach, T));

    // The same plane lifted clear of itself is not the same surface, and
    // a plane square to it crosses rather than coincides: the case that
    // must keep marching, since a crossing has a section to find.
    let above = patch(
        ogeom_math::Plane::new(
            Frame::new(Point::new(0.0, 0.0, 1.0), Direction::Z, Direction::X, T).unwrap(),
        ),
        (0.0, 10.0),
        (0.0, 10.0),
    );
    assert!(!surfaces_coincide(&here, &above, reach, T));
    let across = patch(
        ogeom_math::Plane::new(
            Frame::new(Point::new(5.0, 0.0, 0.0), Direction::X, Direction::Y, T).unwrap(),
        ),
        (0.0, 10.0),
        (0.0, 10.0),
    );
    assert!(!surfaces_coincide(&here, &across, reach, T));
}

/// A curve offset square to a plane's normal, and a parabola, lying in
/// the plane, have exact pcurves on it, the same point at every
/// parameter: an offset of a B-spline and of a circle, the reference
/// along the normal or against it, the distance either sign. An
/// offset whose reference leans off the normal leaves the plane and
/// has none.
#[test]
fn an_offset_square_to_a_plane_and_a_parabola_have_pcurves_on_it() {
    use ogeom_geom::{BSplineCurve, CircleCurve, OffsetCurve, ParabolaCurve};
    let normal = Vector::new(0.3, -0.5, 0.8);
    let up = Direction::new(normal, T).unwrap();
    let origin = Point::new(1.0, 2.0, -0.5);
    let ground = plane(origin, normal);
    let frame = Frame::new(
        origin,
        up,
        Direction::new(Vector::new(1.0, 0.0, -0.375), T).unwrap(),
        T,
    )
    .unwrap();
    let on = |x: f64, y: f64| frame.origin() + frame.x().vector() * x + frame.y().vector() * y;
    let knots = ogeom_math::KnotVector::clamped_uniform(3, 5).unwrap();
    let wiggle: Curve = BSplineCurve::new(
        knots,
        vec![
            on(0.0, 0.0),
            on(1.0, 1.0),
            on(2.0, -0.5),
            on(3.0, 0.5),
            on(4.0, 0.0),
        ],
        T,
    )
    .unwrap()
    .into();
    let round: Curve = CircleCurve::new(ogeom_math::Circle::new(frame, 1.5, T).unwrap()).into();
    let parabola: Curve =
        ParabolaCurve::over(ogeom_math::Parabola::new(frame, 0.7, T).unwrap(), -1.5, 2.0)
            .unwrap()
            .into();
    let mut curves = vec![parabola];
    for basis in [wiggle, round] {
        for reference in [up, -up] {
            for distance in [0.4, -0.3] {
                let offset = OffsetCurve::new(basis.clone(), distance, reference).unwrap();
                curves.push(Curve::Offset(Box::new(offset)));
            }
        }
    }
    for curve in &curves {
        let pcurve = exact_pcurve_of(curve, &ground, T).expect("it lies in the plane");
        let (lo, hi) = curve.domain();
        for i in 0..=16 {
            let t = (hi - lo).mul_add(f64::from(i) / 16.0, lo);
            let at = pcurve.point_at(t, T).unwrap();
            let lifted = ground.point_at(at.x, at.y, T).unwrap();
            let point = curve.point_at(t, T).unwrap();
            assert!(
                lifted.distance(point) < 1e-9,
                "{curve:?} at {t}: {lifted:?} against {point:?}"
            );
        }
    }
    // Leaned by `ε`, the reference lifts a point offset `d` off the
    // plane by up to `d tan ε`, here past the confusion distance.
    let leaned = Direction::new(normal + frame.x().vector() * 0.05, T).unwrap();
    let knots = ogeom_math::KnotVector::clamped_uniform(3, 4).unwrap();
    let straight: Curve = BSplineCurve::new(
        knots,
        vec![on(0.0, 0.0), on(1.0, 0.0), on(2.0, 0.0), on(3.0, 0.0)],
        T,
    )
    .unwrap()
    .into();
    let off = Curve::Offset(Box::new(OffsetCurve::new(straight, 0.4, leaned).unwrap()));
    assert!(exact_pcurve_of(&off, &ground, T).is_none());
}

/// A hyperbola branch in a plane has an exact pcurve there at the same
/// parameter, with its derivatives: forward, on a frame turned over, run
/// backwards over a domain symmetric about zero or over any other, and
/// offset.
#[test]
fn a_hyperbola_in_a_plane_has_its_pcurve_there() {
    use ogeom_geom::{HyperbolaCurve, OffsetCurve, Reversible as _};
    let normal = Vector::new(0.3, -0.5, 0.8);
    let up = Direction::new(normal, T).unwrap();
    let origin = Point::new(1.0, 2.0, -0.5);
    let ground = plane(origin, normal);
    let x = Direction::new(Vector::new(1.0, 0.0, -0.375), T).unwrap();
    let base = Frame::new(origin, up, x, T).unwrap();
    let centre = origin + base.x().vector() * 0.2 + base.y().vector() * 0.1;
    let frame = Frame::new(centre, up, x, T).unwrap();
    let turned_over =
        Frame::from_axes(frame.origin(), frame.x(), -frame.y(), -frame.z(), T).unwrap();
    let branch = |frame: Frame, lo: f64, hi: f64| -> Curve {
        HyperbolaCurve::over(
            ogeom_math::Hyperbola::new(frame, 1.5, 0.8, T).unwrap(),
            lo,
            hi,
        )
        .unwrap()
        .into()
    };
    let forward = branch(frame, -1.2, 0.7);
    let mut curves = vec![
        forward.clone(),
        branch(turned_over, -1.2, 0.7),
        branch(frame, -1.2, 1.2).reversed(),
        branch(frame, -1.2, 0.7).reversed(),
    ];
    for reference in [up, -up] {
        let offset = OffsetCurve::new(forward.clone(), 0.3, reference).unwrap();
        curves.push(Curve::Offset(Box::new(offset)));
    }
    for curve in &curves {
        let pcurve = exact_pcurve_of(curve, &ground, T).expect("it lies in the plane");
        let (lo, hi) = curve.domain();
        for i in 0..=16 {
            let t = (hi - lo).mul_add(f64::from(i) / 16.0, lo);
            let at = pcurve.point_at(t, T).unwrap();
            let lifted = ground.point_at(at.x, at.y, T).unwrap();
            let point = curve.point_at(t, T).unwrap();
            assert!(
                lifted.distance(point) < 1e-9,
                "{curve:?} at {t}: {lifted:?} against {point:?}"
            );
            if matches!(curve, Curve::Offset(_)) {
                continue;
            }
            // The plane's chart is an isometry, so each derivative in
            // the chart, lifted along its axes, is the curve's own.
            let flat = pcurve.derivatives_at(t, 2, T).unwrap();
            let space = curve.derivatives_at(t, 2, T).unwrap();
            let axes = ground_axes(&ground);
            for (order, (f, s)) in flat.iter().zip(&space).enumerate().skip(1) {
                let lifted = axes.0 * f.x + axes.1 * f.y;
                assert!(
                    (lifted - *s).magnitude() < 1e-9,
                    "{curve:?} at {t}, order {order}: {lifted:?} against {s:?}"
                );
            }
        }
    }
}

/// Each lifted point of `pcurve` on `surface`, and its first derivative
/// lifted along the chart's tangents, against the curve's own at 65
/// parameters over `range`, to 1e-12.
fn lifts_onto(curve: &Curve, pcurve: &PlanarCurve, range: (f64, f64), surface: &SurfaceGeometry) {
    use ogeom_geom::Surface as _;
    for i in 0..=64 {
        let t = (range.1 - range.0).mul_add(f64::from(i) / 64.0, range.0);
        let at = pcurve.derivatives_at(t, 1, T).unwrap();
        let lifted = surface.point_at(at[0].x, at[0].y, T).unwrap();
        let point = curve.point_at(t, T).unwrap();
        assert!(
            lifted.distance(point) < 1e-12,
            "{curve:?} at {t}: {lifted:?} against {point:?}"
        );
        let (su, sv) = surface.d1_at(at[0].x, at[0].y, T).unwrap();
        let tangent = su * at[1].x + sv * at[1].y;
        let own = curve.d1_at(t, T).unwrap();
        assert!(
            (tangent - own).magnitude() < 1e-12,
            "{curve:?} at {t}: tangent {tangent:?} against {own:?}"
        );
    }
}

/// A trim run backwards reads its basis at `s + e - u` over its window
/// `[s, e]`, and its pcurve is the basis's trimmed the same way and
/// reversed: a circle arc inside its turn and across its seam, a
/// hyperbola arc, and a trim of a trim, each at the same parameter.
#[test]
fn a_reversed_trim_in_a_plane_has_its_pcurve_there() {
    use ogeom_geom::{CircleCurve, HyperbolaCurve, Reversible as _, TrimmedCurve};
    let normal = Vector::new(0.3, -0.5, 0.8);
    let up = Direction::new(normal, T).unwrap();
    let origin = Point::new(1.0, 2.0, -0.5);
    let ground = plane(origin, normal);
    let x = Direction::new(Vector::new(1.0, 0.0, -0.375), T).unwrap();
    let base = Frame::new(origin, up, x, T).unwrap();
    let centre = origin + base.x().vector() * 0.2 + base.y().vector() * 0.1;
    let frame = Frame::new(centre, up, x, T).unwrap();
    let circle: Curve = CircleCurve::new(ogeom_math::Circle::new(frame, 1.3, T).unwrap()).into();
    let hyperbola: Curve = HyperbolaCurve::over(
        ogeom_math::Hyperbola::new(frame, 1.5, 0.8, T).unwrap(),
        -1.2,
        0.7,
    )
    .unwrap()
    .into();
    let trim = |basis: &Curve, lo: f64, hi: f64| -> Curve {
        TrimmedCurve::new(basis.clone(), lo, hi, T).unwrap().into()
    };
    let curves = [
        trim(&circle, 0.4, 2.9).reversed(),
        trim(&circle, 5.5, 7.1).reversed(),
        trim(&circle.reversed(), 0.4, 2.9).reversed(),
        trim(&hyperbola, -0.9, 0.5).reversed(),
        trim(&trim(&hyperbola, -1.0, 0.6).reversed(), -0.9, 0.5).reversed(),
    ];
    for curve in &curves {
        let pcurve = exact_pcurve_of(curve, &ground, T).expect("it lies in the plane");
        lifts_onto(curve, &pcurve, curve.domain(), &ground);
    }
}

/// A ruling on a cone, trimmed and run backwards: its pcurve is the
/// ruling's column trimmed the same way and reversed, at the same
/// parameter.
#[test]
fn a_reversed_trim_of_a_ruling_on_a_cone_has_its_pcurve_there() {
    use ogeom_geom::{ConeSurface, Reversible as _, TrimmedCurve};
    let cone = ogeom_math::Cone::new(Frame::WORLD, 24.0, core::f64::consts::FRAC_PI_4, T).unwrap();
    let surface: SurfaceGeometry = ConeSurface::new(cone, (-1e3, 1e3)).unwrap().into();
    let radial = Vector::new(0.3_f64.cos(), 0.3_f64.sin(), 0.0);
    let direction = Direction::new((radial + Vector::new(0.0, 0.0, 1.0)) / 2f64.sqrt(), T).unwrap();
    let apex = Point::new(0.0, 0.0, -24.0);
    let line: Curve =
        ogeom_geom::LineCurve::over(ogeom_math::Axis::new(apex, direction), 5.0, 50.0)
            .unwrap()
            .into();
    let curve = Curve::from(TrimmedCurve::new(line, 10.0, 30.0, T).unwrap()).reversed();
    let pcurve = exact_pcurve_of(&curve, &surface, T).expect("a ruling inverts");
    lifts_onto(&curve, &pcurve, curve.domain(), &surface);
}

/// A ruling past a cone's apex lies on the far nappe, where the chart's
/// radius runs negative, so its chart column is half a turn from its own
/// bearing there. The ruling is used wholly on either side of the apex,
/// through the apex with its farther end on either side, from an origin
/// stated past the apex on the side it does not use, and run backwards.
/// Each lifts onto its line at the same parameter, on a cone widening up
/// its axis and on one narrowing.
#[test]
fn a_ruling_past_the_apex_has_its_pcurve_on_its_own_nappe() {
    use ogeom_geom::{ConeSurface, Reversible as _};
    let frame = Frame::new(
        Point::new(1.0, -2.0, 0.5),
        Direction::new(Vector::new(0.2, -0.3, 1.0), T).unwrap(),
        Direction::from_cross(Vector::new(0.2, -0.3, 1.0), Vector::new(0.0, 1.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    for half_angle in [core::f64::consts::FRAC_PI_4, -core::f64::consts::FRAC_PI_6] {
        let cone = ogeom_math::Cone::new(frame, 3.0, half_angle, T).unwrap();
        let surface: SurfaceGeometry = ConeSurface::new(cone, (-200.0, 200.0)).unwrap().into();
        // The column at angle 0.3, climbing the chart's height: through
        // the apex at the height where the radius is zero.
        let u = 0.3_f64;
        let (x, y, z) = (frame.x().vector(), frame.y().vector(), frame.z().vector());
        let bearing = x * u.cos() + y * u.sin();
        let apex = frame.origin() + z * (-3.0 / half_angle.tan());
        let up = Direction::new(bearing * half_angle.tan() + z, T).unwrap();
        let stated = |origin: f64, range: (f64, f64)| -> Curve {
            let at = apex + up.vector() * origin;
            ogeom_geom::LineCurve::over(
                ogeom_math::Axis::new(at, up),
                range.0 - origin,
                range.1 - origin,
            )
            .unwrap()
            .into()
        };
        let lines = [
            stated(0.0, (5.0, 40.0)),
            stated(0.0, (-40.0, -5.0)),
            stated(0.0, (-10.0, 30.0)),
            stated(0.0, (-30.0, 10.0)),
            stated(60.0, (-40.0, -5.0)),
            stated(-60.0, (5.0, 40.0)),
            stated(0.0, (-30.0, 10.0)).reversed(),
            stated(0.0, (-40.0, -5.0)).reversed(),
        ];
        for line in &lines {
            let range = line.domain();
            let pcurve = exact_pcurve_over(line, range, &surface, T).expect("a ruling inverts");
            lifts_onto(line, &pcurve, range, &surface);
        }
    }
}

/// A curve drawn on a plane under another chart has its pcurve in the
/// plane's own, at the same parameter, wherever that chart's plane is
/// this one: the same chart, one turned and moved within the plane,
/// one whose normal is turned round (a mirror image in the chart), and
/// one trimmed. A chart on a plane tipped off this one, or standing off
/// it, is another plane, and has none.
#[test]
fn a_curve_drawn_on_the_plane_under_any_chart_has_its_pcurve_there() {
    use ogeom_geom::{
        BSpline2d, Circle2d, CurveOnSurface, Line2d, PlaneSurface, Reversible as _, TrimmedSurface,
    };
    let normal = Vector::new(0.3, -0.5, 0.8);
    let up = Direction::new(normal, T).unwrap();
    let origin = Point::new(1.0, 2.0, -0.5);
    let ground = plane(origin, normal);
    let x = Direction::new(Vector::new(1.0, 0.0, -0.375), T).unwrap();
    let own = Frame::new(origin, up, x, T).unwrap();
    let elsewhere = origin + own.x().vector() * 0.4 + own.y().vector() * 0.5;
    let chart = |frame: Frame| -> SurfaceGeometry {
        PlaneSurface::over(Plane::new(frame), (-6.0, 6.0), (-6.0, 6.0))
            .unwrap()
            .into()
    };
    let turned = Frame::new(
        elsewhere,
        up,
        Direction::from_cross(normal, Vector::new(0.2, 0.9, 0.1), T).unwrap(),
        T,
    )
    .unwrap();
    let mirrored = Frame::new(elsewhere, -up, x, T).unwrap();
    let trimmed: SurfaceGeometry = TrimmedSurface::new(chart(turned), (-3.0, 3.0), (-3.0, 3.0), T)
        .unwrap()
        .into();
    let ring = ogeom_math::Circle2::new(
        ogeom_math::Frame2::new(Point2::new(0.3, -0.2), ogeom_math::Direction2::X),
        0.9,
        T,
    )
    .unwrap();
    let knots = ogeom_math::KnotVector::clamped_uniform(3, 5).unwrap();
    let wave = BSpline2d::new(
        knots,
        vec![
            Point2::new(-1.0, 0.0),
            Point2::new(-0.5, 0.7),
            Point2::new(0.0, -0.4),
            Point2::new(0.6, 0.5),
            Point2::new(1.1, 0.1),
        ],
        T,
    )
    .unwrap();
    let pcurves: [PlanarCurve; 4] = [
        Line2d::segment(Point2::new(-0.5, 0.25), Point2::new(1.0, 0.75), T)
            .unwrap()
            .into(),
        Circle2d::new(ring).into(),
        PlanarCurve::from(Circle2d::new(ring)).reversed(),
        wave.into(),
    ];
    for surface in [chart(own), chart(turned), chart(mirrored), trimmed] {
        for drawn in &pcurves {
            let curve = Curve::OnSurface(Box::new(CurveOnSurface::new(
                drawn.clone(),
                surface.clone(),
            )));
            let pcurve = exact_pcurve_of(&curve, &ground, T).expect("it lies in the plane");
            lifts_onto(&curve, &pcurve, curve.domain(), &ground);
        }
    }
    let tipped = Frame::new(
        elsewhere,
        Direction::new(normal + Vector::new(1e-3, 0.0, 0.0), T).unwrap(),
        x,
        T,
    );
    let standing = Frame::new(elsewhere + up.vector() * 1e-3, up, x, T).unwrap();
    for frame in [tipped.unwrap(), standing] {
        let curve = Curve::OnSurface(Box::new(CurveOnSurface::new(
            pcurves[0].clone(),
            chart(frame),
        )));
        assert!(exact_pcurve_of(&curve, &ground, T).is_none());
    }
}

/// The plane's chart axes in space.
fn ground_axes(ground: &SurfaceGeometry) -> (Vector, Vector) {
    let SurfaceGeometry::Plane(p) = ground else {
        unreachable!("a plane")
    };
    let frame = p.plane().frame();
    (frame.x().vector(), frame.y().vector())
}

/// The cone `ρ = 3.2 − z / 10` about the `z` axis, down from `z = 2`.
fn drafted_drum() -> SurfaceGeometry {
    let frame = Frame::new(Point::new(0.0, 0.0, 2.0), -Direction::Z, -Direction::X, T).unwrap();
    ogeom_geom::ConeSurface::new(
        ogeom_math::Cone::new(frame, 3.0, 0.1_f64.atan(), T).unwrap(),
        (0.0, 2.0),
    )
    .unwrap()
    .into()
}

/// The rim of [`drafted_drum`] rounded at radius ½ under `z = 2`, its
/// section's arc in the plane `y = 0` from its contact with the cone
/// over `turn`, swept along `y`, the rim's tangent there, over `sweep`:
/// a band of the drum of radius ½ about `y` through `(c, 0, 3 / 2)`,
/// `c = 3.05 − √1.01 / 2`. Returns the band and `c`.
fn carried_round(turn: f64, sweep: (f64, f64)) -> (SurfaceGeometry, f64) {
    let lean = 1.01_f64.sqrt();
    let c = lean.mul_add(-0.5, 3.05);
    let frame = Frame::from_axes(
        Point::new(c, 0.0, 1.5),
        Direction::new(Vector::new(1.0, 0.0, 0.1), T).unwrap(),
        Direction::new(Vector::new(-0.1, 0.0, 1.0), T).unwrap(),
        -Direction::Y,
        T,
    )
    .unwrap();
    let arc: Curve = ogeom_geom::TrimmedCurve::new(
        ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, 0.5, T).unwrap()).into(),
        0.0,
        turn,
        T,
    )
    .unwrap()
    .into();
    let band = ogeom_geom::ExtrusionSurface::over(arc, Direction::Y, sweep)
        .unwrap()
        .into();
    (band, c)
}

/// [`carried_round`] over `turn` and `y` over `sweep`, turned `angle`
/// about the cone's axis, against the cone in both orders, the band
/// walked within `window` where one is given. The arc touches the cone
/// at its start, where the sweep's ruling is the rim's tangent: the band
/// stands off the cone by about `0.164 y² − u² / 4` near there, so two
/// branches leave that node on the band's border, one to each end of
/// the sweep or the window. Each is the point of the band at the turn
/// `u` solving `√(x(u)² + y²) = 3.2 − z(u) / 10` at each `y`, turned
/// with the band. Every section must be a crossing on both surfaces,
/// stating no wider a tolerance than the chord and the fit asked for,
/// the two branches must end at the node and at both ends, and each end
/// must end one section only: a branch returned twice ends there twice.
/// No section may end anywhere else.
fn crosses_from_the_node_to_both_ends(
    (turn, sweep): (f64, (f64, f64)),
    angle: f64,
    window: Option<ParameterWindow>,
) {
    let (band, c) = carried_round(turn, sweep);
    let about = ogeom_math::Transform::rotation(
        ogeom_math::Axis {
            location: Point::ORIGIN,
            direction: Direction::Z,
        },
        angle,
    );
    let band = ogeom_geom::Transformable::transformed(&band, &about, T).unwrap();
    let (sin, cos) = angle.sin_cos();
    let turned = |p: Point| {
        Point::new(
            p.x.mul_add(cos, -p.y * sin),
            p.x.mul_add(sin, p.y * cos),
            p.z,
        )
    };
    let back = |p: Point| {
        Point::new(
            p.x.mul_add(cos, p.y * sin),
            p.y.mul_add(cos, -p.x * sin),
            p.z,
        )
    };
    let drum = drafted_drum();
    let lean = 1.01_f64.sqrt();
    let at = |u: f64, y: f64| {
        let (cos, sin) = (u.cos(), u.sin());
        Point::new(
            0.5f64.mul_add((cos - 0.1 * sin) / lean, c),
            y,
            0.5f64.mul_add((0.1f64.mul_add(cos, sin)) / lean, 1.5),
        )
    };
    let off = |p: Point| p.x.hypot(p.y) - 0.1f64.mul_add(-p.z, 3.2);
    let crossing = |y: f64| {
        let (mut lo, mut hi) = (1e-9, 0.425);
        for _ in 0..200 {
            let mid = f64::midpoint(lo, hi);
            if off(at(mid, y)).signum() == off(at(lo, y)).signum() {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        turned(at(f64::midpoint(lo, hi), y))
    };
    let node = turned(at(0.0, 0.0));
    let ends = window.map_or(sweep, |w| w.1);
    let far = [crossing(ends.0), crossing(ends.1)];
    // A boolean marches at a chord of a ten-millionth of the parts.
    let options = window.map_or_else(IntersectOptions::default, |_| IntersectOptions {
        tolerance: 1e-7,
        marching: Marching {
            chord: 1e-7,
            ..Marching::default()
        },
    });
    for band_first in [true, false] {
        let met = if band_first {
            intersect_surfaces_within(&band, &drum, (window, None), options, T)
        } else {
            intersect_surfaces_within(&drum, &band, (None, window), options, T)
        }
        .unwrap();
        let SurfaceIntersection::Along(sections) = met else {
            panic!("turned {angle}: the band crosses the cone, got {met:?}");
        };
        let mut found: Vec<Point> = Vec::new();
        for section in &sections {
            assert!(
                !section.tangential,
                "turned {angle}, band first {band_first}: {section:?}"
            );
            assert!(
                section.tolerance <= options.marching.chord + options.tolerance,
                "turned {angle}, band first {band_first}: a tolerance of {:e}",
                section.tolerance
            );
            let (lo, hi) = section.curve.domain();
            let near = section.tolerance + T.confusion();
            for i in 0..=16 {
                let p = section
                    .curve
                    .point_at(lo + (hi - lo) * f64::from(i) / 16.0, T)
                    .unwrap();
                let q = back(p);
                let from_band = ((q.x - c).hypot(q.z - 1.5) - 0.5).abs();
                assert!(
                    from_band <= near && off(p).abs() <= near,
                    "{p:?} is off the band by {from_band:e} or the cone by {:e}",
                    off(p)
                );
            }
            found.extend([lo, hi].map(|t| section.curve.point_at(t, T).unwrap()));
        }
        let near = sections.iter().map(|s| s.tolerance).fold(0.0, f64::max) + T.confusion();
        assert!(
            found.iter().any(|p| p.distance(node) <= near),
            "turned {angle}: no section ends at the node {node:?}: {found:?}"
        );
        for want in far {
            let count = found.iter().filter(|p| p.distance(want) <= near).count();
            assert_eq!(
                count, 1,
                "turned {angle}: {count} sections end at {want:?}: {found:?}"
            );
        }
        for p in &found {
            assert!(
                p.distance(node) <= near || far.iter().any(|q| p.distance(*q) <= near),
                "turned {angle}, band first {band_first}: a section ends at {p:?}, \
                 neither the node nor an end: {found:?}"
            );
        }
    }
}

/// [`crosses_from_the_node_to_both_ends`] with `y` from −0.012 to 0.02:
/// the two surfaces' normals part by a sine of at most 0.018 along the
/// branches, under the marcher's tangency threshold. Both are sections
/// the two cross along, not a contact: they were traced, read as
/// tangential by their sine alone, and the pair came back apart.
#[test]
fn a_band_crossing_a_cone_shallowly_from_a_node_on_its_border_crosses_it() {
    crosses_from_the_node_to_both_ends((0.425, (-0.012, 0.02)), 0.0, None);
}

/// [`crosses_from_the_node_to_both_ends`] with the branch to the lower
/// end of the sweep 0.0021 and 0.0043 long, within the sixty chords
/// round the node where the march's samples count as on it, over a
/// short turn and a long one. That branch was all samples on the node
/// and went; where the walk from it stalled onto the other branch, the
/// arm it leaves the node along was walked out only from past the
/// node's radius, outside the band. The section stopped at the node.
#[test]
fn a_band_crossing_a_cone_from_a_node_keeps_its_arm_short_of_the_node_s_radius() {
    for turn in [0.425, 1.2] {
        for low in [-0.004, -0.002] {
            crosses_from_the_node_to_both_ends((turn, (low, 0.02)), 0.0, None);
        }
    }
}

/// [`crosses_from_the_node_to_both_ends`] with the branch to the lower
/// end of the sweep 0.0008 and 0.0005 long, under the ten chords an arc
/// of the march is debris within, over a short turn and a long one.
/// That branch, the section out to the band's border, was dropped as
/// debris; kept, every sample of it lies where the surfaces part by
/// less than they measurably cross at, and it was read as a contact.
#[test]
fn a_band_crossing_a_cone_from_a_node_keeps_its_arm_shorter_than_ten_chords() {
    for turn in [0.425, 1.2] {
        for low in [-0.000_74, -0.000_5] {
            crosses_from_the_node_to_both_ends((turn, (low, 0.02)), 0.0, None);
        }
    }
}

/// [`crosses_from_the_node_to_both_ends`] over the band a fillet
/// junction carries on past its cap at a drum drafted foot out:
/// the round's whole quarter turn swept along `y` from −2.42 to 4.83,
/// walked within the window of the face a boolean cuts from it, `u` to
/// 0.42 and `y` from −0.004 to 0.02, turned about the cone's axis every
/// half degree. Both branches leave that window through its ends in
/// `y`, crossing the cone there. At the odd multiples of 7.5 degrees the
/// cells the march seeds from found neither, and the pair came back
/// apart. Turned 60 degrees, the cone named first, the lower branch was
/// traced twice, the two tracings standing microns apart across it
/// where it nears the node: the stretch of one there was kept beside
/// the other, read as a contact, and the valley walker followed the
/// band's border, tangent to the cone at the node, 0.0078 either way.
#[test]
fn a_band_crossing_a_cone_is_two_crossings_at_every_turn() {
    let window = (
        (0.0, 0.424_721_486_693_660_6),
        (-0.003_979_668_916_835_106, 0.019_898_344_584_175_24),
    );
    for k in 0..720 {
        crosses_from_the_node_to_both_ends(
            (
                1.471_127_674_303_734_5,
                (-2.415_259_779_545_657_6, 4.830_519_559_091_315),
            ),
            (f64::from(k) * 0.5).to_radians(),
            Some(window),
        );
    }
}

/// [`crosses_from_the_node_to_both_ends`] over the whole band, `y` from
/// −0.004 to 0.02, a turn of 1.2 and the round's quarter turn, turned
/// every half degree. At most turns no pair of the grid's cells
/// crosses, and the band's borders seed alone: the ruling at the node
/// first, where the surfaces are tangent, then where each branch leaves
/// through an end of the sweep. Both of those lie within a seed's reach
/// of the node and were merged into it, and no walk sets out from a
/// tangency: the pair came back apart at 612 and 613 turns of 720.
#[test]
fn a_band_crossing_a_cone_unwindowed_is_two_crossings_at_every_turn() {
    for turn in [1.2, 1.471_127_674_303_734_5] {
        for k in 0..720 {
            crosses_from_the_node_to_both_ends(
                (turn, (-0.004, 0.02)),
                (f64::from(k) * 0.5).to_radians(),
                None,
            );
        }
    }
}

/// [`crosses_from_the_node_to_both_ends`] at the quarter turn, `y` from
/// −0.002 to 0.02, unwindowed, turned every half degree. Turned 150
/// degrees, the cone named first, the lower branch is seven samples,
/// five once thinned, two of them `1.8e-3` apart with nothing between.
/// The cubic laid through them passed each within `1.2e-7` and strayed
/// `1.0e-6` from the section between those two, stating a tolerance of
/// `1.0100720e-4`, past the chord and fit asked for.
#[test]
fn a_band_crossing_a_cone_unwindowed_states_its_fit_on_a_short_branch() {
    for k in 0..720 {
        crosses_from_the_node_to_both_ends(
            (1.471_127_674_303_734_5, (-0.002, 0.02)),
            (f64::from(k) * 0.5).to_radians(),
            None,
        );
    }
}

/// [`crosses_from_the_node_to_both_ends`] over the band of
/// [`a_band_crossing_a_cone_is_two_crossings_at_every_turn`], walked
/// within windows cut `8e-4` and `5e-5` below the node, turned every
/// half degree: the lower branch leaves through the window's lower
/// border. Cut at `8e-4`, the seed found where that border pierces the
/// cone stopped at its solve's residual and, held on the border, slid
/// along it by that residual over the sine the section crosses it at,
/// `8.9e-7`, past a seed's reach of the true crossing: the branch walked
/// from it took the place of the one walked from the crossing, and at
/// 180 and 264 degrees no section ended there. Cut at `5e-5`, a branch
/// walked both ways from a seed by the node stalled there at one end and
/// left the window at the other, and the end on the border, clear of
/// the node, was carried onto it as if stalled too: at 120, 264 and 315
/// degrees the crossing of the border lay inside a section.
#[test]
fn a_band_crossing_a_cone_in_a_small_window_ends_on_its_border() {
    for low in [-8e-4, -5e-5] {
        let window = (
            (0.0, 0.424_721_486_693_660_6),
            (low, 0.019_898_344_584_175_24),
        );
        for k in 0..720 {
            crosses_from_the_node_to_both_ends(
                (
                    1.471_127_674_303_734_5,
                    (-2.415_259_779_545_657_6, 4.830_519_559_091_315),
                ),
                (f64::from(k) * 0.5).to_radians(),
                Some(window),
            );
        }
    }
}

/// [`crosses_from_the_node_to_both_ends`] over the band of
/// [`a_band_crossing_a_cone_is_two_crossings_at_every_turn`], walked
/// within a window cut `1e-5` below the node, turned every half degree:
/// the lower branch is an arm `1.1e-5` long, out to the window's lower
/// border. Inside the node's snap, `√(2ε / bend)`, about `3.2e-4` here,
/// every point stands within `ε` of both surfaces, and the walk running
/// through the node landed on that border `1.7e-4` along it from where
/// the arm crosses it: at a dozen turns that came back as a third
/// section beside the arm, ending where no section does.
#[test]
fn a_band_crossing_a_cone_in_a_window_cut_by_its_node_has_no_section_along_the_cut() {
    let window = (
        (0.0, 0.424_721_486_693_660_6),
        (-1e-5, 0.019_898_344_584_175_24),
    );
    for k in 0..720 {
        crosses_from_the_node_to_both_ends(
            (
                1.471_127_674_303_734_5,
                (-2.415_259_779_545_657_6, 4.830_519_559_091_315),
            ),
            (f64::from(k) * 0.5).to_radians(),
            Some(window),
        );
    }
}

/// [`crosses_from_the_node_to_both_ends`] with the branch to the lower
/// end of the sweep about `3.4e-4`, `2.2e-4` and `1.2e-4` long, at the
/// default chord of `1e-4`, turned every degree: each arm leaves the
/// band at or inside the node's snap, `3.2e-4`, where no walk is set
/// out from, and was missing.
#[test]
fn a_band_crossing_a_cone_from_a_node_keeps_its_arm_shorter_than_the_snap() {
    for low in [-0.000_32, -0.000_2, -0.000_11] {
        for k in 0..360 {
            crosses_from_the_node_to_both_ends(
                (0.425, (low, 0.02)),
                f64::from(k).to_radians(),
                None,
            );
        }
    }
}

/// [`crosses_from_the_node_to_both_ends`] turned 60 degrees, the cone
/// named first: the lower crossing's samples by the node stood across
/// the arm by up to `9e-6`, each within `3e-10` of both surfaces, and
/// its fit stated a tolerance of `6.5e-4` at a chord of `1e-7`. Every
/// half degree is weighed by
/// [`a_band_crossing_a_cone_is_two_crossings_at_every_turn`].
#[test]
fn a_band_crossing_a_cone_states_a_tight_tolerance_by_its_node() {
    let window = (
        (0.0, 0.424_721_486_693_660_6),
        (-0.003_979_668_916_835_106, 0.019_898_344_584_175_24),
    );
    crosses_from_the_node_to_both_ends(
        (
            1.471_127_674_303_734_5,
            (-2.415_259_779_545_657_6, 4.830_519_559_091_315),
        ),
        60.0_f64.to_radians(),
        Some(window),
    );
}

/// A drum of radius ½ laid along a ruling of [`drafted_drum`], outside
/// it, its axis that far off the ruling along the cone's normal, less
/// `into`: the cone's tangent plane holds along the ruling, so resting
/// there the two touch along it, and pressed in by `ε` they cross along
/// two curves either side of it with `ε` between them. Resting, or
/// pressed in by less than the confusion distance a marched point
/// stands within, they are a contact; pressed in by a micron or ten,
/// where the two cross at a sine of 0.002 or 0.007, they cross along
/// two sections, one each side of the ruling, every point on both. The
/// sine alone read the crossings as a contact.
#[test]
fn a_drum_pressed_into_a_cone_along_a_ruling_crosses_it_only_measurably() {
    let drum = drafted_drum();
    let lean = 1.01_f64.sqrt();
    let up = Vector::new(-0.1, 0.0, 1.0) / lean;
    let out = Vector::new(1.0, 0.0, 0.1) / lean;
    let off = |p: Point| p.x.hypot(p.y) - 0.1f64.mul_add(-p.z, 3.2);
    for into in [0.0, 0.4 * T.confusion(), 1e-6, 1e-5] {
        let foot = Point::new(3.0, 0.0, 2.0) + out * (0.5 - into);
        let frame = Frame::new(
            foot,
            Direction::new(up, T).unwrap(),
            Direction::new(out, T).unwrap(),
            T,
        )
        .unwrap();
        let roller: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(frame, 0.5, T).unwrap(), (-1.8, -0.2))
                .unwrap()
                .into();
        let from_axis = |p: Point| {
            let d = p - foot;
            (d - up * d.dot(up)).magnitude()
        };
        for (a, b) in [(&roller, &drum), (&drum, &roller)] {
            let met = intersect_surfaces(a, b, IntersectOptions::default(), T).unwrap();
            let SurfaceIntersection::Along(sections) = met else {
                panic!("pressed in {into:e}: {met:?}");
            };
            if into <= T.confusion() {
                assert!(
                    sections.iter().all(|s| s.tangential),
                    "pressed in {into:e}: {sections:?}"
                );
                continue;
            }
            assert_eq!(sections.len(), 2, "pressed in {into:e}: {sections:?}");
            let mut sides = Vec::new();
            for section in &sections {
                assert!(!section.tangential, "pressed in {into:e}: {section:?}");
                let (lo, hi) = section.curve.domain();
                let near = section.tolerance + T.confusion();
                let mut side = 0.0;
                for i in 0..=16 {
                    let p = section
                        .curve
                        .point_at(lo + (hi - lo) * f64::from(i) / 16.0, T)
                        .unwrap();
                    assert!(
                        (from_axis(p) - 0.5).abs() <= near && off(p).abs() <= near,
                        "pressed in {into:e}: {p:?} is off the drum or the cone"
                    );
                    side += p.y;
                }
                sides.push(side);
            }
            assert!(
                sides[0] * sides[1] < 0.0,
                "pressed in {into:e}: both on one side {sides:?}"
            );
        }
    }
}

/// A drum of 80 walked over its whole turn and a long run, against a drum
/// of half a millimetre standing across it just inside its wall, each
/// held to the windows a boolean marches them over. The large drum's cells
/// sag by tenths of a millimetre and span millimetres, so the small loop
/// lies inside one of them and every crossing of the two samplings is
/// guessed on that cell's flat triangle, well inside the large drum. Both
/// orders find the section, and find the same one.
#[test]
fn a_small_drum_across_a_large_one_s_wall_is_found_in_either_order() {
    let large: SurfaceGeometry = CylinderSurface::new(
        Cylinder::new(
            Frame::new(
                Point::new(0.0, 0.0, -264.95),
                Direction::new(Vector::Z, T).unwrap(),
                Direction::new(Vector::Y, T).unwrap(),
                T,
            )
            .unwrap(),
            80.185,
            T,
        )
        .unwrap(),
        (0.0, 423.46),
    )
    .unwrap()
    .into();
    let small: SurfaceGeometry = CylinderSurface::new(
        Cylinder::new(
            Frame::new(
                Point::new(3.7565, 79.55, 0.0),
                Direction::new(Vector::Y, T).unwrap(),
                Direction::new(Vector::Z, T).unwrap(),
                T,
            )
            .unwrap(),
            0.54,
            T,
        )
        .unwrap(),
        (0.0, 0.635),
    )
    .unwrap()
    .into();
    let turn = core::f64::consts::TAU;
    let windows = (
        ((-turn / 4.0, turn * 1.25), (-105.865, 529.325)),
        ((3.285, turn + 0.6), (-0.159, 0.794)),
    );
    let options = IntersectOptions {
        tolerance: 5e-7,
        marching: Marching {
            chord: 5e-7,
            ..Marching::default()
        },
    };
    let ends = |met: SurfaceIntersection| -> Vec<Point> {
        let SurfaceIntersection::Along(sections) = met else {
            panic!("the drums cross, got {met:?}");
        };
        let mut ends = Vec::new();
        for section in &sections {
            let (lo, hi) = section.curve.domain();
            for i in 0..=8 {
                let p = section
                    .curve
                    .point_at(lo + (hi - lo) * f64::from(i) / 8.0, T)
                    .unwrap();
                let off_large = p.x.hypot(p.y) - 80.185;
                let off_small = (p.x - 3.7565).hypot(p.z) - 0.54;
                let near = section.tolerance + T.confusion();
                assert!(
                    off_large.abs() <= near && off_small.abs() <= near,
                    "{p:?} is off the large drum by {off_large:e} or the small by {off_small:e}"
                );
            }
            ends.extend([lo, hi].map(|t| section.curve.point_at(t, T).unwrap()));
        }
        ends
    };
    let large_first = ends(
        intersect_surfaces_within(
            &large,
            &small,
            (Some(windows.0), Some(windows.1)),
            options,
            T,
        )
        .unwrap(),
    );
    let small_first = ends(
        intersect_surfaces_within(
            &small,
            &large,
            (Some(windows.1), Some(windows.0)),
            options,
            T,
        )
        .unwrap(),
    );
    assert_eq!(large_first.len(), small_first.len());
    for p in &large_first {
        assert!(
            small_first.iter().any(|q| q.distance(*p) <= 1e-6),
            "{p:?} ends the large drum's section only"
        );
    }
}

/// A spline patch in the plane `x = 2`, against the drum of radius 2 about
/// `z`, touches it along the line `x = 2, y = 0`: within any margin of the
/// drum, so the pair is marched, and the touch comes back as one
/// tangential section along that line.
#[test]
fn a_spline_patch_tangent_to_a_drum_is_marched_to_its_line_of_contact() {
    let corners = [
        [2.0, -1.0, -1.0],
        [2.0, -1.0, 1.0],
        [2.0, 1.0, -1.0],
        [2.0, 1.0, 1.0],
    ];
    let patch: SurfaceGeometry = ogeom_geom::BSplineSurface::new(
        ogeom_math::KnotVector::clamped_uniform(1, 2).unwrap(),
        ogeom_math::KnotVector::clamped_uniform(1, 2).unwrap(),
        &ogeom_math::ControlGrid::new(corners.map(|[x, y, z]| Point::new(x, y, z)).to_vec(), 2, 2)
            .unwrap(),
        T,
    )
    .unwrap()
    .into();
    let drum: SurfaceGeometry =
        CylinderSurface::new(Cylinder::new(Frame::WORLD, 2.0, T).unwrap(), (-4.0, 4.0))
            .unwrap()
            .into();
    for (a, b) in [(&patch, &drum), (&drum, &patch)] {
        let met = intersect_surfaces(a, b, IntersectOptions::default(), T).unwrap();
        let SurfaceIntersection::Along(sections) = met else {
            panic!("the patch rests on the drum along a line, got {met:?}");
        };
        assert!(
            !sections.is_empty() && sections.iter().all(|s| s.tangential),
            "{sections:?}"
        );
        for section in &sections {
            let (lo, hi) = section.curve.domain();
            for i in 0..=8 {
                let p = section
                    .curve
                    .point_at(lo + (hi - lo) * f64::from(i) / 8.0, T)
                    .unwrap();
                let off = (p.x - 2.0).abs().max(p.y.abs());
                assert!(off <= section.tolerance + T.confusion(), "{p:?}");
            }
        }
    }
}
