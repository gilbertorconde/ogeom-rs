#![allow(
    clippy::unwrap_used,
    reason = "test code; a failed unwrap is a failed test"
)]

//! Surfaces of revolution about one axis meet in parallels, stated in
//! closed form whichever way each surface's axis points, and a parallel
//! is stated only where it holds on both surfaces to the confusion
//! distance.

use ogeom_core::Tolerances;
use ogeom_geom::{
    ConeSurface, Curve, CylinderSurface, SphereSurface, SurfaceGeometry, TorusSurface,
};
use ogeom_intersect::{
    IntersectOptions, Meeting, SurfaceIntersection, intersect_surfaces, surface_surface,
};
use ogeom_math::{Cone, Cylinder, Direction, Frame, Point, Sphere, Torus, Vector};

const T: Tolerances = Tolerances::millimetres();

/// The placements each case is built in: the world, turned about the
/// upright, with the diagonal for its upright, and moved far off.
fn placements() -> [(&'static str, Frame); 4] {
    let n = |x: f64, y: f64, z: f64| Direction::new(Vector::new(x, y, z), T).unwrap();
    [
        ("world", Frame::WORLD),
        (
            "turned",
            Frame::new(Point::ORIGIN, Direction::Z, n(3.0_f64.sqrt(), 1.0, 0.0), T).unwrap(),
        ),
        (
            "diagonal",
            Frame::new(Point::ORIGIN, n(1.0, 1.0, 1.0), n(1.0, -1.0, 0.0), T).unwrap(),
        ),
        (
            "moved",
            Frame::new(Point::new(1e3, -2e3, 5e2), Direction::Z, Direction::X, T).unwrap(),
        ),
    ]
}

/// A frame of `place` raised `height` along its upright, its own upright
/// along `place`'s or against it.
fn on_axis(place: &Frame, height: f64, up: bool) -> Frame {
    let z = if up { place.z() } else { place.z().reversed() };
    Frame::new(
        place.to_world(Point::new(0.0, 0.0, height)),
        z,
        place.x(),
        T,
    )
    .unwrap()
}

fn cylinder(frame: Frame, radius: f64, window: (f64, f64)) -> SurfaceGeometry {
    CylinderSurface::new(Cylinder::new(frame, radius, T).unwrap(), window)
        .unwrap()
        .into()
}

fn cone(frame: Frame, radius: f64, half_angle: f64, window: (f64, f64)) -> SurfaceGeometry {
    ConeSurface::new(Cone::new(frame, radius, half_angle, T).unwrap(), window)
        .unwrap()
        .into()
}

fn torus(frame: Frame, major: f64, minor: f64) -> SurfaceGeometry {
    TorusSurface::new(Torus::new(frame, major, minor, T).unwrap()).into()
}

/// The parallels `found` holds, each as its height along `place`'s
/// upright and its radius, lowest first, after checking each is a circle
/// square to that upright and centred on it.
fn parallels(place: &Frame, found: &[Curve]) -> Vec<(f64, f64)> {
    let mut out: Vec<(f64, f64)> = found
        .iter()
        .map(|curve| {
            let Curve::Circle(circle) = curve else {
                panic!("a parallel is a circle, not {curve:?}");
            };
            let circle = circle.circle();
            let normal = circle.frame().z();
            let turn = normal
                .angle(place.z())
                .min(normal.angle(place.z().reversed()));
            assert!(
                turn < 1e-12,
                "a parallel square to the axis, not {turn:e} off"
            );
            let local = place.to_local(circle.centre());
            assert!(
                local.x.hypot(local.y) < 1e-9,
                "a parallel centred on the axis, not {:e} off",
                local.x.hypot(local.y)
            );
            (local.z, circle.radius())
        })
        .collect();
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

fn assert_parallels(what: &str, got: &[(f64, f64)], want: &[(f64, f64)]) {
    assert_eq!(
        got.len(),
        want.len(),
        "{what}: parallels {got:?}, where {want:?}"
    );
    for (g, w) in got.iter().zip(want) {
        assert!(
            (g.0 - w.0).abs() < 1e-9 && (g.1 - w.1).abs() < 1e-9,
            "{what}: a parallel at height {} of radius {}, where {w:?}",
            g.0,
            g.1
        );
    }
}

/// A drafted cone's wall and the cylinder a pad pushed down from its top
/// makes: the cylinder's axis points down, the cone's up, and the two
/// share only the top rim, crossing there at about 1.3e-5 rad. They meet
/// in that rim, exactly, with a pcurve on each.
#[test]
fn a_cylinder_pointing_down_a_drafted_cone_meets_it_in_their_shared_rim() {
    let lean = 4e-5 / 3.0;
    for (name, place) in placements() {
        let wall = cone(
            on_axis(&place, 0.0, true),
            5.0 - 10.0 * lean,
            lean.atan(),
            (0.0, 10.0),
        );
        for up in [false, true] {
            let drum = if up {
                cylinder(on_axis(&place, 7.0, true), 5.0, (-1.3, 4.3))
            } else {
                cylinder(on_axis(&place, 10.0, false), 5.0, (-1.3, 4.3))
            };
            for (a, b) in [(&wall, &drum), (&drum, &wall)] {
                let SurfaceIntersection::Along(sections) =
                    intersect_surfaces(a, b, IntersectOptions::default(), T).unwrap()
                else {
                    panic!("{name}, up {up}: the cone and the cylinder meet along their rim");
                };
                let curves: Vec<Curve> = sections.iter().map(|s| s.curve.clone()).collect();
                assert_parallels(
                    &format!("{name}, up {up}"),
                    &parallels(&place, &curves),
                    &[(10.0, 5.0)],
                );
                let section = &sections[0];
                assert!(section.exact && section.closed && section.tolerance == 0.0);
                assert!(section.on_a.is_some() && section.on_b.is_some());
            }
        }
    }
}

/// Two cones about one axis pointing apart: one widening up from radius 2
/// at a slope of tan 0.3, the other narrowing up from radius 4 at height
/// 0 at a slope of a half, stated on an axis pointing down. Their slants
/// cross where `2 + z tan 0.3 = 4 - z / 2`; the far nappes' crossing lies
/// past the first cone's window.
#[test]
fn coaxial_cones_pointing_apart_meet_where_their_slants_cross() {
    let slope = 0.3_f64.tan();
    let height = 2.0 / (slope + 0.5);
    for (name, place) in placements() {
        let rising = cone(on_axis(&place, 0.0, true), 2.0, 0.3, (0.0, 10.0));
        let falling = cone(
            on_axis(&place, 0.0, false),
            4.0,
            0.5_f64.atan(),
            (-10.0, 0.0),
        );
        for (a, b) in [(&rising, &falling), (&falling, &rising)] {
            let Meeting::Along(found) = surface_surface(a, b, T).unwrap() else {
                panic!("{name}: the cones meet along a parallel");
            };
            let got = parallels(&place, &found);
            // The far nappes cross where `2 + z tan 0.3 = -(4 - z / 2)`.
            let far = 6.0 / (0.5 - slope);
            assert_parallels(
                name,
                &got,
                &[(height, 4.0 - height / 2.0), (far, far.mul_add(slope, 2.0))],
            );
            let SurfaceIntersection::Along(sections) =
                intersect_surfaces(a, b, IntersectOptions::default(), T).unwrap()
            else {
                panic!("{name}: the cones meet along a parallel");
            };
            assert!(sections.iter().all(|s| s.exact));
            let kept: Vec<Curve> = sections.iter().map(|s| s.curve.clone()).collect();
            assert_parallels(
                name,
                &parallels(&place, &kept),
                &[(height, 4.0 - height / 2.0)],
            );
        }
    }
}

/// A cylinder of radius 2.2 and a torus of major radius 2 and tube 0.5
/// about one axis pointing apart: the cylinder crosses the tube at the
/// heights where `(2.2 - 2)^2 + z^2 = 0.25`.
#[test]
fn a_cylinder_and_a_torus_pointing_apart_meet_in_two_parallels() {
    let rise = 0.25_f64.mul_add(1.0, -0.04).sqrt();
    for (name, place) in placements() {
        let ring = torus(on_axis(&place, 0.0, false), 2.0, 0.5);
        let drum = cylinder(on_axis(&place, -3.0, true), 2.2, (0.0, 6.0));
        for (a, b) in [(&ring, &drum), (&drum, &ring)] {
            let Meeting::Along(found) = surface_surface(a, b, T).unwrap() else {
                panic!("{name}: the cylinder crosses the tube");
            };
            assert_parallels(
                name,
                &parallels(&place, &found),
                &[(-rise, 2.2), (rise, 2.2)],
            );
        }
    }
}

/// A cone widening at forty-five degrees from radius 1 at height 0, and a
/// sphere of radius 3 centred there: `(1 + z)^2 + z^2 = 9` at
/// `z = (-1 ± √17) / 2`, the lower past the apex, on the far nappe.
#[test]
fn a_cone_and_a_sphere_on_its_axis_meet_in_parallels_on_both_nappes() {
    let root = 17.0_f64.sqrt();
    let (low, high) = (f64::midpoint(-1.0, -root), f64::midpoint(-1.0, root));
    for (name, place) in placements() {
        let wall = cone(
            on_axis(&place, 0.0, true),
            1.0,
            core::f64::consts::FRAC_PI_4,
            (-5.0, 5.0),
        );
        let ball: SurfaceGeometry =
            SphereSurface::new(Sphere::centred(place.origin(), 3.0, T).unwrap()).into();
        for (a, b) in [(&wall, &ball), (&ball, &wall)] {
            let Meeting::Along(found) = surface_surface(a, b, T).unwrap() else {
                panic!("{name}: the cone crosses the sphere");
            };
            assert_parallels(
                name,
                &parallels(&place, &found),
                &[(low, -(1.0 + low)), (high, 1.0 + high)],
            );
        }
    }
}

/// The same cone and a torus of major radius 2 and tube 1 about its axis,
/// stated pointing down: the slant `r = 1 + z` meets the tube's circle
/// `(r - 2)^2 + z^2 = 1` at `z = 0` and `z = 1`, and misses its mirror.
#[test]
fn a_cone_and_a_torus_about_its_axis_meet_in_parallels() {
    for (name, place) in placements() {
        let wall = cone(
            on_axis(&place, 0.0, true),
            1.0,
            core::f64::consts::FRAC_PI_4,
            (-0.5, 5.0),
        );
        let ring = torus(on_axis(&place, 0.0, false), 2.0, 1.0);
        for (a, b) in [(&wall, &ring), (&ring, &wall)] {
            let Meeting::Along(found) = surface_surface(a, b, T).unwrap() else {
                panic!("{name}: the cone crosses the tube");
            };
            assert_parallels(name, &parallels(&place, &found), &[(0.0, 1.0), (1.0, 2.0)]);
        }
    }
}

/// Two tori of major radius 2 and tube 0.5, the second lifted half a tube
/// and stated pointing down: the tube circles cross at height a quarter,
/// at `2 ± √(0.25 - 0.0625)` from the axis.
#[test]
fn tori_pointing_apart_meet_where_their_tubes_cross() {
    let spread = 0.1875_f64.sqrt();
    for (name, place) in placements() {
        let low = torus(on_axis(&place, 0.0, true), 2.0, 0.5);
        let high = torus(on_axis(&place, 0.5, false), 2.0, 0.5);
        let Meeting::Along(found) = surface_surface(&low, &high, T).unwrap() else {
            panic!("{name}: the tubes cross");
        };
        let mut got = parallels(&place, &found);
        got.sort_by(|a, b| a.1.total_cmp(&b.1));
        assert_eq!(got.len(), 2, "{name}: {got:?}");
        for ((height, radius), want) in got.iter().zip([2.0 - spread, 2.0 + spread]) {
            assert!((height - 0.25).abs() < 1e-9 && (radius - want).abs() < 1e-9);
        }
    }
}

/// A cylinder whose axis turns 9e-13 rad off a cone's about the point they
/// share, which reads as one line there, and the parallel their closed
/// form gives 2e5 up the axis, where the cylinder's axis stands 1.8e-7
/// off it: past the confusion distance, so it is not stated. Turned a
/// tenth as far, the parallel stands 1.8e-8 off and is.
#[test]
fn a_parallel_the_other_axis_stands_past_the_confusion_from_is_not_stated() {
    let height = 2e5;
    let wall = cone(Frame::WORLD, 8.0, 1e-5_f64.atan(), (0.0, 3e5));
    let radius = 1e-5_f64.mul_add(height, 8.0);
    for (turn, stated) in [(9e-13, false), (9e-14, true)] {
        let axis = Direction::new(Vector::new(turn, 0.0, 1.0), T).unwrap();
        let frame = Frame::new(
            Point::ORIGIN,
            axis,
            Direction::from_cross(Vector::X, axis.vector(), T).unwrap(),
            T,
        )
        .unwrap();
        let drum = cylinder(frame, radius, (0.0, 3e5));
        for (a, b) in [(&wall, &drum), (&drum, &wall)] {
            match surface_surface(a, b, T) {
                Ok(Meeting::Along(found)) => {
                    assert!(stated, "a parallel 1.8e-7 off the cylinder was stated");
                    let [Curve::Circle(circle)] = found.as_slice() else {
                        panic!("one parallel, not {found:?}");
                    };
                    let c = circle.circle().centre();
                    assert!((c.z - height).abs() < 1e-6);
                }
                Ok(other) => panic!("turned {turn:e}: {other:?}"),
                Err(e) => assert!(!stated, "turned {turn:e}: {e}"),
            }
        }
    }
}

/// A cone of radius `5 - 1e-4` at height 0 widening up at a slope of 1e-5,
/// its face up to height 10, and a cylinder whose axis points down through
/// (1e-7, 0, 5), turned 0.9e-12 so it stands `x(z) = 1e-7 + 0.9e-12 (z - 5)`
/// off the cone's at height `z`, its radius `5 + 1e-5 above`. The cylinder's
/// circle at height `z` spans radii `r -+ x(z)` about the cone's axis, to
/// within `r (1 - cos 0.9e-12)`, and the cone's radius there is
/// `5 - 1e-5 (10 - z)`: the two meet where `1e-5 (above + 10 - z) <= x(z)`,
/// at heights from `10 + above - 0.01000045` up, inside the face while
/// `above` is under 0.01000045. The closed form's parallel stands `above`
/// over the face, 1.000045e-7 off the cylinder, past the confusion
/// distance, and the meridians as worked stay within that of each other for
/// `1.000045e-7 / sin(atan(1e-5))`, about 0.01000045 up the cone from
/// it. A parallel that near the face is not left out as outside it: the
/// pair is marched. One further off by more than the confusion distance is,
/// and the surfaces meet nowhere in the face.
#[test]
fn a_parallel_over_a_cone_face_is_left_out_only_where_no_meeting_reaches_the_face() {
    let lean: f64 = 1e-5;
    let wall = cone(Frame::WORLD, 5.0 - 10.0 * lean, lean.atan(), (0.0, 10.0));
    let axis = Direction::new(Vector::new(-0.9e-12, 0.0, -1.0), T).unwrap();
    let frame = Frame::new(
        Point::new(1e-7, 0.0, 5.0),
        axis,
        Direction::from_cross(Vector::Y, axis.vector(), T).unwrap(),
        T,
    )
    .unwrap();
    for (above, marched) in [(2e-7, true), (1e-6, true), (0.0099, true), (0.0102, false)] {
        let drum = cylinder(frame, lean.mul_add(above, 5.0), (-6.0, 0.0));
        for (a, b) in [(&wall, &drum), (&drum, &wall)] {
            match surface_surface(a, b, T) {
                Err(e) => assert!(marched, "{above:e} over: {e}"),
                Ok(Meeting::Apart) => assert!(!marched, "{above:e} over: left out"),
                Ok(other) => panic!("{above:e} over: {other:?}"),
            }
        }
    }
}

/// Two cones widening up at 0.5 and `0.5 + 1.05e-12`, their radius lines
/// crossing at height -199950, far under the first's face, which runs from
/// -39950 up to 2e6, the second's axis turned 0.99e-12 about a point 1e5
/// down the first's. `h` up from that point, on the side the turn draws
/// in, the second's wall stands `8.02e-8 - 0.1875e-12 h` outside the
/// first's, across the axis: the slopes part them by `1.05e-12 h` and the
/// turn takes back `1.2375e-12 h`. Outside at the face's foot and 3.1e-7
/// inside at its top, the walls cross near height 3.3e5. The bound read at
/// the face's nearer end alone would leave that out.
#[test]
fn a_parallel_is_not_left_out_where_the_axes_part_as_fast_as_the_meridians() {
    let (slope, crossing) = (0.5_f64, -199_950.0);
    let first = cone(Frame::WORLD, 1e5, slope.atan(), (-39_950.0, 2e6));
    let axis = Direction::new(Vector::new(0.99e-12, 0.0, 1.0), T).unwrap();
    let frame = Frame::new(
        Point::new(0.0, 0.0, -1e5),
        axis,
        Direction::from_cross(Vector::Y, axis.vector(), T).unwrap(),
        T,
    )
    .unwrap();
    let steeper = slope + 1.05e-12;
    let radius = slope.mul_add(crossing, 1e5) + steeper * (-1e5 - crossing);
    let second = cone(frame, radius, steeper.atan(), (-1e6, 1e6));
    let met = surface_surface(&first, &second, T);
    assert!(met.is_err(), "left to the marcher: {met:?}");
}

/// A torus of major radius 20 and tube 6, and cones about its axis turned
/// 0.9e-12 and moved 1e-7 off at the torus's centre. One, of radius 25 at
/// height 0 narrowing up at a slope of 1e-5, crosses the tube where
/// `(5 - 1e-5 z)^2 + z^2 = 36`, the upper crossing at `z_up` about 3.3167,
/// the meridians crossing at an angle whose sine is about 0.55. There the
/// cone's axis stands 1e-7 + 3e-12 off the torus's, the parallel as far off
/// the torus, past the confusion distance, and meridians that far apart
/// stay together for under 2e-7 along the cone; at the lower crossing it
/// stands 3e-12 under 1e-7 off, and that parallel is stated, for the face's
/// window to leave out. The face stopping 1e-6 under `z_up` and above the
/// lower crossing, the surfaces meet nowhere on it and the upper parallel
/// is left out; stopping 1e-7 under, within that reach, the pair is
/// marched. The other cone, of radius
/// 26 narrowing up at the same slope, grazes the tube's outside, crossing it
/// by about 3e-10 around height 0: a graze the axes' offset can close or
/// open, marched even with its face well below.
#[test]
fn a_cone_crossing_a_torus_about_an_axis_a_rounding_apart_is_left_out_only_past_the_reach() {
    let axis = Direction::new(Vector::new(0.9e-12, 0.0, 1.0), T).unwrap();
    let tilted = Frame::new(
        Point::new(1e-7, 0.0, 0.0),
        axis,
        Direction::from_cross(Vector::Y, axis.vector(), T).unwrap(),
        T,
    )
    .unwrap();
    let tube = torus(Frame::WORLD, 20.0, 6.0);
    let slope = 1e-5_f64;
    // (1 + slope^2) z^2 - 10 slope z - 11 = 0.
    let a = slope.mul_add(slope, 1.0);
    let z_up = (10.0 * slope + (100.0 * slope * slope + 44.0 * a).sqrt()) / (2.0 * a);
    let z_low = 10.0 * slope / a - z_up;
    for (radius, window, marched) in [
        (25.0, (-3.0, z_up - 1e-6), false),
        (25.0, (-3.0, z_up - 1e-7), true),
        (26.0, (-3.0, -0.5), true),
    ] {
        let wall = cone(tilted, radius, -slope.atan(), window);
        for (a, b) in [(&wall, &tube), (&tube, &wall)] {
            match surface_surface(a, b, T) {
                Err(e) => assert!(marched, "{radius}, {window:?}: {e}"),
                Ok(Meeting::Along(found)) => {
                    assert!(!marched, "{radius}, {window:?}: stated {found:?}");
                    assert_parallels(
                        &format!("{radius}, {window:?}"),
                        &parallels(&tilted, &found),
                        &[(z_low, slope.mul_add(-z_low, 25.0))],
                    );
                }
                Ok(other) => panic!("{radius}, {window:?}: {other:?}"),
            }
        }
    }
}
