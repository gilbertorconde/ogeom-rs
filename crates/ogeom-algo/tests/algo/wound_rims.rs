//! Faces bounded by rims that each run a whole turn round a chart that
//! closes, with no seam: a torus band between two parallels, a sector
//! between two meridians, several bands on one cylinder wall, a drum wall
//! on a spline patch that closes without repeating. Neither rim bounds a
//! region on its own; the face is the strip between two, the one its
//! edges' senses name, wherever a file states the rims' pcurves.
//!
//! Each face is meshed and its solid checked, turned by `make_solid`, and
//! asked about points either side of the chart's joins, against closed
//! forms: the band's area by its parallels' integrals, a barrel's volume by
//! its sections', a sector's by Pappus.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use std::f64::consts::{PI, TAU};

use ogeom_algo::{Containment, HalfSpaces};
use ogeom_core::Tolerances;
use ogeom_geom::{
    CircleCurve, ConeSurface, CylinderSurface, LineCurve, PlaneSurface, SurfaceGeometry,
    TorusSurface,
};
use ogeom_math::{
    Circle, Cone, Cylinder, Direction, Frame, Plane, Point, Torus, Transform, Transform2, Vector,
    Vector2,
};
use ogeom_mesh::Deflection;
use ogeom_topo::{EdgeRepr, Location, Model, Shape, Triangulation};

const T: Tolerances = Tolerances::millimetres();

/// The torus's radii: to the tube's centre, and the tube's own.
const BIG: f64 = 4.0;
const SMALL: f64 = 1.5;

/// The chord every mesh here is drawn to.
const CHORD: f64 = 0.02;

/// Whole periods a rim's pcurve is restated by, along `u` and `v`: each
/// way up to two turns, and both ways at once.
const RESTATED: [(f64, f64); 11] = [
    (0.0, 0.0),
    (0.0, -2.0),
    (0.0, -1.0),
    (0.0, 1.0),
    (0.0, 2.0),
    (-2.0, 0.0),
    (-1.0, 0.0),
    (1.0, 0.0),
    (2.0, 0.0),
    (2.0, -1.0),
    (-1.0, 2.0),
];

fn chord() -> Deflection {
    Deflection {
        chord: CHORD,
        ..Deflection::default()
    }
}

fn dir(x: f64, y: f64, z: f64) -> Direction {
    Direction::new(Vector::new(x, y, z), T).unwrap()
}

/// The frame at height `z` on the world's axis, its `x` turned `turn`
/// about it.
fn level(z: f64, turn: f64) -> Frame {
    Frame::new(
        Point::new(0.0, 0.0, z),
        Direction::Z,
        dir(turn.cos(), turn.sin(), 0.0),
        T,
    )
    .unwrap()
}

fn torus() -> SurfaceGeometry {
    TorusSurface::new(Torus::new(level(0.0, 0.0), BIG, SMALL, T).unwrap()).into()
}

fn cylinder(radius: f64, h: f64) -> SurfaceGeometry {
    CylinderSurface::new(
        Cylinder::new(level(0.0, 0.0), radius, T).unwrap(),
        (-1.0, h + 1.0),
    )
    .unwrap()
    .into()
}

fn plane(frame: Frame) -> SurfaceGeometry {
    PlaneSurface::new(Plane::new(frame)).into()
}

/// A full circle of `radius` at height `z`, anticlockwise about the axis
/// from angle `turn`.
fn rim(m: &mut Model, z: f64, radius: f64, turn: f64) -> Shape {
    let circle = CircleCurve::new(Circle::new(level(z, turn), radius, T).unwrap());
    ogeom_algo::make_edge(m, circle.into(), (0.0, TAU), T)
        .unwrap()
        .shape
}

/// The torus's parallel at tube angle `v`, from angle `turn` about the
/// axis, and the frame of its plane.
fn parallel(m: &mut Model, v: f64, turn: f64) -> (Shape, Frame) {
    let frame = level(SMALL * v.sin(), turn);
    (rim(m, frame.origin().z, BIG + SMALL * v.cos(), turn), frame)
}

/// The torus's meridian at angle `u` about the axis, running along the
/// torus's `v`, and the frame of its plane, whose normal points against
/// `u`.
fn meridian(m: &mut Model, u: f64) -> (Shape, Frame) {
    let frame = Frame::new(
        Point::new(BIG * u.cos(), BIG * u.sin(), 0.0),
        dir(u.sin(), -u.cos(), 0.0),
        dir(u.cos(), u.sin(), 0.0),
        T,
    )
    .unwrap();
    let circle = CircleCurve::new(Circle::new(frame, SMALL, T).unwrap());
    let edge = ogeom_algo::make_edge(m, circle.into(), (0.0, TAU), T)
        .unwrap()
        .shape;
    (edge, frame)
}

fn face(m: &mut Model, surface: SurfaceGeometry, wires: &[Vec<Shape>]) -> Shape {
    ogeom_algo::make_face_with_pcurves(m, surface, wires, T)
        .unwrap()
        .shape
}

/// The pcurve ids `edge` has on `face`'s surface.
fn pcurves_of(m: &Model, face: &Shape, edge: &Shape) -> Vec<ogeom_topo::PCurveId> {
    let surface = m.node(face).unwrap().data().as_face().unwrap().surface;
    match m
        .node(edge)
        .unwrap()
        .data()
        .as_edge()
        .unwrap()
        .pcurve_for(surface, edge.location())
    {
        Some(EdgeRepr::PCurve { curve, .. }) => vec![*curve],
        Some(EdgeRepr::Seam {
            forward, reversed, ..
        }) => vec![*forward, *reversed],
        _ => panic!("an edge with no pcurve on the face"),
    }
}

/// Moves `edge`'s pcurve on `face` by `periods` whole turns of a chart of
/// periods `cell`: the same points, stated elsewhere.
fn restate(m: &mut Model, face: &Shape, edge: &Shape, periods: (f64, f64), cell: Vector2) {
    if periods == (0.0, 0.0) {
        return;
    }
    let by = Transform2::translation(Vector2::new(periods.0 * cell.x, periods.1 * cell.y));
    for id in pcurves_of(m, face, edge) {
        let moved = m
            .geometry()
            .pcurve(id)
            .unwrap()
            .transformed(&by, T)
            .unwrap();
        *m.geometry_mut().pcurve_mut(id).unwrap() = moved;
    }
}

fn shell(m: &mut Model, faces: &[Shape]) -> Shape {
    ogeom_algo::make_shell(m, faces).unwrap().shape
}

/// The solid `make_solid` makes of `faces`, given as built and given
/// inside out: both must come out facing away from their material, which
/// is what `faces` do as built.
fn turned_both_ways(m: &mut Model, faces: &[Shape], label: &str) -> Shape {
    let built = shell(m, faces);
    let made = ogeom_algo::make_solid(m, std::slice::from_ref(&built))
        .unwrap()
        .shape;
    assert_eq!(
        m.children_of(&made).unwrap()[0].orientation(),
        built.orientation(),
        "{label}: make_solid turned a shell facing out"
    );
    let inside_out = built.reversed();
    let made = ogeom_algo::make_solid(m, &[inside_out]).unwrap().shape;
    assert_eq!(
        m.children_of(&made).unwrap()[0].orientation(),
        built.orientation(),
        "{label}: make_solid kept a shell facing in"
    );
    made
}

fn mesh(m: &Model, shape: &Shape) -> Triangulation {
    ogeom_mesh::triangulate(m, shape, chord(), T).unwrap()
}

/// How far a mesh drawn to the chord may read a face's area short: a
/// triangle whose corners lie on a surface bent no tighter than `bend`
/// covers its patch less a share of about twice the chord over `bend`.
fn area_slack(area: f64, bend: f64) -> f64 {
    area * 2.0 * CHORD / bend
}

/// `solid` meshed closed to its closed-form volume, and found sound by
/// `check`; each of `inside` classified `In` and each of `outside` `Out`.
fn assert_solid(
    m: &Model,
    solid: &Shape,
    volume: f64,
    area: f64,
    (inside, outside): (&[Point], &[Point]),
    label: &str,
) {
    let drawn = mesh(m, solid);
    assert!(drawn.is_closed(), "{label}: the mesh does not close");
    // Every triangle lies within the chord of the surface, so the volume
    // misses by at most the boundary's area times the chord.
    assert!(
        (drawn.volume() - volume).abs() <= area * CHORD,
        "{label}: mesh volume {} against {volume}",
        drawn.volume()
    );
    let diagnosis = ogeom_algo::check(m, solid, T).unwrap();
    assert!(diagnosis.is_valid(), "{label}: {diagnosis}");
    for &p in inside {
        assert_eq!(
            ogeom_algo::classify_in_solid_exact(m, solid, p, T).unwrap(),
            Containment::In,
            "{label}: {p:?}"
        );
    }
    for &p in outside {
        assert_eq!(
            ogeom_algo::classify_in_solid_exact(m, solid, p, T).unwrap(),
            Containment::Out,
            "{label}: {p:?}"
        );
    }
}

/// The face's mesh area against `want`, the surface bent no tighter than
/// `bend`.
fn assert_area(m: &Model, face: &Shape, want: f64, bend: f64, label: &str) {
    let got = ogeom_mesh::triangulate_face(m, face, chord(), T)
        .unwrap()
        .area();
    assert!(
        (got - want).abs() <= area_slack(want, bend),
        "{label}: mesh area {got} against {want}"
    );
}

/// The torus band between the tube angles `v0 < v1`: `2π r (R Δv + r
/// Δ sin v)`.
fn band_area(v0: f64, v1: f64) -> f64 {
    TAU * SMALL * BIG.mul_add(v1 - v0, SMALL * (v1.sin() - v0.sin()))
}

/// The point at angle `u` about the axis, `rho` from it, at height `z`.
fn at(u: f64, rho: f64, z: f64) -> Point {
    Point::new(rho * u.cos(), rho * u.sin(), z)
}

/// The barrel between the torus's parallels at `v0` and `v1` on one side
/// of its tube (`side` 1 outward, -1 toward the axis), closed by its rims'
/// discs: at height `z` its section is the disc of radius `R + side s`,
/// `s = sqrt(r² - z²)`. Its volume, `π ∫ (R + side s)² dz`, and its
/// boundary's area.
fn barrel(v0: f64, v1: f64, side: f64) -> (f64, f64) {
    let r2 = SMALL * SMALL;
    let (a, b) = (SMALL * v0.sin(), SMALL * v1.sin());
    let (lo, hi) = (a.min(b), a.max(b));
    let s = |z: f64| (r2 - z * z).max(0.0).sqrt();
    // The antiderivative of `s`.
    let s1 = |z: f64| (z * s(z) + r2 * (z / SMALL).clamp(-1.0, 1.0).asin()) / 2.0;
    let volume = PI
        * (BIG.mul_add(BIG, r2) * (hi - lo) - (hi.powi(3) - lo.powi(3)) / 3.0
            + side * 2.0 * BIG * (s1(hi) - s1(lo)));
    let disc = |v: f64| PI * SMALL.mul_add(v.cos(), BIG).powi(2);
    (volume, band_area(v0, v1) + disc(v0) + disc(v1))
}

/// The barrel's solid: the band between the parallels at `v0` and `v1` in
/// its natural orientation (lower rim along `u`, upper against it), used
/// reversed where it faces the axis, and its rims' discs; each rim's
/// pcurve restated by `shifts`. The band is returned with the solid.
fn barrel_solid(
    m: &mut Model,
    (v0, v1): (f64, f64),
    reversed: bool,
    shifts: ((f64, f64), (f64, f64)),
    label: &str,
) -> (Shape, Shape) {
    let (low, low_frame) = parallel(m, v0, 0.4);
    let (high, high_frame) = parallel(m, v1, 2.0);
    let band = face(m, torus(), &[vec![low.clone()], vec![high.reversed()]]);
    let cell = Vector2::new(TAU, TAU);
    restate(m, &band, &low, shifts.0, cell);
    restate(m, &band, &high, shifts.1, cell);
    let low_disc = face(m, plane(low_frame), &[vec![low]]);
    let high_disc = face(m, plane(high_frame), &[vec![high]]);
    // The upper disc faces up.
    let (low_disc, high_disc) = if v1.sin() > v0.sin() {
        (low_disc.reversed(), high_disc)
    } else {
        (low_disc, high_disc.reversed())
    };
    let band = if reversed { band.reversed() } else { band };
    let s = turned_both_ways(m, &[band.clone(), low_disc, high_disc], label);
    (s, band)
}

/// Points inside a barrel and just outside its band, either side of the
/// chart's join round the axis, and at the heights where its tube angle
/// crosses its join where the band does.
fn barrel_points(v0: f64, v1: f64, side: f64) -> (Vec<Point>, Vec<Point>) {
    let (a, b) = (SMALL * v0.sin(), SMALL * v1.sin());
    let (lo, hi) = (a.min(b), a.max(b));
    let mut heights = vec![f64::midpoint(lo, hi)];
    heights.extend(
        [-0.1, 0.1]
            .into_iter()
            .filter(|z| *z > lo + 0.05 && *z < hi - 0.05),
    );
    let (mut inside, mut outside) = (Vec::new(), Vec::new());
    for z in heights {
        let wall = side.mul_add((SMALL * SMALL - z * z).sqrt(), BIG);
        for u in [0.2, -0.2, PI] {
            inside.push(at(u, wall - 0.2, z));
            outside.push(at(u, wall + 0.2, z));
        }
    }
    (inside, outside)
}

/// A torus barrel whose rims' pcurves are stated whole periods off along
/// either direction meshes, checks and classifies as the barrel its rims'
/// senses name: on the outside of the tube, across the tube angle's join
/// at 0, and on the side facing the axis across its half turn.
fn barrels(spans: &[(f64, f64, bool, f64)]) {
    for &(v0, v1, reversed, side) in spans {
        let (volume, area) = barrel(v0, v1, side);
        let (inside, outside) = barrel_points(v0, v1, side);
        for which in 0..2 {
            for by in RESTATED {
                let label = format!("barrel {v0}..{v1}, rim {which} restated {by:?}");
                let shifts = if which == 0 {
                    (by, (0.0, 0.0))
                } else {
                    ((0.0, 0.0), by)
                };
                let mut m = Model::new();
                let (s, band) = barrel_solid(&mut m, (v0, v1), reversed, shifts, &label);
                assert_area(&m, &band, band_area(v0, v1), SMALL, &label);
                assert_area(&m, &band.reversed(), band_area(v0, v1), SMALL, &label);
                assert_solid(&m, &s, volume, area, (&inside, &outside), &label);
            }
        }
    }
}

#[test]
fn a_torus_barrel_outside_its_tube_is_the_barrel_its_rims_name() {
    barrels(&[(0.3, 1.2, false, 1.0)]);
}

#[test]
fn a_torus_barrel_across_its_tube_s_join_is_the_barrel_its_rims_name() {
    barrels(&[(-0.6, 1.1, false, 1.0)]);
}

#[test]
fn a_torus_barrel_facing_its_axis_is_the_barrel_its_rims_name() {
    barrels(&[(2.5, 3.8, true, -1.0)]);
}

/// A band and its complement on the same two parallels, each closed by the
/// cone frustum through the rims: the ring between the band and the cone,
/// and the rest of the torus. The ring's volume is its circular segment's
/// turned about the axis (Pappus), the rest the torus's less it.
#[test]
fn a_torus_band_and_its_complement_close_on_one_frustum() {
    let (v0, v1) = (0.3_f64, 1.2_f64);
    let (z0, z1) = (SMALL * v0.sin(), SMALL * v1.sin());
    let (ra, rb) = (SMALL.mul_add(v0.cos(), BIG), SMALL.mul_add(v1.cos(), BIG));
    let cone = || -> SurfaceGeometry {
        let c = Cone::new(level(z0, 0.0), ra, ((rb - ra) / (z1 - z0)).atan(), T).unwrap();
        ConeSurface::new(c, (-1.0, 3.0)).unwrap().into()
    };
    let th = v1 - v0;
    let segment = SMALL * SMALL / 2.0 * (th - th.sin());
    let reach = 4.0 * SMALL * (th / 2.0).sin().powi(3) / (3.0 * (th - th.sin()));
    let ring = TAU * segment * reach.mul_add(f64::midpoint(v0, v1).cos(), BIG);
    let torus_volume = TAU * PI * SMALL * SMALL * BIG;
    let frustum = PI * (ra + rb) * (rb - ra).hypot(z1 - z0);
    let mid = f64::midpoint(v0, v1);
    let tube = |rho: f64, v: f64| (SMALL * rho).mul_add(v.cos(), BIG);
    for by in RESTATED {
        let label = format!("restated {by:?}");
        let mut m = Model::new();
        let (low, _) = parallel(&mut m, v0, 2.0);
        let (high, _) = parallel(&mut m, v1, 2.0);
        let band = face(&mut m, torus(), &[vec![low.clone()], vec![high.reversed()]]);
        let rest = face(&mut m, torus(), &[vec![low.reversed()], vec![high.clone()]]);
        let cell = Vector2::new(TAU, TAU);
        restate(&mut m, &band, &high, by, cell);
        restate(&mut m, &rest, &low, by, cell);
        let wall = face(&mut m, cone(), &[vec![low.clone()], vec![high.reversed()]]);
        assert_area(&m, &band, band_area(v0, v1), SMALL, &label);
        assert_area(&m, &rest, band_area(v1, v0 + TAU), SMALL, &label);
        let a = turned_both_ways(&mut m, &[band, wall.reversed()], &label);
        let b = turned_both_ways(&mut m, &[rest, wall], &label);
        // Inside the ring: next to the band, half way into the tube's
        // segment; inside the rest: across the tube.
        let in_ring: Vec<Point> = [0.1, -0.1, PI]
            .iter()
            .map(|&u| at(u, tube(0.97, mid), SMALL * 0.97 * mid.sin()))
            .collect();
        let in_rest: Vec<Point> = [0.1, -0.1, PI]
            .iter()
            .map(|&u| at(u, tube(0.5, PI), 0.0))
            .collect();
        assert_solid(
            &m,
            &a,
            ring,
            band_area(v0, v1) + frustum,
            (&in_ring, &in_rest),
            &format!("{label}, ring"),
        );
        assert_solid(
            &m,
            &b,
            torus_volume - ring,
            band_area(v1, v0 + TAU) + frustum,
            (&in_rest, &in_ring),
            &format!("{label}, rest"),
        );
    }
}

/// A sector of the solid torus between two meridians, its wall bounded by
/// the two alone, and the meridians' discs: the sector the rims' senses
/// name, `a < u < b`, or the rest of the torus, `b < u < a + 2π`, across
/// the chart's join at 0 and reaching past half a turn, wherever the
/// meridians' pcurves are stated. Its volume is `π r² R` a radian.
#[test]
fn a_torus_sector_is_the_sector_its_meridians_name() {
    for (a, b) in [(-0.6, 1.1), (2.0, 5.5)] {
        for rest in [false, true] {
            for by in RESTATED {
                let label = format!("sector {a}..{b}, rest {rest}, restated {by:?}");
                let mut m = Model::new();
                let (ma, fa) = meridian(&mut m, a);
                let (mb, fb) = meridian(&mut m, b);
                let (wall, cap_a, cap_b) = if rest {
                    let w = face(&mut m, torus(), &[vec![ma.clone()], vec![mb.reversed()]]);
                    let ca = face(&mut m, plane(fa), &[vec![ma.clone()]]).reversed();
                    let cb = face(&mut m, plane(fb), &[vec![mb.clone()]]);
                    (w, ca, cb)
                } else {
                    let w = face(&mut m, torus(), &[vec![ma.reversed()], vec![mb.clone()]]);
                    let ca = face(&mut m, plane(fa), &[vec![ma.clone()]]);
                    let cb = face(&mut m, plane(fb), &[vec![mb.clone()]]).reversed();
                    (w, ca, cb)
                };
                restate(&mut m, &wall, &mb, by, Vector2::new(TAU, TAU));
                let span = if rest { TAU - (b - a) } else { b - a };
                assert_area(&m, &wall, span * TAU * SMALL * BIG, SMALL, &label);
                let s = turned_both_ways(&mut m, &[wall, cap_a, cap_b], &label);
                let (from, to) = if rest { (b, a + TAU) } else { (a, b) };
                let tube = |u: f64| at(u, BIG + 0.5, 0.3);
                let mut inside = vec![
                    tube(f64::midpoint(from, to)),
                    tube(from + 0.1),
                    tube(to - 0.1),
                ];
                if from < 0.0 && to > 0.0 {
                    inside.extend([tube(0.05), tube(-0.05)]);
                }
                let outside = [tube(from - 0.1), tube(to + 0.1)];
                let volume = PI * SMALL * SMALL * BIG * span;
                let area = span * TAU * SMALL * BIG + 2.0 * PI * SMALL * SMALL;
                assert_solid(&m, &s, volume, area, (&inside, &outside), &label);
            }
        }
    }
}

/// Drums of radius 2, from height `2k` to `2k + 1`, whose walls are one
/// face of the cylinder bounded by their rims alone, each closed by its
/// two discs: the rims stand one above another along the axis, and their
/// senses name the strips between alternate pairs.
#[test]
fn several_bands_on_one_cylinder_wall_are_each_drum() {
    let r = 2.0;
    for drums in [2_usize, 3] {
        for turn in [0.0, 2.0] {
            let label = format!("{drums} drums, rims from {turn}");
            let mut m = Model::new();
            #[allow(clippy::cast_precision_loss, reason = "a few rims")]
            let heights: Vec<f64> = (0..2 * drums).map(|k| k as f64).collect();
            let rims: Vec<Shape> = heights
                .iter()
                .zip(0..)
                .map(|(&z, k)| rim(&mut m, z, r, turn + 0.5 * f64::from(k)))
                .collect();
            let wires: Vec<Vec<Shape>> = rims
                .iter()
                .zip(0..)
                .map(|(e, k)| vec![if k % 2 == 0 { e.clone() } else { e.reversed() }])
                .collect();
            let top = heights.last().copied().unwrap();
            let wall = face(&mut m, cylinder(r, top), &wires);
            #[allow(clippy::cast_precision_loss, reason = "a few drums")]
            let n = drums as f64;
            assert_area(&m, &wall, n * TAU * r, r, &label);
            assert_area(&m, &wall.reversed(), n * TAU * r, r, &label);
            let mut faces = vec![wall];
            for (k, &z) in heights.iter().enumerate() {
                let disc = face(&mut m, plane(level(z, 0.0)), &[vec![rims[k].clone()]]);
                faces.push(if k % 2 == 1 { disc } else { disc.reversed() });
            }
            let s = turned_both_ways(&mut m, &faces, &label);
            let mut inside = Vec::new();
            let mut outside = Vec::new();
            for k in 0..drums {
                #[allow(clippy::cast_precision_loss, reason = "a few drums")]
                let z = 2.0 * k as f64;
                for u in [0.1, -0.1, PI] {
                    inside.push(at(u, r - 0.2, z + 0.5));
                    outside.push(at(u, r + 0.2, z + 0.5));
                    if k + 1 < drums {
                        outside.push(at(u, r - 0.2, z + 1.5));
                    }
                }
            }
            let volume = n * PI * r * r;
            let area = n * (TAU * r + 2.0 * PI * r * r);
            assert_solid(&m, &s, volume, area, (&inside, &outside), &label);
        }
    }
}

/// A drum of radius 2 and height 3 whose wall is the cylinder converted to
/// a spline patch, which closes round the axis without repeating, bounded
/// by its two rims alone and capped by discs; the rims start at several
/// angles and their pcurves are restated by whole spans of the patch.
#[test]
fn a_drum_on_a_closed_spline_patch_is_a_drum() {
    let (r, h) = (2.0, 3.0);
    let patch = || -> SurfaceGeometry { cylinder(r, h).to_bspline(T).unwrap().into() };
    let span = {
        use ogeom_geom::Surface as _;
        let p = patch();
        let ((u0, u1), (v0, v1)) = p.domain();
        assert!(p.is_closed_u(T) && !p.is_periodic_u());
        Vector2::new(u1 - u0, v1 - v0)
    };
    for turn in [0.0, PI / 4.0, PI, 2.0] {
        for by in [0.0, -2.0, -1.0, 1.0, 2.0] {
            let label = format!("rims from {turn}, restated {by}");
            let mut m = Model::new();
            let low = rim(&mut m, 0.0, r, turn);
            let high = rim(&mut m, h, r, turn);
            let wall = face(&mut m, patch(), &[vec![low.clone()], vec![high.reversed()]]);
            restate(&mut m, &wall, &high, (by, 0.0), span);
            assert_area(&m, &wall, TAU * r * h, r, &label);
            let bottom = face(&mut m, plane(level(0.0, 0.0)), &[vec![low]]).reversed();
            let top = face(&mut m, plane(level(h, 0.0)), &[vec![high]]);
            let s = turned_both_ways(&mut m, &[wall, bottom, top], &label);
            let inside: Vec<Point> = [0.1, -0.1, PI]
                .iter()
                .map(|&u| at(u, r - 0.2, 1.5))
                .collect();
            let outside: Vec<Point> = [0.1, -0.1, PI]
                .iter()
                .map(|&u| at(u, r + 0.2, 1.5))
                .collect();
            let area = TAU * r * h + 2.0 * PI * r * r;
            assert_solid(&m, &s, PI * r * r * h, area, (&inside, &outside), &label);
        }
    }
}

/// The window `a0 < θ < a1`, `z0 < z < z1` of the cylinder of radius `r`,
/// as a loop running clockwise in its chart.
fn window(m: &mut Model, r: f64, (a0, a1): (f64, f64), (z0, z1): (f64, f64)) -> Vec<Shape> {
    let corner = |a: f64, z: f64| at(a, r, z);
    let corners: Vec<Shape> = [
        corner(a0, z0),
        corner(a1, z0),
        corner(a1, z1),
        corner(a0, z1),
    ]
    .into_iter()
    .map(|p| ogeom_algo::make_vertex(m, p).shape)
    .collect();
    let arc = |m: &mut Model, z: f64, from: &Shape, to: &Shape| {
        let circle = CircleCurve::new(Circle::new(level(z, 0.0), r, T).unwrap());
        ogeom_algo::make_edge_between(m, circle.into(), (a0, a1), from, to, T)
            .unwrap()
            .shape
    };
    let ruling = |m: &mut Model, a: f64, from: &Shape, to: &Shape| {
        let line = LineCurve::segment(corner(a, z0), corner(a, z1), T).unwrap();
        ogeom_algo::make_edge_between(m, line.into(), (0.0, z1 - z0), from, to, T)
            .unwrap()
            .shape
    };
    vec![
        ruling(m, a0, &corners[0], &corners[3]),
        arc(m, z1, &corners[3], &corners[2]),
        ruling(m, a1, &corners[1], &corners[2]).reversed(),
        arc(m, z0, &corners[0], &corners[1]).reversed(),
    ]
}

/// A drum's wall of radius 2 and height 4 bounded by its rims alone, a
/// window cut through it between the heights 1 and 3: inside the wall,
/// across the chart's join, and stated a whole turn over, on the analytic
/// cylinder and on its closed spline patch. The wall's area is the band's
/// less the window's, `2π r h - r Δθ Δz`, and points of the surface in
/// the window are off the face, beside it on.
#[test]
fn a_window_through_a_seamless_wall_is_cut_wherever_it_is_stated() {
    let (r, h) = (2.0, 4.0);
    for spline in [false, true] {
        let surface = || -> SurfaceGeometry {
            if spline {
                cylinder(r, h).to_bspline(T).unwrap().into()
            } else {
                cylinder(r, h)
            }
        };
        let span = {
            use ogeom_geom::Surface as _;
            let ((u0, u1), (v0, v1)) = surface().domain();
            Vector2::new(u1 - u0, v1 - v0)
        };
        for (a0, a1) in [(2.5_f64, 3.5_f64), (-0.5, 0.5)] {
            for by in [0.0, -1.0, 1.0] {
                let label = format!("spline {spline}, window {a0}..{a1}, restated {by}");
                let mut m = Model::new();
                let low = rim(&mut m, 0.0, r, 2.0);
                let high = rim(&mut m, h, r, 2.0);
                let hole = window(&mut m, r, (a0, a1), (1.0, 3.0));
                let wall = face(
                    &mut m,
                    surface(),
                    &[vec![low], vec![high.reversed()], hole.clone()],
                );
                for edge in &hole {
                    restate(&mut m, &wall, edge, (by, 0.0), span);
                }
                let want = TAU * r * h - r * (a1 - a0) * 2.0;
                assert_area(&m, &wall, want, r, &label);
                let on = |a: f64, z: f64| {
                    ogeom_algo::classify_on_face(&m, &wall, at(a, r, z), chord(), T).unwrap()
                };
                let mid = f64::midpoint(a0, a1);
                for a in [mid, a0 + 0.05, a1 - 0.05] {
                    assert_eq!(on(a, 2.0), Containment::Out, "{label}: window at {a}");
                }
                for a in [a0 - 0.05, a1 + 0.05] {
                    assert_eq!(on(a, 2.0), Containment::In, "{label}: beside it at {a}");
                }
                assert_eq!(on(mid, 0.5), Containment::In, "{label}: below it");
            }
        }
    }
}

/// A barrel used as a void inside a block: `make_solid` turns the barrel's
/// shell to face into its cavity whichever way it is given, and the solid
/// is the block's volume less the barrel's.
#[test]
fn a_torus_barrel_as_a_void_faces_into_its_cavity() {
    let (v0, v1) = (0.3, 1.2);
    let (barrel_volume, _) = barrel(v0, v1, 1.0);
    let (inside, outside) = barrel_points(v0, v1, 1.0);
    for by in [(0.0, 1.0), (0.0, -2.0), (1.0, 0.0)] {
        for given_inside_out in [false, true] {
            let label = format!("void restated {by:?}, given inside out {given_inside_out}");
            let mut m = Model::new();
            let (low, low_frame) = parallel(&mut m, v0, 0.4);
            let (high, high_frame) = parallel(&mut m, v1, 2.0);
            let band = face(&mut m, torus(), &[vec![low.clone()], vec![high.reversed()]]);
            restate(&mut m, &band, &high, by, Vector2::new(TAU, TAU));
            let low_disc = face(&mut m, plane(low_frame), &[vec![low]]).reversed();
            let high_disc = face(&mut m, plane(high_frame), &[vec![high]]);
            let cavity = shell(&mut m, &[band, low_disc, high_disc]);
            let corner =
                Frame::new(Point::new(-7.0, -7.0, -1.0), Direction::Z, Direction::X, T).unwrap();
            let block = ogeom_algo::make_box(&mut m, corner, (14.0, 14.0, 4.0), T)
                .unwrap()
                .shape;
            let outer = m.children_of(&block).unwrap()[0].clone();
            let given = if given_inside_out {
                cavity.clone()
            } else {
                cavity.reversed()
            };
            let s = ogeom_algo::make_solid(&mut m, &[outer, given])
                .unwrap()
                .shape;
            let volume = 14.0 * 14.0 * 4.0 - barrel_volume;
            let area = 2.0 * (14.0 * 14.0 + 2.0 * 14.0 * 4.0) + barrel(v0, v1, 1.0).1;
            assert_solid(&m, &s, volume, area, (&outside, &inside), &label);
        }
    }
}

/// A barrel placed mirrored in a tilted plane, scaled about a point, and
/// turned and carried far off: its mesh, `check` and point classification
/// read it where it stands.
#[test]
fn a_placed_torus_barrel_is_the_barrel_where_it_stands() {
    let (v0, v1) = (-0.6, 1.1);
    let (volume, area) = barrel(v0, v1, 1.0);
    let (inside, outside) = barrel_points(v0, v1, 1.0);
    let axis = ogeom_math::Axis {
        location: Point::new(0.3, -0.2, 0.5),
        direction: dir(1.0, -2.0, 0.5),
    };
    let placements: [(&str, Transform, f64); 3] = [
        (
            "mirrored",
            Transform::plane_mirror(Point::new(0.3, 0.1, 0.0), dir(1.0, 0.2, 0.3)),
            1.0,
        ),
        (
            "scaled",
            Transform::scaling(Point::new(1.0, 2.0, 3.0), 2.5, T).unwrap(),
            2.5,
        ),
        (
            "far",
            Transform::translation(Vector::new(2.0e3, -3.0e3, 1.0e3))
                * Transform::rotation(axis, 0.4),
            1.0,
        ),
    ];
    for by in [(0.0, 1.0), (0.0, -1.0), (2.0, -1.0)] {
        let mut m = Model::new();
        let label = format!("restated {by:?}");
        let (s, _) = barrel_solid(&mut m, (v0, v1), false, ((0.0, 0.0), by), &label);
        for &(name, placement, k) in &placements {
            let label = format!("{label}, {name}");
            let placed = s.located(Location::of(m.add_datum(placement)));
            let drawn = mesh(&m, &placed);
            assert!(drawn.is_closed(), "{label}: the mesh does not close");
            let want = volume * k.powi(3);
            assert!(
                (drawn.volume().abs() - want).abs() <= area * k * k * CHORD * k,
                "{label}: mesh volume {} against {want}",
                drawn.volume()
            );
            let diagnosis = ogeom_algo::check(&m, &placed, T).unwrap();
            assert!(diagnosis.is_valid(), "{label}: {diagnosis}");
            for (points, want) in [(&inside, Containment::In), (&outside, Containment::Out)] {
                for &p in points {
                    let p = placement.apply(p);
                    assert_eq!(
                        ogeom_algo::classify_in_solid_exact(&m, &placed, p, T).unwrap(),
                        want,
                        "{label}: {p:?}"
                    );
                }
            }
        }
    }
}

/// A spline drum's wall from `θ = 0.5` round to its patch's join and a
/// hair past it, `0 < z < 1`: the share of the trim past the join is a
/// sliver a few parametric confusions wide, which has no narrower piece
/// to cut. The wall's own reach is proved, and a point of it above
/// `z = 0.75`, or off a region it leaves altogether, is found.
#[test]
fn a_spline_wall_a_hair_past_its_patch_s_join_is_judged_whole() {
    let r = 2.0;
    let fit = 1e-3;
    let up_to = |z: f64| HalfSpaces::Below {
        normal: Vector::Z,
        at: Point::new(0.0, 0.0, z),
    };
    let left = HalfSpaces::Every(vec![
        HalfSpaces::Below {
            normal: Vector::Y,
            at: Point::ORIGIN,
        },
        HalfSpaces::Below {
            normal: -Vector::Y,
            at: Point::new(0.0, 0.96, 0.0),
        },
    ]);
    for past in [0.0, 1e-8, 3e-8, 1e-7, 1e-6] {
        let mut m = Model::new();
        let turn = core::f64::consts::TAU;
        let loop_ = window(&mut m, r, (0.5, turn + past), (0.0, 1.0));
        let edges: Vec<Shape> = loop_.iter().rev().map(Shape::reversed).collect();
        let patch: SurfaceGeometry = cylinder(r, 1.0).to_bspline(T).unwrap().into();
        let wall = face(&mut m, patch, &[edges]);
        let judged = |region: &HalfSpaces| {
            ogeom_algo::certify_face_within(&m, &wall, region, fit, T).unwrap()
        };
        assert_eq!(judged(&up_to(1.0)), Ok(()), "{past} past the join");
        for region in [&up_to(0.75), &left] {
            let found = judged(region).unwrap_err();
            assert!(found.found, "{past} past the join: {found:?}");
        }
    }
}

/// The wedge `-0.5 < θ < 0.5`, `0 < z < 1` of a drum's wall converted to a
/// spline patch, which closes round the axis at `θ = 0`: its trim runs
/// across the patch's join. It is proved within `|y| <= 2 sin 0.5`, and a
/// point of the half past the join is found standing past `y = 0.1`.
#[test]
fn a_spline_wedge_across_its_patch_s_join_is_certified_whole() {
    let r = 2.0;
    let mut m = Model::new();
    let loop_ = window(&mut m, r, (-0.5, 0.5), (0.0, 1.0));
    // The window's loop runs clockwise in the chart; as a face's own
    // boundary it runs the other way.
    let edges: Vec<Shape> = loop_.iter().rev().map(Shape::reversed).collect();
    let patch: SurfaceGeometry = cylinder(r, 1.0).to_bspline(T).unwrap().into();
    let wedge = face(&mut m, patch, &[edges]);
    let rings = ogeom_mesh::face_boundary_in_chart(&m, &wedge, chord(), T).unwrap();
    let (lo, hi) = rings
        .iter()
        .flatten()
        .fold((f64::MAX, f64::MIN), |(lo, hi), q| {
            (lo.min(q.x), hi.max(q.x))
        });
    assert!(lo < 1.0 && hi > 1.0, "the trim runs from {lo} to {hi}");
    let below = |y: f64, normal: Vector| HalfSpaces::Below {
        normal,
        at: Point::new(0.0, y, 0.0),
    };
    let reach = r * 0.5_f64.sin();
    let fit = 1e-3;
    let strip = HalfSpaces::Every(vec![
        below(reach + fit, Vector::Y),
        below(-reach - fit, -Vector::Y),
    ]);
    assert_eq!(
        ogeom_algo::certify_face_within(&m, &wedge, &strip, fit, T).unwrap(),
        Ok(()),
        "the wedge within its own strip"
    );
    let half = HalfSpaces::Every(vec![below(0.1, Vector::Y), below(-reach, -Vector::Y)]);
    let found = ogeom_algo::certify_face_within(&m, &wedge, &half, fit, T)
        .unwrap()
        .expect_err("the wedge reaches past y = 0.1");
    assert!(found.found && found.at.y > 0.1, "found {found:?}");
}
