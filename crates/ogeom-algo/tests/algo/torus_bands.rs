//! Faces of a torus (radii 4 and 1.5) bounded by two rims winding its
//! chart and nothing else: a band between two parallels, a sector between
//! two meridians. The chart closes across such a band as well as along it,
//! and the rims cut it into two strips, either of which the rims bound; the
//! face is the one its edges' senses name, wherever a file states the rims'
//! pcurves and however the face is placed.
//!
//! Each is measured against closed forms: the band's area by its parallels'
//! integrals, a barrel or sector's volume by its section's, and a band and
//! its complement against the whole torus.
#![allow(clippy::unwrap_used, reason = "test code")]

use std::f64::consts::{PI, TAU};

use ogeom_algo::{MassProperties, surface_properties, volume_properties};
use ogeom_core::Tolerances;
use ogeom_geom::{CircleCurve, ConeSurface, PlaneSurface, SurfaceGeometry, TorusSurface};
use ogeom_math::{
    Axis, Circle, Cone, Direction, Frame, Matrix3, Plane, Point, Torus, Transform, Transform2,
    Vector, Vector2,
};
use ogeom_mesh::Deflection;
use ogeom_topo::{EdgeRepr, Location, Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// The torus's radii: to the tube's centre, and the tube's own.
const BIG: f64 = 4.0;
const SMALL: f64 = 1.5;

/// Whole periods each rim's pcurve is restated by, along `u` and `v`.
const RESTATED: [(f64, f64); 9] = [
    (0.0, 0.0),
    (0.0, -1.0),
    (0.0, 1.0),
    (0.0, -2.0),
    (0.0, 2.0),
    (1.0, 0.0),
    (-2.0, 0.0),
    (2.0, -1.0),
    (-1.0, 2.0),
];

fn coarse() -> Deflection {
    Deflection {
        chord: 0.1,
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

fn plane(frame: Frame) -> SurfaceGeometry {
    PlaneSurface::new(Plane::new(frame)).into()
}

/// The parallel at tube angle `v`, anticlockwise about the axis (along the
/// torus's `u`), starting at angle `turn`, and the frame of its plane.
fn parallel(m: &mut Model, v: f64, turn: f64) -> (Shape, Frame) {
    let frame = level(SMALL * v.sin(), turn);
    let circle = CircleCurve::new(Circle::new(frame, BIG + SMALL * v.cos(), T).unwrap());
    let edge = ogeom_algo::make_edge(m, circle.into(), (0.0, TAU), T)
        .unwrap()
        .shape;
    (edge, frame)
}

/// The meridian at angle `u` about the axis, running along the torus's
/// `v`, and the frame of its plane, whose normal points against `u`.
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

/// The solid bounded by `faces` as they are given. `make_solid` turns a
/// shell its mesh reads as facing in, and the mesh pairs a band's rims as
/// their pcurves are stated, so a rim stated a period across would have
/// it turn this shell inside out.
fn solid(m: &mut Model, faces: &[Shape]) -> Shape {
    let shell = ogeom_algo::make_shell(m, faces).unwrap().shape;
    m.add_solid(&[shell]).unwrap()
}

/// Moves `edge`'s pcurve on `face`'s surface by `periods` whole turns of
/// the torus's chart: the same points, stated elsewhere.
fn restate(m: &mut Model, face: &Shape, edge: &Shape, periods: (f64, f64)) {
    if periods == (0.0, 0.0) {
        return;
    }
    let surface = m.node(face).unwrap().data().as_face().unwrap().surface;
    let id = match m
        .node(edge)
        .unwrap()
        .data()
        .as_edge()
        .unwrap()
        .pcurve_for(surface, edge.location())
    {
        Some(EdgeRepr::PCurve { curve, .. }) => *curve,
        _ => panic!("a rim with one pcurve"),
    };
    let by = Transform2::translation(Vector2::new(periods.0 * TAU, periods.1 * TAU));
    let moved = m
        .geometry()
        .pcurve(id)
        .unwrap()
        .transformed(&by, T)
        .unwrap();
    *m.geometry_mut().pcurve_mut(id).unwrap() = moved;
}

/// A measure's closed form: its mass, and its first and second moments
/// about the origin, `∫ p` and `∫ p pᵀ`.
#[derive(Clone, Copy)]
struct Moments {
    mass: f64,
    first: Vector,
    second: [[f64; 3]; 3],
}

impl Moments {
    /// A measure turned about the axis: `∫ z`, `∫ z²` and `∫ ρ²` with
    /// `ρ² = x² + y²`.
    fn about_axis(mass: f64, z: f64, zz: f64, rho2: f64) -> Self {
        Self {
            mass,
            first: Vector::new(0.0, 0.0, z),
            second: [
                [rho2 / 2.0, 0.0, 0.0],
                [0.0, rho2 / 2.0, 0.0],
                [0.0, 0.0, zz],
            ],
        }
    }

    /// The moments a measure's properties carry: its second moments about
    /// the centre from the inertia, `S = tr(I)/2 - I`, moved to the origin.
    fn of(p: &MassProperties) -> Self {
        let i = p.inertia.rows;
        let half = (i[0][0] + i[1][1] + i[2][2]) / 2.0;
        let c = [p.centre.x, p.centre.y, p.centre.z];
        let mut second = [[0.0; 3]; 3];
        for (j, row) in second.iter_mut().enumerate() {
            for (k, x) in row.iter_mut().enumerate() {
                let s = if j == k { half } else { 0.0 } - i[j][k];
                *x = s + p.mass * c[j] * c[k];
            }
        }
        Self {
            mass: p.mass,
            first: p.centre.to_vector() * p.mass,
            second,
        }
    }

    fn plus(self, other: Self) -> Self {
        let mut second = self.second;
        for (row, o) in second.iter_mut().zip(other.second) {
            for (x, y) in row.iter_mut().zip(o) {
                *x += y;
            }
        }
        Self {
            mass: self.mass + other.mass,
            first: self.first + other.first,
            second,
        }
    }

    /// The centre, and the inertia about it.
    fn centred(&self) -> (Point, Matrix3) {
        let c = self.first / self.mass;
        let c = [c.x, c.y, c.z];
        let mut s = [[0.0; 3]; 3];
        for (j, row) in s.iter_mut().enumerate() {
            for (k, x) in row.iter_mut().enumerate() {
                *x = self.second[j][k] - self.mass * c[j] * c[k];
            }
        }
        let trace = s[0][0] + s[1][1] + s[2][2];
        let mut inertia = Matrix3::ZERO;
        for j in 0..3 {
            for k in 0..3 {
                inertia.rows[j][k] = if j == k { trace } else { 0.0 } - s[j][k];
            }
        }
        (Point::new(c[0], c[1], c[2]), inertia)
    }
}

/// The torus band between the tube angles `v0 < v1`, as an area: its
/// parallels' integrals of `r (R + r cos v)` times `1`, `z = r sin v`, `z²`
/// and `ρ² = (R + r cos v)²`, each a sum of powers of `sin` and `cos`.
fn band_area(v0: f64, v1: f64) -> Moments {
    let (big, r) = (BIG, SMALL);
    let over = |f: &dyn Fn(f64) -> f64| f(v1) - f(v0);
    let mass = TAU * r * over(&|v| big * v + r * v.sin());
    let z = TAU * r * r * over(&|v| -big * v.cos() + r * v.sin().powi(2) / 2.0);
    let zz = TAU
        * r.powi(3)
        * over(&|v| big * (v / 2.0 - (2.0 * v).sin() / 4.0) + r * v.sin().powi(3) / 3.0);
    let rho2 = TAU
        * r
        * over(&|v| {
            big.powi(3) * v
                + 3.0 * big * big * r * v.sin()
                + 3.0 * big * r * r * (v / 2.0 + (2.0 * v).sin() / 4.0)
                + r.powi(3) * (v.sin() - v.sin().powi(3) / 3.0)
        });
    Moments::about_axis(mass, z, zz, rho2)
}

/// The barrel between the parallels at `v0` and `v1`, on one side of the
/// tube (`side` 1 outward, -1 toward the axis), closed by the discs of its
/// rims: a solid of revolution whose section at height `z` is the disc of
/// radius `ρ = R + side s`, `s = sqrt(r² - z²)`.
fn barrel(v0: f64, v1: f64, side: f64) -> Moments {
    let (big, small) = (BIG, SMALL);
    let (lo, hi) = {
        let (a, b) = (small * v0.sin(), small * v1.sin());
        (a.min(b), a.max(b))
    };
    let s = |z: f64| (small * small - z * z).max(0.0).sqrt();
    let asin = |z: f64| (z / small).clamp(-1.0, 1.0).asin();
    let r2 = small * small;
    // Antiderivatives of `s`, `s³`, `z s` and `z² s`.
    let s1 = |z: f64| (z * s(z) + r2 * asin(z)) / 2.0;
    let s3 = |z: f64| z * (5.0 * r2 - 2.0 * z * z) * s(z) / 8.0 + 3.0 * r2 * r2 * asin(z) / 8.0;
    let zs = |z: f64| -s(z).powi(3) / 3.0;
    let z2s = |z: f64| z * (2.0 * z * z - r2) * s(z) / 8.0 + r2 * r2 * asin(z) / 8.0;
    let over = |f: &dyn Fn(f64) -> f64| f(hi) - f(lo);
    let poly = |c: &[f64]| -> f64 {
        c.iter()
            .zip(1..)
            .map(|(a, n)| a * (hi.powi(n) - lo.powi(n)) / f64::from(n))
            .sum()
    };
    // ρ² = R² + r² - z² ± 2R s, and so on.
    let i_r2 = poly(&[big * big + r2, 0.0, -1.0]) + side * 2.0 * big * over(&s1);
    let i_zr2 = poly(&[0.0, big * big + r2, 0.0, -1.0]) + side * 2.0 * big * over(&zs);
    let i_z2r2 = poly(&[0.0, 0.0, big * big + r2, 0.0, -1.0]) + side * 2.0 * big * over(&z2s);
    let i_r4 = poly(&[
        big.powi(4) + 6.0 * big * big * r2 + r2 * r2,
        0.0,
        -6.0 * big * big - 2.0 * r2,
        0.0,
        1.0,
    ]) + side * (4.0 * big.powi(3) * over(&s1) + 4.0 * big * over(&s3));
    Moments::about_axis(PI * i_r2, PI * i_zr2, PI * i_z2r2, PI / 2.0 * i_r4)
}

/// The sector of the solid torus between the angles `a < b` about the
/// axis, from the tube's section integrals `∫ ρ`, `∫ ρ²`, `∫ ρ³` and
/// `∫ z² ρ` over its disc, times the turns' integrals of `cos u`, `sin u`
/// and their products.
fn sector(a: f64, b: f64) -> Moments {
    let (big, r) = (BIG, SMALL);
    let span = b - a;
    let k0 = PI * r * r * big;
    let k1 = PI * big * big * r * r + PI * r.powi(4) / 4.0;
    let k2 = PI * big.powi(3) * r * r + 3.0 * PI * big * r.powi(4) / 4.0;
    let kz = PI * big * r.powi(4) / 4.0;
    let sin2 = (2.0 * b).sin() - (2.0 * a).sin();
    let xx = k2 * (span / 2.0 + sin2 / 4.0);
    let yy = k2 * (span / 2.0 - sin2 / 4.0);
    let xy = k2 * (b.sin().powi(2) - a.sin().powi(2)) / 2.0;
    Moments {
        mass: k0 * span,
        first: Vector::new(k1 * (b.sin() - a.sin()), k1 * (a.cos() - b.cos()), 0.0),
        second: [[xx, xy, 0.0], [xy, yy, 0.0], [0.0, 0.0, kz * span]],
    }
}

/// The whole solid torus.
fn whole_torus() -> Moments {
    sector(0.0, TAU)
}

/// The placements each measure is taken under, with their scale: as
/// built, mirrored in a tilted plane, scaled about a point, turned and
/// shrunk, and turned and carried far off.
fn placements() -> Vec<(&'static str, Transform, f64)> {
    let axis = |x: f64, y: f64, z: f64| Axis {
        location: Point::new(0.3, -0.2, 0.5),
        direction: dir(x, y, z),
    };
    vec![
        ("world", Transform::IDENTITY, 1.0),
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
            "turned and shrunk",
            Transform::rotation(axis(1.0, 1.0, 0.0), 1.3)
                * Transform::scaling(Point::ORIGIN, 0.1, T).unwrap(),
            0.1,
        ),
        (
            "far",
            Transform::translation(Vector::new(2.0e4, -3.0e4, 1.0e4))
                * Transform::rotation(axis(1.0, -2.0, 0.5), 0.4),
            1.0,
        ),
    ]
}

/// `got`, measured at deflection zero, against `want` carried by
/// `placement` of scale `k`, for a measure of dimension `d`.
fn assert_measures(
    label: &str,
    got: &MassProperties,
    want: &Moments,
    placement: &Transform,
    k: f64,
    d: i32,
) {
    assert_eq!(got.deflection, 0.0, "{label}: left to the mesh");
    let (centre, inertia) = want.centred();
    let mass = want.mass * k.powi(d);
    assert!(
        (got.mass - mass).abs() <= 1e-9 * mass,
        "{label}: {} against {mass}",
        got.mass
    );
    let centre = placement.apply(centre);
    let size = BIG * k;
    assert!(
        got.centre.distance(centre) <= 1e-9 * (size + centre.to_vector().magnitude()),
        "{label}: centre {:?} against {centre:?}",
        got.centre
    );
    // `I` turns as `Q I Qᵀ` and grows as the measure times a length
    // squared.
    // Whether the placement's linear part carries the scale or not, its
    // rotation is that part over the cube root of its determinant's size.
    let l = placement.linear();
    let det = l.rows[0][0] * (l.rows[1][1] * l.rows[2][2] - l.rows[1][2] * l.rows[2][1])
        - l.rows[0][1] * (l.rows[1][0] * l.rows[2][2] - l.rows[1][2] * l.rows[2][0])
        + l.rows[0][2] * (l.rows[1][0] * l.rows[2][1] - l.rows[1][1] * l.rows[2][0]);
    let unit = det.abs().cbrt();
    let mut q = Matrix3::ZERO;
    for i in 0..3 {
        for j in 0..3 {
            q.rows[i][j] = l.rows[i][j] / unit;
        }
    }
    let l = q;
    let grow = k.powi(d + 2);
    let scale = (0..3).map(|i| inertia.rows[i][i].abs()).fold(0.0, f64::max) * grow;
    for i in 0..3 {
        for j in 0..3 {
            let want: f64 = (0..3)
                .map(|a| {
                    (0..3)
                        .map(|b| l.rows[i][a] * inertia.rows[a][b] * l.rows[j][b])
                        .sum::<f64>()
                })
                .sum::<f64>()
                * grow;
            assert!(
                (got.inertia.rows[i][j] - want).abs() <= 1e-8 * scale,
                "{label}: inertia {i}{j} {} against {want}",
                got.inertia.rows[i][j]
            );
        }
    }
}

/// A barrel: the band between the parallels at `v0` and `v1` in its
/// natural orientation (lower rim forward, upper reversed, so the band
/// runs from `v0` up to `v1`), used reversed where it faces the axis, and
/// the discs of its rims. Each rim's pcurve on the band restated by
/// `low` and `high` periods.
fn barrel_solid(
    m: &mut Model,
    (v0, v1): (f64, f64),
    reversed: bool,
    (low_by, high_by): ((f64, f64), (f64, f64)),
) -> (Shape, Shape) {
    let (low, low_frame) = parallel(m, v0, 0.4);
    let (high, high_frame) = parallel(m, v1, 2.0);
    let band = face(m, torus(), &[vec![low.clone()], vec![high.reversed()]]);
    restate(m, &band, &low, low_by);
    restate(m, &band, &high, high_by);
    let low_disc = face(m, plane(low_frame), &[vec![low]]);
    let high_disc = face(m, plane(high_frame), &[vec![high]]);
    // The upper disc faces up.
    let (low_disc, high_disc) = if v1.sin() > v0.sin() {
        (low_disc.reversed(), high_disc)
    } else {
        (low_disc, high_disc.reversed())
    };
    let band = if reversed { band.reversed() } else { band };
    let s = solid(m, &[band.clone(), low_disc, high_disc]);
    (s, band)
}

/// A torus barrel whose rims' pcurves are stated whole periods off along
/// either direction: the band between the rims is the one the rims' senses
/// name, not the strip between them as stated, a whole cell of the chart
/// away where one is restated across the band.
#[test]
fn a_torus_barrel_measures_as_one_wherever_its_rims_are_stated() {
    for (v0, v1, reversed, side) in [
        (0.3, 1.2, false, 1.0),
        (-0.6, 1.1, false, 1.0),
        (2.5, 3.8, true, -1.0),
    ] {
        let volume = barrel(v0, v1, side);
        let area = band_area(v0, v1);
        for which in 0..2 {
            for by in RESTATED {
                let mut m = Model::new();
                let shifts = if which == 0 {
                    (by, (0.0, 0.0))
                } else {
                    ((0.0, 0.0), by)
                };
                let (s, band) = barrel_solid(&mut m, (v0, v1), reversed, shifts);
                for (place, placement, k) in placements() {
                    let datum = m.add_datum(placement);
                    let label = format!("barrel {v0}..{v1}, rim {which} restated {by:?}, {place}");
                    let got = volume_properties(&m, &s.located(Location::of(datum)), coarse(), T)
                        .unwrap_or_else(|e| panic!("{label}: {e}"));
                    assert_measures(&label, &got, &volume, &placement, k, 3);
                    let got =
                        surface_properties(&m, &band.located(Location::of(datum)), coarse(), T)
                            .unwrap();
                    assert_measures(&format!("{label}, band"), &got, &area, &placement, k, 2);
                    // The band used the other way is the same region.
                    let got = surface_properties(
                        &m,
                        &band.reversed().located(Location::of(datum)),
                        coarse(),
                        T,
                    )
                    .unwrap();
                    assert_measures(
                        &format!("{label}, band turned"),
                        &got,
                        &area,
                        &placement,
                        k,
                        2,
                    );
                }
                // Turned inside out, the barrel encloses nothing.
                assert!(
                    volume_properties(&m, &s.reversed(), coarse(), T).is_err(),
                    "barrel {v0}..{v1} inside out"
                );
            }
        }
    }
}

/// A band and its complement on the same two parallels, each closed by the
/// cone frustum through them: the ring between the band and the cone, and
/// the rest of the torus. Their volumes and moments sum to the torus's,
/// the ring's volume is its circular segment's turned about the axis
/// (Pappus), and the two bands' areas and moments sum to the torus's.
#[test]
fn a_torus_band_and_its_complement_make_the_whole_torus() {
    let (v0, v1) = (0.3_f64, 1.2_f64);
    let (z0, z1) = (SMALL * v0.sin(), SMALL * v1.sin());
    let (ra, rb) = (BIG + SMALL * v0.cos(), BIG + SMALL * v1.cos());
    let cone = || -> SurfaceGeometry {
        let c = Cone::new(level(z0, 0.0), ra, ((rb - ra) / (z1 - z0)).atan(), T).unwrap();
        ConeSurface::new(c, (-1.0, 3.0)).unwrap().into()
    };
    // The circular segment cut from the tube's section by the chord
    // between the rims, and its centroid's distance from the tube's centre.
    let th = v1 - v0;
    let segment = SMALL * SMALL / 2.0 * (th - th.sin());
    let reach = 4.0 * SMALL * (th / 2.0).sin().powi(3) / (3.0 * (th - th.sin()));
    let ring = TAU * segment * (BIG + reach * ((v0 + v1) / 2.0).cos());
    let torus_area = band_area(v0, v0 + TAU);
    for turn in [0.0, 2.0] {
        for by in RESTATED {
            let mut m = Model::new();
            let (low, _) = parallel(&mut m, v0, turn);
            let (high, _) = parallel(&mut m, v1, turn);
            let band = face(&mut m, torus(), &[vec![low.clone()], vec![high.reversed()]]);
            let rest = face(&mut m, torus(), &[vec![low.reversed()], vec![high.clone()]]);
            restate(&mut m, &band, &high, by);
            restate(&mut m, &rest, &low, by);
            let wall = face(&mut m, cone(), &[vec![low.clone()], vec![high.reversed()]]);
            let label = format!("rims at {turn}, restated {by:?}");
            let a = solid(&mut m, &[band.clone(), wall.reversed()]);
            let b = solid(&mut m, &[rest.clone(), wall]);
            let pa = volume_properties(&m, &a, coarse(), T).unwrap();
            let pb = volume_properties(&m, &b, coarse(), T).unwrap();
            assert_eq!(pa.deflection, 0.0, "{label}: ring left to the mesh");
            assert_eq!(pb.deflection, 0.0, "{label}: rest left to the mesh");
            assert!(
                (pa.mass - ring).abs() <= 1e-9 * ring,
                "{label}: ring {} against {ring}",
                pa.mass
            );
            let sum = Moments::of(&pa).plus(Moments::of(&pb));
            assert_sums(&label, &sum, &whole_torus());
            let fa = surface_properties(&m, &band, coarse(), T).unwrap();
            let fb = surface_properties(&m, &rest, coarse(), T).unwrap();
            assert_eq!(
                fa.deflection + fb.deflection,
                0.0,
                "{label}: band left to the mesh"
            );
            assert_measures(
                &format!("{label}, band"),
                &fa,
                &band_area(v0, v1),
                &Transform::IDENTITY,
                1.0,
                2,
            );
            assert_measures(
                &format!("{label}, rest"),
                &fb,
                &band_area(v1, v0 + TAU),
                &Transform::IDENTITY,
                1.0,
                2,
            );
            assert_sums(
                &format!("{label}, areas"),
                &Moments::of(&fa).plus(Moments::of(&fb)),
                &torus_area,
            );
        }
    }
}

/// Moments summed from two measures against the whole's closed form.
fn assert_sums(label: &str, got: &Moments, want: &Moments) {
    assert!(
        (got.mass - want.mass).abs() <= 1e-9 * want.mass,
        "{label}: mass {} against {}",
        got.mass,
        want.mass
    );
    let size = want.mass * BIG;
    assert!(
        (got.first - want.first).magnitude() <= 1e-9 * size,
        "{label}: first moment {:?} against {:?}",
        got.first,
        want.first
    );
    for i in 0..3 {
        for j in 0..3 {
            assert!(
                (got.second[i][j] - want.second[i][j]).abs() <= 1e-9 * size * BIG,
                "{label}: second moment {i}{j} {} against {}",
                got.second[i][j],
                want.second[i][j]
            );
        }
    }
}

/// A sector of the solid torus between two meridians, its wall bounded by
/// the two alone, and the meridians' discs: the sector the rims' senses
/// name, `a < u < b`, or the rest of the torus, `b < u < a + 2π`, reaching
/// past half a turn either way, wherever the meridians' pcurves are stated.
#[test]
fn a_torus_sector_measures_as_the_sector_its_rims_name() {
    for (a, b) in [(0.3, 1.2), (-0.6, 1.1), (2.0, 5.5)] {
        for rest in [false, true] {
            for by in RESTATED {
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
                restate(&mut m, &wall, &mb, by);
                let s = solid(&mut m, &[wall.clone(), cap_a, cap_b]);
                let want = if rest {
                    sector(b, a + TAU)
                } else {
                    sector(a, b)
                };
                for (place, placement, k) in placements() {
                    let datum = m.add_datum(placement);
                    let label = format!("sector {a}..{b}, rest {rest}, restated {by:?}, {place}");
                    let got = volume_properties(&m, &s.located(Location::of(datum)), coarse(), T)
                        .unwrap_or_else(|e| panic!("{label}: {e}"));
                    assert_measures(&label, &got, &want, &placement, k, 3);
                }
                let label = format!("sector {a}..{b}, rest {rest}, restated {by:?}");
                let span = if rest { TAU - (b - a) } else { b - a };
                let got = surface_properties(&m, &wall, coarse(), T).unwrap();
                assert_eq!(got.deflection, 0.0, "{label}: wall left to the mesh");
                let area = span * TAU * SMALL * BIG;
                assert!(
                    (got.mass - area).abs() <= 1e-9 * area,
                    "{label}: wall {} against {area}",
                    got.mass
                );
            }
        }
    }
}

/// A band of the torus winding once round each way, between the curves
/// `v = ±u + c1` and `v = ±u + c2`, each a closed spline interpolated
/// through the torus, with pcurves fitted to them. The chart integration
/// does not read a loop winding both ways: such a band is measured on its
/// mesh, and whatever measures it, a value given at deflection zero must
/// be the band's own, `(c2 - c1) 2π R r`.
#[test]
fn a_band_winding_both_ways_is_never_measured_wrongly_as_exact() {
    let p = |u: f64, v: f64| {
        let rho = BIG + SMALL * v.cos();
        Point::new(rho * u.cos(), rho * u.sin(), SMALL * v.sin())
    };
    for (slope, c1, c2, start) in [
        (1.0, 0.0, 1.0, 0.0),
        (1.0, -0.5, 0.7, 2.0),
        (-1.0, 0.0, 1.0, 0.5),
    ] {
        let mut m = Model::new();
        let curve = |m: &mut Model, c: f64| {
            let n = 120;
            #[allow(clippy::cast_precision_loss)]
            let params: Vec<f64> = (0..=n).map(|k| TAU * k as f64 / n as f64).collect();
            let mut points: Vec<Point> = params
                .iter()
                .map(|t| p(start + t, slope * (start + t) + c))
                .collect();
            points[n] = points[0];
            let spline = ogeom_geom::fit::interpolate_at(&points, &params, 3, T).unwrap();
            ogeom_algo::make_edge(m, spline.into(), (0.0, TAU), T)
                .unwrap()
                .shape
        };
        let a = curve(&mut m, c1);
        let b = curve(&mut m, c2);
        // Along `(1, slope)` the region to the left is where `v - slope u`
        // grows: above the first curve and below the second.
        let wires = if slope > 0.0 {
            [vec![a], vec![b.reversed()]]
        } else {
            [vec![a.reversed()], vec![b]]
        };
        let band = face(&mut m, torus(), &wires);
        let want = (c2 - c1) * TAU * SMALL * BIG;
        let got = surface_properties(&m, &band, coarse(), T).unwrap();
        let label = format!("band v = {slope} u + {c1}..{c2}");
        if got.deflection == 0.0 {
            assert!(
                (got.mass - want).abs() <= 1e-9 * want,
                "{label}: {} as exact against {want}",
                got.mass
            );
        } else {
            assert!(
                (got.mass - want).abs() <= 1e-2 * want,
                "{label}: {} on the mesh against {want}",
                got.mass
            );
        }
    }
}

/// The band between two parallels across where the tube's angle starts,
/// and across the side facing the axis, as a face alone in its natural
/// orientation and turned, its area and moments against its parallels'.
#[test]
fn a_torus_band_face_has_the_area_its_rims_name() {
    for (v0, v1) in [(0.3, 1.2), (-0.6, 1.1), (2.5, 3.8), (1.0, 4.0), (-2.0, 2.0)] {
        for turn in [0.0, 2.0] {
            for by in RESTATED {
                let mut m = Model::new();
                let (low, _) = parallel(&mut m, v0, turn);
                let (high, _) = parallel(&mut m, v1, turn);
                let band = face(&mut m, torus(), &[vec![low.clone()], vec![high.reversed()]]);
                restate(&mut m, &band, &low, by);
                let want = band_area(v0, v1);
                for (place, placement, k) in placements() {
                    let datum = m.add_datum(placement);
                    for (way, f) in [("forward", band.clone()), ("turned", band.reversed())] {
                        let label =
                            format!("band {v0}..{v1} at {turn}, restated {by:?}, {way}, {place}");
                        let got =
                            surface_properties(&m, &f.located(Location::of(datum)), coarse(), T)
                                .unwrap();
                        assert_measures(&label, &got, &want, &placement, k, 2);
                    }
                }
            }
        }
    }
}
