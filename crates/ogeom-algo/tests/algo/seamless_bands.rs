//! Solids of revolution whose curved wall is a band bounded by its two rim
//! circles alone, with no seam edge, capped by plane discs or rings. In
//! the wall's chart each rim is a line running a whole turn, and the band
//! is the strip between them: neither rim closes a region on its own.
//!
//! Each solid is measured against the closed forms of a solid of
//! revolution, under several placements and with its rims starting at
//! several angles, and against its twin whose wall carries a seam.
#![allow(clippy::unwrap_used, reason = "test code")]

use std::f64::consts::{PI, TAU};

use ogeom_algo::{MassProperties, surface_properties, volume_properties};
use ogeom_core::Tolerances;
use ogeom_geom::{
    CircleCurve, ConeSurface, CylinderSurface, PlaneSurface, SphereSurface, SurfaceGeometry,
    TorusSurface,
};
use ogeom_math::{
    Axis, Circle, Cone, Cylinder, Direction, Frame, Matrix3, Plane, Point, Sphere, Torus,
    Transform, Vector,
};
use ogeom_mesh::Deflection;
use ogeom_topo::{Location, Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// The angles the rims start at.
const TURNS: [f64; 4] = [0.0, PI / 4.0, PI, 2.0];

/// The frame at height `z` on the world's axis, its `x` turned `turn`
/// about it.
fn level(z: f64, turn: f64) -> Frame {
    let x = Direction::new(Vector::new(turn.cos(), turn.sin(), 0.0), T).unwrap();
    Frame::new(Point::new(0.0, 0.0, z), Direction::Z, x, T).unwrap()
}

/// A full circle of `radius` at height `z`, starting at angle `turn`.
fn rim(m: &mut Model, z: f64, radius: f64, turn: f64) -> Shape {
    let circle = CircleCurve::new(Circle::new(level(z, turn), radius, T).unwrap());
    ogeom_algo::make_edge(m, circle.into(), (0.0, TAU), T)
        .unwrap()
        .shape
}

/// The wall on `surface` between the rims `low` and `high`, each wound
/// anticlockwise about the axis: bounded by the two rims alone, or, when
/// `seamed`, by the rims and a seam joining them.
fn wall(m: &mut Model, surface: SurfaceGeometry, low: &Shape, high: &Shape, seamed: bool) -> Shape {
    if seamed {
        return ogeom_algo::make_revolution_band(m, &surface, low, high, T).unwrap();
    }
    ogeom_algo::make_face_with_pcurves(m, surface, &[vec![low.clone()], vec![high.reversed()]], T)
        .unwrap()
        .shape
}

/// The plane face at height `z` bounded by the rim `outer` and, where
/// given, the hole `inner`, facing up or down.
fn cap(m: &mut Model, z: f64, outer: &Shape, inner: Option<&Shape>, up: bool) -> Shape {
    let plane = SurfaceGeometry::from(PlaneSurface::new(Plane::new(level(z, 0.0))));
    let mut wires = vec![vec![outer.clone()]];
    wires.extend(inner.map(|hole| vec![hole.reversed()]));
    let face = ogeom_algo::make_face_with_pcurves(m, plane, &wires, T)
        .unwrap()
        .shape;
    if up { face } else { face.reversed() }
}

fn solid(m: &mut Model, faces: &[Shape]) -> Shape {
    let shell = ogeom_algo::make_shell(m, faces).unwrap().shape;
    ogeom_algo::make_solid(m, &[shell]).unwrap().shape
}

/// A solid of revolution bounded by a wall between rims of radius `radii`
/// at heights `z`, on `surface`, and two discs.
fn capped(
    m: &mut Model,
    surface: SurfaceGeometry,
    z: (f64, f64),
    radii: (f64, f64),
    turn: f64,
    seamed: bool,
) -> Shape {
    let low = rim(m, z.0, radii.0, turn);
    let high = rim(m, z.1, radii.1, turn);
    let side = wall(m, surface, &low, &high, seamed);
    let bottom = cap(m, z.0, &low, None, false);
    let top = cap(m, z.1, &high, None, true);
    solid(m, &[side, bottom, top])
}

fn cylinder(radius: f64, h: f64) -> SurfaceGeometry {
    CylinderSurface::new(
        Cylinder::new(level(0.0, 0.0), radius, T).unwrap(),
        (-1.0, h + 1.0),
    )
    .unwrap()
    .into()
}

/// The mass properties of a solid of revolution about `z` whose section at
/// each height is a ring, from the integrals over its height of `ρ²`,
/// `zρ²`, `z²ρ²` and `ρ⁴`, the outer radius's less the inner's: volume
/// `π∫ρ²`, centre `π∫zρ²` over the volume, `Izz = π/2 ∫ρ⁴`, and `Ixx`
/// about the centre `Izz / 2 + π∫z²ρ² - V cz²`.
struct Revolved {
    volume: f64,
    centre: f64,
    ixx: f64,
    izz: f64,
}

impl Revolved {
    fn of([r2, zr2, z2r2, r4]: [f64; 4]) -> Self {
        let volume = PI * r2;
        let centre = PI * zr2 / volume;
        let izz = PI / 2.0 * r4;
        let ixx = izz / 2.0 + PI * z2r2 - volume * centre * centre;
        Self {
            volume,
            centre,
            ixx,
            izz,
        }
    }
}

/// The four integrals of [`Revolved`] for squared radii polynomial in
/// `z`: the ten-point Gauss rule integrates every polynomial of degree
/// nineteen or less exactly, and these are of degree eight at most.
fn polynomial(
    span: (f64, f64),
    outer: impl Fn(f64) -> f64,
    inner: impl Fn(f64) -> f64,
) -> [f64; 4] {
    let mut sums = [0.0; 4];
    for (z, w) in ogeom_math::gauss_legendre_rule(span.0, span.1) {
        let (o, i) = (outer(z), inner(z));
        let r2 = o * o - i * i;
        let r4 = o.powi(4) - i.powi(4);
        for (sum, value) in sums.iter_mut().zip([r2, z * r2, z * z * r2, r4]) {
            *sum += w * value;
        }
    }
    sums
}

/// The inertia tensor `diag(ixx, ixx, izz)` about the centre, carried by
/// the placement's rotation `r`: `R I Rᵀ`.
fn turned_inertia(r: Matrix3, ixx: f64, izz: f64) -> Matrix3 {
    let mut out = Matrix3::ZERO;
    let d = [ixx, ixx, izz];
    for i in 0..3 {
        for j in 0..3 {
            out.rows[i][j] = (0..3).map(|k| r.rows[i][k] * d[k] * r.rows[j][k]).sum();
        }
    }
    out
}

/// The placements each solid is measured under: as built, turned about
/// `x`, turned about a diagonal, and turned and carried far off.
fn placements() -> Vec<(&'static str, Transform)> {
    let axis = |x: f64, y: f64, z: f64| Axis {
        location: Point::new(0.3, -0.2, 0.5),
        direction: Direction::new(Vector::new(x, y, z), T).unwrap(),
    };
    vec![
        ("world", Transform::IDENTITY),
        ("turned", Transform::rotation(axis(1.0, 0.0, 0.0), 0.7)),
        ("diagonal", Transform::rotation(axis(1.0, 1.0, 1.0), 2.1)),
        (
            "far",
            Transform::translation(Vector::new(2.0e4, -3.0e4, 1.0e4))
                * Transform::rotation(axis(1.0, -2.0, 0.5), 0.4),
        ),
    ]
}

/// The placed solid's volume properties against `expected` at each
/// placement, and its area against `area`, each in closed form, with
/// `build` making the solid with its rims starting at each of [`TURNS`],
/// seamed or not. Where `twin` asks, the seamed twin's volume properties
/// against the seamless solid's; where `valid` asks, `check` must find
/// the solid sound.
fn measure_as_revolved(
    name: &str,
    expected: &Revolved,
    area: f64,
    build: impl Fn(&mut Model, f64, bool) -> Shape,
    (twin, valid): (bool, bool),
) {
    let coarse = Deflection {
        chord: 0.1,
        ..Deflection::default()
    };
    for turn in TURNS {
        let mut m = Model::new();
        let seamless = build(&mut m, turn, false);
        if valid {
            let diagnosis = ogeom_algo::check(&m, &seamless, T).unwrap();
            assert!(diagnosis.is_valid(), "{name} at {turn}: {diagnosis:?}");
        }
        let seamed = twin.then(|| build(&mut m, turn, true));
        for (place, transform) in placements() {
            let datum = m.add_datum(transform);
            let placed = seamless.located(Location::of(datum));
            let props = volume_properties(&m, &placed, coarse, T).unwrap();
            let label = format!("{name}, rims at {turn}, {place}");
            let size = expected.volume.abs().max(1.0);
            assert!(
                (props.mass - expected.volume).abs() <= 1e-9 * size,
                "{label}: volume {} against {}",
                props.mass,
                expected.volume
            );
            // Closed forms, rounding aside: the faces are integrated on
            // their own surfaces.
            assert_eq!(props.deflection, 0.0, "{label}: left to the mesh");
            let centre = transform.apply(Point::new(0.0, 0.0, expected.centre));
            assert!(
                props.centre.distance(centre) <= 1e-9 * (1.0 + centre.to_vector().magnitude()),
                "{label}: centre {:?} against {centre:?}",
                props.centre
            );
            let inertia = turned_inertia(transform.linear(), expected.ixx, expected.izz);
            let scale = expected.izz.abs().max(expected.ixx.abs());
            for i in 0..3 {
                for j in 0..3 {
                    assert!(
                        (props.inertia.rows[i][j] - inertia.rows[i][j]).abs() <= 1e-8 * scale,
                        "{label}: inertia {i}{j} {} against {}",
                        props.inertia.rows[i][j],
                        inertia.rows[i][j]
                    );
                }
            }
            let surface = surface_properties(&m, &placed, coarse, T).unwrap();
            assert_eq!(surface.deflection, 0.0, "{label}: area left to the mesh");
            assert!(
                (surface.mass - area).abs() <= 1e-9 * area,
                "{label}: area {} against {area}",
                surface.mass
            );
            if let Some(seamed) = &seamed {
                let other =
                    volume_properties(&m, &seamed.located(Location::of(datum)), coarse, T).unwrap();
                agree(&label, &props, &other);
            }
        }
    }
}

/// The seamless solid's properties against its seamed twin's.
fn agree(label: &str, a: &MassProperties, b: &MassProperties) {
    assert!(
        (a.mass - b.mass).abs() <= 1e-9 * a.mass,
        "{label}: volume {} against the seamed twin's {}",
        a.mass,
        b.mass
    );
    assert!(
        a.centre.distance(b.centre) <= 1e-9 * (1.0 + a.centre.to_vector().magnitude()),
        "{label}: centre against the seamed twin's"
    );
    let scale = (0..3)
        .map(|i| a.inertia.rows[i][i].abs())
        .fold(0.0, f64::max);
    for i in 0..3 {
        for j in 0..3 {
            assert!(
                (a.inertia.rows[i][j] - b.inertia.rows[i][j]).abs() <= 1e-8 * scale,
                "{label}: inertia {i}{j} against the seamed twin's"
            );
        }
    }
}

/// A drum of radius 2 and height 3 whose wall has no seam: volume `12π`.
/// Read along its rims instead of across them, the wall's walk would turn
/// a disc against it and count its share backwards: a third of the
/// volume.
#[test]
fn a_drum_whose_wall_has_no_seam_measures_as_a_drum() {
    let (r, h) = (2.0, 3.0);
    let expected = Revolved::of(polynomial((0.0, h), |_| r, |_| 0.0));
    assert!((expected.volume - 12.0 * PI).abs() < 1e-12);
    let area = TAU * r * h + 2.0 * PI * r * r;
    measure_as_revolved(
        "drum",
        &expected,
        area,
        |m, turn, seamed| capped(m, cylinder(r, h), (0.0, h), (r, r), turn, seamed),
        (true, true),
    );
}

/// A seamless drum and a frustum measure in closed form at any height: `v`
/// is a length on them, not an angle to count turns of.
#[test]
fn a_seamless_wall_measures_exactly_however_tall() {
    for h in [1.0e4, 3.0e4, 1.0e6] {
        for (low, high) in [(2.0, 2.0), (3.0, 2.0)] {
            let mut m = Model::new();
            let surface = if low == high {
                cylinder(low, h)
            } else {
                // Narrowing by one over the height.
                let slant = f64::atan2(low - high, h);
                let cone = Cone::new(level(0.0, 0.0), low, -slant, T).unwrap();
                ConeSurface::new(cone, (-1.0, h / slant.cos() + 1.0))
                    .unwrap()
                    .into()
            };
            let drum = capped(&mut m, surface, (0.0, h), (low, high), 0.0, false);
            let volume = PI * h / 3.0 * (low * low + low * high + high * high);
            let props = volume_properties(&m, &drum, Deflection::default(), T).unwrap();
            assert_eq!(props.deflection, 0.0, "{low} to {high}, {h} tall: meshed");
            assert!(
                (props.mass - volume).abs() <= 1e-9 * volume,
                "{low} to {high}, {h} tall: volume {} against {volume}",
                props.mass
            );
        }
    }
}

/// A tube: an outer wall of radius 3 and a bore of radius 1.5, both
/// without a seam, the bore facing into its hole, and two rings for ends.
#[test]
fn a_tube_whose_walls_have_no_seam_measures_as_a_tube() {
    let (outer, inner, h) = (3.0, 1.5, 2.5);
    let expected = Revolved::of(polynomial((0.0, h), |_| outer, |_| inner));
    let area = TAU * (outer + inner) * h + 2.0 * PI * (outer * outer - inner * inner);
    measure_as_revolved(
        "tube",
        &expected,
        area,
        |m, turn, seamed| {
            let (lo_out, hi_out) = (rim(m, 0.0, outer, turn), rim(m, h, outer, turn));
            let (lo_in, hi_in) = (rim(m, 0.0, inner, turn), rim(m, h, inner, turn));
            let skin = wall(m, cylinder(outer, h), &lo_out, &hi_out, seamed);
            let bore = wall(m, cylinder(inner, h), &lo_in, &hi_in, seamed).reversed();
            let bottom = cap(m, 0.0, &lo_out, Some(&lo_in), false);
            let top = cap(m, h, &hi_out, Some(&hi_in), true);
            solid(m, &[skin, bore, bottom, top])
        },
        (true, true),
    );
}

/// A frustum of a cone, radius 3 at the base narrowing to 1.5 at height
/// 2, its wall without a seam.
#[test]
fn a_frustum_whose_wall_has_no_seam_measures_as_a_frustum() {
    let (r0, h) = (3.0, 2.0);
    let slope: f64 = -0.75;
    let r1 = r0 + slope * h;
    let expected = Revolved::of(polynomial((0.0, h), |z| r0 + slope * z, |_| 0.0));
    let area = PI * (r0 + r1) * h.hypot(r0 - r1) + PI * (r0 * r0 + r1 * r1);
    let cone = || -> SurfaceGeometry {
        let cone = Cone::new(level(0.0, 0.0), r0, slope.atan(), T).unwrap();
        ConeSurface::new(cone, (-0.5, h + 0.5)).unwrap().into()
    };
    measure_as_revolved(
        "frustum",
        &expected,
        area,
        |m, turn, seamed| capped(m, cone(), (0.0, h), (r0, r1), turn, seamed),
        (true, true),
    );
}

/// The zone of a ball of radius 3 between the planes `z = -1` and
/// `z = 2`, its wall without a seam.
#[test]
fn a_ball_zone_whose_wall_has_no_seam_measures_as_a_ball_zone() {
    let (radius, z0, z1) = (3.0_f64, -1.0, 2.0);
    let across = |z: f64| (radius * radius - z * z).sqrt();
    // `ρ² = R² - z²`: the integrands are polynomials.
    let expected = Revolved::of(polynomial((z0, z1), across, |_| 0.0));
    let area = TAU * radius * (z1 - z0) + PI * (across(z0).powi(2) + across(z1).powi(2));
    let ball = || -> SurfaceGeometry {
        SphereSurface::new(Sphere::new(level(0.0, 0.0), radius, T).unwrap()).into()
    };
    measure_as_revolved(
        "ball zone",
        &expected,
        area,
        |m, turn, seamed| capped(m, ball(), (z0, z1), (across(z0), across(z1)), turn, seamed),
        (true, true),
    );
}

/// A band of a torus (radii 4 and 1.5) between the parallels at tube
/// angles `v0` and `v1`, capped by two discs: a barrel, its profile
/// `ρ(z) = R + s(z)` with `s = sqrt(r² - z²)`, measured as one, and
/// against its seamed twin where `twin` asks.
fn torus_barrel(v0: f64, v1: f64, twin: bool) {
    let (big, small) = (4.0_f64, 1.5_f64);
    let (z0, z1) = (small * v0.sin(), small * v1.sin());
    let s = |z: f64| (small * small - z * z).sqrt();
    let asin = |z: f64| (z / small).asin();
    let r2 = small * small;
    // Antiderivatives of `s`, `s³`, `z s` and `z² s`.
    let s1 = |z: f64| (z * s(z) + r2 * asin(z)) / 2.0;
    let s3 = |z: f64| z * (5.0 * r2 - 2.0 * z * z) * s(z) / 8.0 + 3.0 * r2 * r2 * asin(z) / 8.0;
    let zs = |z: f64| -s(z).powi(3) / 3.0;
    let z2s = |z: f64| z * (2.0 * z * z - r2) * s(z) / 8.0 + r2 * r2 * asin(z) / 8.0;
    let over = |f: &dyn Fn(f64) -> f64| f(z1) - f(z0);
    // And of the polynomial parts, from their coefficients in `z`.
    let poly = |c: &[f64]| -> f64 {
        c.iter()
            .zip(1..)
            .map(|(a, n)| a * (z1.powi(n) - z0.powi(n)) / f64::from(n))
            .sum()
    };
    // ρ² = R² + r² - z² + 2R s.
    let i_r2 = poly(&[big * big + r2, 0.0, -1.0]) + 2.0 * big * over(&s1);
    // z ρ² = (R² + r²) z - z³ + 2R z s.
    let i_zr2 = poly(&[0.0, big * big + r2, 0.0, -1.0]) + 2.0 * big * over(&zs);
    // z² ρ² = (R² + r²) z² - z⁴ + 2R z² s.
    let i_z2r2 = poly(&[0.0, 0.0, big * big + r2, 0.0, -1.0]) + 2.0 * big * over(&z2s);
    // ρ⁴ = R⁴ + 4R³s + 6R²s² + 4Rs³ + s⁴, with s² = r² - z².
    let i_r4 = poly(&[
        big.powi(4) + 6.0 * big * big * r2 + r2 * r2,
        0.0,
        -6.0 * big * big - 2.0 * r2,
        0.0,
        1.0,
    ]) + 4.0 * big.powi(3) * over(&s1)
        + 4.0 * big * over(&s3);
    let expected = Revolved::of([i_r2, i_zr2, i_z2r2, i_r4]);
    let (ra, rb) = (big + small * v0.cos(), big + small * v1.cos());
    let area =
        TAU * small * (big * (v1 - v0) + small * (v1.sin() - v0.sin())) + PI * (ra * ra + rb * rb);
    let torus = || -> SurfaceGeometry {
        TorusSurface::new(Torus::new(level(0.0, 0.0), big, small, T).unwrap()).into()
    };
    measure_as_revolved(
        "torus band",
        &expected,
        area,
        |m, turn, seamed| capped(m, torus(), (z0, z1), (ra, rb), turn, seamed),
        (twin, true),
    );
}

/// A torus band across the parallel where the tube's angle starts, with
/// no seam.
#[test]
fn a_torus_band_without_a_seam_measures_as_its_barrel() {
    torus_barrel(-0.6, 1.1, false);
}

/// A torus band within one turn of the tube's angle as its chart states
/// it, which its seamed twin bounds as well.
#[test]
fn a_torus_band_without_a_seam_measures_as_its_seamed_twin() {
    torus_barrel(0.3, 1.2, true);
}

/// A drum whose wall is the cylinder converted to a spline patch, which
/// closes on itself round the axis without repeating, its wall bounded by
/// its rims alone. `check` reads the solid's mesh, which does not pair
/// rims winding a chart that closes without repeating, and is not asked.
#[test]
fn a_drum_whose_spline_wall_has_no_seam_measures_as_a_drum() {
    let (r, h) = (2.0, 3.0);
    let expected = Revolved::of(polynomial((0.0, h), |_| r, |_| 0.0));
    let area = TAU * r * h + 2.0 * PI * r * r;
    let patch = || -> SurfaceGeometry { cylinder(r, h).to_bspline(T).unwrap().into() };
    measure_as_revolved(
        "spline drum",
        &expected,
        area,
        |m, turn, _| capped(m, patch(), (0.0, h), (r, r), turn, false),
        (false, false),
    );
}

/// A drum's wall of radius 2 and height 4 without a seam, a window cut
/// through it between the angles 2.5 and 3.5 and the heights 1 and 3: the
/// band's area less the window's, `2π r h - r Δθ Δz`.
#[test]
fn a_band_without_a_seam_with_a_window_has_the_area_of_both() {
    use ogeom_geom::LineCurve;
    let (r, h) = (2.0, 4.0);
    let (a0, a1, z0, z1) = (2.5_f64, 3.5_f64, 1.0, 3.0);
    for turn in TURNS {
        let mut m = Model::new();
        let low = rim(&mut m, 0.0, r, turn);
        let high = rim(&mut m, h, r, turn);
        let at = |a: f64, z: f64| Point::new(r * a.cos(), r * a.sin(), z);
        let corners: Vec<Shape> = [at(a0, z0), at(a1, z0), at(a1, z1), at(a0, z1)]
            .into_iter()
            .map(|p| ogeom_algo::make_vertex(&mut m, p).shape)
            .collect();
        let arc = |m: &mut Model, z: f64, from: &Shape, to: &Shape| {
            let circle = CircleCurve::new(Circle::new(level(z, 0.0), r, T).unwrap());
            ogeom_algo::make_edge_between(m, circle.into(), (a0, a1), from, to, T)
                .unwrap()
                .shape
        };
        let ruling = |m: &mut Model, a: f64, from: &Shape, to: &Shape| {
            let line = LineCurve::segment(at(a, z0), at(a, z1), T).unwrap();
            ogeom_algo::make_edge_between(m, line.into(), (0.0, z1 - z0), from, to, T)
                .unwrap()
                .shape
        };
        // The window runs clockwise in the chart, against the rims.
        let window = vec![
            ruling(&mut m, a0, &corners[0], &corners[3]),
            arc(&mut m, z1, &corners[3], &corners[2]),
            ruling(&mut m, a1, &corners[1], &corners[2]).reversed(),
            arc(&mut m, z0, &corners[0], &corners[1]).reversed(),
        ];
        let face = ogeom_algo::make_face_with_pcurves(
            &mut m,
            cylinder(r, h),
            &[vec![low], vec![high.reversed()], window],
            T,
        )
        .unwrap()
        .shape;
        let want = TAU * r * h - r * (a1 - a0) * (z1 - z0);
        let got = surface_properties(&m, &face, Deflection::default(), T).unwrap();
        assert_eq!(got.deflection, 0.0, "rims at {turn}: left to the mesh");
        assert!(
            (got.mass - want).abs() <= 1e-10 * want,
            "rims at {turn}: {} against {want}",
            got.mass
        );
    }
}

/// Two drums of radius 2, from height 0 to 1 and from 2 to 3, whose walls
/// are one face of the cylinder bounded by the four rims alone, each closed
/// by its two discs. The rims stand one above another along the axis, and
/// their senses name the strips between the first and second and between
/// the third and fourth: the face's area is both strips', `2 · 2π r`, and
/// the solid's volume both drums'.
#[test]
fn two_bands_on_one_wall_measure_as_both_drums() {
    let r = 2.0;
    let spans = [(0.0, 1.0), (2.0, 3.0)];
    let mut sums = [0.0; 4];
    for span in spans {
        for (sum, x) in sums.iter_mut().zip(polynomial(span, |_| r, |_| 0.0)) {
            *sum += x;
        }
    }
    let expected = Revolved::of(sums);
    let wall_area = 2.0 * TAU * r;
    let area = wall_area + 4.0 * PI * r * r;
    let build = |m: &mut Model, turn: f64| -> (Shape, Shape) {
        let rims: Vec<Shape> = [0.0, 1.0, 2.0, 3.0]
            .into_iter()
            .zip(0..)
            .map(|(z, k)| rim(m, z, r, turn + 0.5 * f64::from(k)))
            .collect();
        let wires: Vec<Vec<Shape>> = rims
            .iter()
            .zip(0..)
            .map(|(e, k)| vec![if k % 2 == 0 { e.clone() } else { e.reversed() }])
            .collect();
        let side = ogeom_algo::make_face_with_pcurves(m, cylinder(r, 3.0), &wires, T)
            .unwrap()
            .shape;
        let mut faces = vec![side.clone()];
        for (z, k) in [0.0, 1.0, 2.0, 3.0].into_iter().zip(0..) {
            faces.push(cap(m, z, &rims[k], None, k % 2 == 1));
        }
        let shell = ogeom_algo::make_shell(m, &faces).unwrap().shape;
        (m.add_solid(&[shell]).unwrap(), side)
    };
    for turn in TURNS {
        let mut m = Model::new();
        let (_, side) = build(&mut m, turn);
        for face in [side.clone(), side.reversed()] {
            let got = surface_properties(&m, &face, Deflection::default(), T).unwrap();
            assert_eq!(got.deflection, 0.0, "rims at {turn}: wall left to the mesh");
            assert!(
                (got.mass - wall_area).abs() <= 1e-10 * wall_area,
                "rims at {turn}: wall {} against {wall_area}",
                got.mass
            );
        }
    }
    measure_as_revolved(
        "two drums on one wall",
        &expected,
        area,
        |m, turn, _| build(m, turn).0,
        (false, false),
    );
}
