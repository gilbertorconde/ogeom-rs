//! Booleans of parts from a few millimetres across down to a few tenths of
//! a micrometre, in a model in millimetres: a box less a cylinder through
//! it, a ball in common with a box over its upper half, two balls, a small
//! ball against a large one, two crossed cylinders and a torus less a box
//! beside its axis. Each result
//! is valid and holds the volume, area and centre worked in closed form,
//! or those of its twin a few millimetres across scaled down, at every
//! size; the smallest may instead be refused by name.
#![allow(clippy::unwrap_used, reason = "test code")]

use core::f64::consts::{PI, TAU};

use ogeom_core::Tolerances;
use ogeom_math::{Direction, Frame, Point};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The sizes, as scales of parts a few millimetres across.
const SCALES: [f64; 7] = [1.0, 1e-1, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4];

/// Checks `shape` valid and of `volume`, `area` and `centre`, each to
/// rounding: a part in a thousand million, and the centre within a
/// thousand-millionth of the scale `s`.
fn holds(case: &str, model: &Model, shape: &Shape, volume: f64, area: f64, centre: Point, s: f64) {
    holds_within(case, model, shape, (volume, area, centre), s, 1e-9);
}

/// [`holds`] to a share `within` of each closed form, and the centre
/// within that share of the scale `s`.
fn holds_within(
    case: &str,
    model: &Model,
    shape: &Shape,
    (volume, area, centre): (f64, f64, Point),
    s: f64,
    within: f64,
) {
    let report = ogeom_algo::check(model, shape, T).unwrap();
    assert!(report.is_valid(), "{case}: {report}");
    let deflection = Deflection::default();
    let mass = ogeom_algo::volume_properties(model, shape, deflection, T).unwrap();
    let skin = ogeom_algo::surface_properties(model, shape, deflection, T).unwrap();
    for (what, found, want) in [("volume", &mass, volume), ("area", &skin, area)] {
        assert!(
            found.deflection == 0.0 && (found.mass - want).abs() <= within * want,
            "{case}: {what} {} against {want}, at a deflection of {}",
            found.mass,
            found.deflection
        );
    }
    assert!(
        mass.centre.distance(centre) <= within * s,
        "{case}: centre {:?} against {centre:?}",
        mass.centre
    );
}

/// The widest tolerance any edge of `shape` states.
fn widest_edge(model: &Model, shape: &Shape) -> f64 {
    explore_unique(model, shape, ShapeType::Edge)
        .unwrap()
        .iter()
        .map(|e| {
            model
                .node(e)
                .unwrap()
                .data()
                .as_edge()
                .unwrap()
                .tolerance
                .get()
        })
        .fold(0.0, f64::max)
}

/// The share of its `volume` and of its `area` that the tolerance its edges
/// state leaves unsettled in `shape`. A face is trimmed by
/// pcurves that may lie anywhere within its edges' tolerance `delta` of
/// them, so the region it covers may gain or lose a band that wide along
/// its boundary: over the two faces each edge bounds, at most twice the
/// edges' length times `delta` of area. Through the divergence theorem a
/// band of area `a` no further than the shape's diagonal `reach` from its
/// centre moves the volume by at most `a reach / 3`. A part `s` across has
/// edges a few `s` long, an area of a few `s^2` and a volume of order
/// `s^3`, so both shares are of order `delta / s`.
fn tolerance_shares(model: &Model, shape: &Shape, volume: f64, area: f64) -> (f64, f64) {
    let delta = widest_edge(model, shape);
    let length = ogeom_algo::linear_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass;
    let reach = ogeom_algo::shape_bounds(model, shape, T)
        .unwrap()
        .diagonal();
    let band = 2.0 * length * delta;
    (band * reach / 3.0 / volume, band / area)
}

#[test]
fn a_tiny_box_less_a_bore_through_it_holds_its_closed_forms() {
    for s in SCALES {
        let mut model = Model::new();
        let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (4.0 * s, 4.0 * s, 2.0 * s), T)
            .unwrap()
            .shape;
        let axis = Frame::new(
            Point::new(2.0 * s, 2.0 * s, -s),
            Direction::Z,
            Direction::X,
            T,
        )
        .unwrap();
        let tool = ogeom_algo::make_cylinder(&mut model, axis, s, 4.0 * s, T)
            .unwrap()
            .shape;
        let bored = ogeom_bool::cut(&mut model, &block, &tool, T).unwrap().shape;
        // The block less a disc of radius 1 two high; the two faces less
        // the disc, the four sides and the bore's wall.
        holds(
            &format!("bored block at {s}"),
            &model,
            &bored,
            (32.0 - TAU) * s.powi(3),
            (2.0 * (16.0 - PI) + 32.0 + 2.0 * TAU) * s * s,
            Point::new(2.0 * s, 2.0 * s, s),
            s,
        );
    }
}

#[test]
fn a_tiny_ball_in_common_with_a_box_over_its_upper_half_is_a_half_ball() {
    let r = 1.5_f64;
    for s in SCALES {
        let mut model = Model::new();
        let ball = ogeom_algo::make_sphere(&mut model, Frame::WORLD, r * s, T)
            .unwrap()
            .shape;
        let corner = Frame::new(
            Point::new(-2.0 * s, -2.0 * s, 0.0),
            Direction::Z,
            Direction::X,
            T,
        )
        .unwrap();
        let block = ogeom_algo::make_box(&mut model, corner, (4.0 * s, 4.0 * s, 2.0 * s), T)
            .unwrap()
            .shape;
        let half = ogeom_bool::common(&mut model, &ball, &block, T)
            .unwrap()
            .shape;
        let rs = r * s;
        holds(
            &format!("half ball at {s}"),
            &model,
            &half,
            2.0 / 3.0 * PI * rs.powi(3),
            3.0 * PI * rs * rs,
            Point::new(0.0, 0.0, 3.0 * rs / 8.0),
            s,
        );
    }
}

/// The volume, area and centre's `x` of the common, the fuse and the cut
/// of two balls of radius `r` whose centres stand `d` apart along `x`, the
/// first at the origin. The common is a lens of two caps of height
/// `h = r - d / 2`, of volume pi (4r + d)(2r - d)^2 / 12 and area
/// 2 (2 pi r h), centred halfway. The fuse is both balls less the lens
/// once, centred halfway; the cut is the first ball less the lens, its
/// area the ball's, the cap it loses matched by the cap it gains.
fn two_balls(r: f64, d: f64) -> [(&'static str, f64, f64, f64); 3] {
    let ball = 4.0 / 3.0 * PI * r.powi(3);
    let lens = PI * (4.0 * r + d) * (2.0 * r - d).powi(2) / 12.0;
    let cap = 2.0 * PI * r * (r - d / 2.0);
    let sphere = 4.0 * PI * r * r;
    [
        ("common", lens, 2.0 * cap, d / 2.0),
        ("fuse", 2.0 * ball - lens, 2.0 * sphere - 2.0 * cap, d / 2.0),
        ("cut", ball - lens, sphere, -lens * d / 2.0 / (ball - lens)),
    ]
}

#[test]
fn two_tiny_balls_meet_in_their_closed_forms_or_are_refused() {
    for r in [1.0, 1e-2, 1e-3, 5e-4, 2e-4, 1e-4] {
        for k in [0.5, 1.0, 1.5] {
            let d = k * r;
            for (name, volume, area, x) in two_balls(r, d) {
                let mut model = Model::new();
                let a = ogeom_algo::make_sphere(&mut model, Frame::WORLD, r, T)
                    .unwrap()
                    .shape;
                let at =
                    Frame::new(Point::new(d, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap();
                let b = ogeom_algo::make_sphere(&mut model, at, r, T).unwrap().shape;
                let built = match name {
                    "common" => ogeom_bool::common(&mut model, &a, &b, T),
                    "fuse" => ogeom_bool::fuse(&mut model, &a, &b, T),
                    _ => ogeom_bool::cut(&mut model, &a, &b, T),
                };
                let case = format!("{name} of balls of radius {r}, {k} r apart");
                // A ball of radius a hundredth of a millimetre or more is
                // built; a smaller one is built to its closed forms or
                // refused by name. The lens's rims are fitted on the balls'
                // charts, and its measures are held to a part in ten
                // million, which they keep at every size.
                let shape = match built {
                    Ok(built) => built.shape,
                    Err(error) if r < 1e-2 => {
                        assert!(!error.to_string().is_empty(), "{case}");
                        continue;
                    }
                    Err(error) => panic!("{case}: {error}"),
                };
                let centre = Point::new(x, 0.0, 0.0);
                holds_within(&case, &model, &shape, (volume, area, centre), r, 1e-7);
            }
        }
    }
}

#[test]
fn a_tiny_ball_against_a_large_one_beside_it_is_its_closed_form_or_refused() {
    // A ball of radius r at the origin and one of radius R whose sphere
    // crosses the plane x = r / 2 on the small sphere's own circle there,
    // its nearest point d along x. The common is the small ball's cap of
    // height r / 2 beyond the plane with the large ball's cap of height
    // r / 2 - d before it; the cut, the small ball less the common, swaps
    // the small ball's cap for the large one's on its skin; the fuse, both
    // balls less the common once, loses both caps from its skin.
    let cap = |h: f64, p: f64| PI * h * h * (3.0 * p - h) / 3.0;
    for (big, r) in [
        (1.0_f64, 1e-3_f64),
        (1.0, 5e-4),
        (1.0, 2e-4),
        (1.0, 1e-4),
        (10.0, 1e-3),
        (10.0, 5e-4),
        (10.0, 2e-4),
        (10.0, 1e-4),
        (100.0, 2e-4),
        (100.0, 1e-4),
    ] {
        let x = 3.0 * r * r / (4.0 * big * big);
        let d = r / 2.0 - big * x / (1.0 + (1.0 - x).sqrt());
        let (h, k) = (r / 2.0, big * x / (1.0 + (1.0 - x).sqrt()));
        let common = cap(h, r) + cap(k, big);
        let ball = 4.0 / 3.0 * PI * r.powi(3);
        let large_ball = 4.0 / 3.0 * PI * big.powi(3);
        let (small_cap, large_cap) = (TAU * r * h, TAU * big * k);
        let cases = [
            ("common", common, small_cap + large_cap),
            (
                "cut",
                ball - common,
                2.0 * TAU * r * r - small_cap + large_cap,
            ),
            (
                "fuse",
                ball + large_ball - common,
                2.0 * TAU * (r * r + big * big) - small_cap - large_cap,
            ),
        ];
        for (name, volume, area) in cases {
            let mut model = Model::new();
            let a = ogeom_algo::make_sphere(&mut model, Frame::WORLD, r, T)
                .unwrap()
                .shape;
            let at =
                Frame::new(Point::new(big + d, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap();
            let b = ogeom_algo::make_sphere(&mut model, at, big, T)
                .unwrap()
                .shape;
            let built = match name {
                "common" => ogeom_bool::common(&mut model, &a, &b, T),
                "fuse" => ogeom_bool::fuse(&mut model, &a, &b, T),
                _ => ogeom_bool::cut(&mut model, &a, &b, T),
            };
            let case = format!("{name} of a ball of radius {r} with one of radius {big}");
            let shape = match built {
                Ok(built) => built.shape,
                Err(error) => {
                    assert!(!error.to_string().is_empty(), "{case}");
                    continue;
                }
            };
            let report = ogeom_algo::check(&model, &shape, T).unwrap();
            assert!(report.is_valid(), "{case}: {report}");
            // Its sections are fitted to the small ball's own share of the
            // ordinary width: a hundredth of its extent.
            let widest = widest_edge(&model, &shape);
            assert!(
                widest <= 2.0 * 3.0_f64.sqrt() * r / 100.0,
                "{case}: an edge states {widest}"
            );
            // The section's images on the two charts are fitted, and the
            // large ball's cap is a few nanometres high: each measure holds
            // to the share its edges' tolerance leaves it (see
            // `tolerance_shares`), past rounding.
            let (by_volume, by_area) = tolerance_shares(&model, &shape, volume, area);
            let deflection = Deflection::default();
            let mass = ogeom_algo::volume_properties(&model, &shape, deflection, T).unwrap();
            let skin = ogeom_algo::surface_properties(&model, &shape, deflection, T).unwrap();
            for (what, found, want, within) in [
                ("volume", &mass, volume, by_volume),
                ("area", &skin, area, by_area),
            ] {
                assert!(
                    found.deflection == 0.0 && (found.mass - want).abs() <= (1e-9 + within) * want,
                    "{case}: {what} {} against {want}, at a deflection of {}",
                    found.mass,
                    found.deflection
                );
            }
        }
    }
}

#[test]
fn two_tiny_crossed_cylinders_meet_in_their_closed_forms_or_are_refused() {
    // Two cylinders of radius r and length 4 r crossing at right angles
    // through the origin. Their common is the bicylinder, of volume
    // 16 r^3 / 3 and area 16 r^2, half of it on each wall. The sections
    // between them are marched, not closed form.
    for r in [1.0, 1e-2, 1e-3, 5e-4, 2e-4, 1e-4] {
        let wall = 2.0 * PI * r * 4.0 * r;
        let ends = 2.0 * PI * r * r;
        let rod = PI * r * r * 4.0 * r;
        let bicylinder = 16.0 / 3.0 * r.powi(3);
        let cases = [
            ("common", bicylinder, 16.0 * r * r),
            (
                "fuse",
                2.0 * rod - bicylinder,
                2.0 * (wall + ends) - 16.0 * r * r,
            ),
            ("cut", rod - bicylinder, wall + ends),
        ];
        for (name, volume, area) in cases {
            let mut model = Model::new();
            let along_x = Frame::new(
                Point::new(-2.0 * r, 0.0, 0.0),
                Direction::X,
                Direction::Y,
                T,
            )
            .unwrap();
            let along_y = Frame::new(
                Point::new(0.0, -2.0 * r, 0.0),
                Direction::Y,
                Direction::Z,
                T,
            )
            .unwrap();
            let a = ogeom_algo::make_cylinder(&mut model, along_x, r, 4.0 * r, T)
                .unwrap()
                .shape;
            let b = ogeom_algo::make_cylinder(&mut model, along_y, r, 4.0 * r, T)
                .unwrap()
                .shape;
            let built = match name {
                "common" => ogeom_bool::common(&mut model, &a, &b, T),
                "fuse" => ogeom_bool::fuse(&mut model, &a, &b, T),
                _ => ogeom_bool::cut(&mut model, &a, &b, T),
            };
            let case = format!("{name} of crossed cylinders of radius {r}");
            let shape = match built {
                Ok(built) => built.shape,
                Err(error) if r < 1e-2 => {
                    assert!(!error.to_string().is_empty(), "{case}");
                    continue;
                }
                Err(error) => panic!("{case}: {error}"),
            };
            holds(&case, &model, &shape, volume, area, Point::ORIGIN, r);
        }
    }
}

#[test]
fn a_tiny_torus_less_a_box_beside_its_axis_is_its_large_twin_or_refused() {
    // A box over the half space x > 0.2 s takes from a torus of radii s and
    // 0.3 s the part of its tube past a plane parallel to its axis, which
    // crosses the tube on both sides of the hole; the fuse adds the box.
    // What is left is the part at s = 1 scaled by s in every direction; its
    // volume and area are that part's, times s^3 and s^2.
    let build = |model: &mut Model, s: f64, fuse: bool| {
        let ring = ogeom_algo::make_torus(model, Frame::WORLD, s, 0.3 * s, T)
            .unwrap()
            .shape;
        let corner = Frame::new(
            Point::new(0.2 * s, -2.0 * s, -2.0 * s),
            Direction::Z,
            Direction::X,
            T,
        )
        .unwrap();
        let block = ogeom_algo::make_box(model, corner, (4.0 * s, 4.0 * s, 4.0 * s), T)
            .unwrap()
            .shape;
        if fuse {
            ogeom_bool::fuse(model, &ring, &block, T)
        } else {
            ogeom_bool::cut(model, &ring, &block, T)
        }
    };
    let deflection = Deflection::default();
    for (name, fuse) in [("less", false), ("fused with", true)] {
        let mut model = Model::new();
        let twin = build(&mut model, 1.0, fuse).unwrap().shape;
        let volume = ogeom_algo::volume_properties(&model, &twin, deflection, T).unwrap();
        let area = ogeom_algo::surface_properties(&model, &twin, deflection, T).unwrap();
        assert!(volume.deflection == 0.0 && area.deflection == 0.0);
        for s in [1e-1, 1e-2, 1e-3, 7e-4, 5e-4, 3e-4, 1e-4] {
            let mut model = Model::new();
            let case = format!("a torus of radius {s} {name} a box beside its axis");
            let shape = match build(&mut model, s, fuse) {
                Ok(built) => built.shape,
                Err(error) if s < 5e-4 => {
                    assert!(!error.to_string().is_empty(), "{case}");
                    continue;
                }
                Err(error) => panic!("{case}: {error}"),
            };
            let centre = Point::new(
                volume.centre.x * s,
                volume.centre.y * s,
                volume.centre.z * s,
            );
            let want = (volume.mass * s.powi(3), area.mass * s * s, centre);
            // The sections are fitted on the tube's chart, to a hundredth
            // of the part across at most, and each measure is unsettled by
            // the share its edges' tolerance leaves it (see
            // `tolerance_shares`), past rounding.
            let (by_volume, by_area) = tolerance_shares(&model, &shape, want.0, want.1);
            holds_within(
                &case,
                &model,
                &shape,
                want,
                s,
                1e-9 + by_volume.max(by_area),
            );
        }
    }
}
