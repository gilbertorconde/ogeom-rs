//! The N-sided filling is a function of its boundary: the patch over a
//! loop is the same whichever side the loop is given from, whichever way
//! round its sides are listed and its corners walked. A loop turned,
//! moved, scaled or mirrored fills with the patch carried along with it
//! where the loop's spread names the grid's direction, and with a patch
//! one of the loop's own turns carries onto it where its symmetry seen in
//! the plane is its own: the threefold hexagon here, not a loop of eight
//! or sixteen corners rising and falling in turn.
//!
//! Patches are compared by their control nets, as sets of points: a net
//! turned a quarter or a half turn in its own chart is the same surface.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{make_edge_between, make_filling_n_fixed, make_vertex};
use ogeom_core::Tolerances;
use ogeom_geom::{Continuity, LineCurve, SurfaceGeometry};
use ogeom_math::{Axis, Direction, Point, Transform, Vector};
use ogeom_offset::{FillBoundary, make_filling_n};
use ogeom_topo::{Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// The edges of the closed polygon through `corners`, in order.
fn polygon(model: &mut Model, corners: &[Point]) -> Vec<Shape> {
    let vertices: Vec<Shape> = corners
        .iter()
        .map(|p| make_vertex(model, *p).shape)
        .collect();
    (0..corners.len())
        .map(|k| {
            let (a, b) = (corners[k], corners[(k + 1) % corners.len()]);
            make_edge_between(
                model,
                LineCurve::segment(a, b, T).unwrap().into(),
                (0.0, a.distance(b)),
                &vertices[k],
                &vertices[(k + 1) % corners.len()],
                T,
            )
            .unwrap()
            .shape
        })
        .collect()
}

/// The control net of the patch filling the polygon through `corners` to
/// `tolerance`, its sides given from side `start`, forward or backward.
fn net(corners: &[Point], start: usize, backward: bool, tolerance: f64) -> Vec<Point> {
    let mut model = Model::new();
    let edges = polygon(&mut model, corners);
    let n = edges.len();
    let mut order: Vec<usize> = (0..n).map(|k| (start + k) % n).collect();
    if backward {
        order.reverse();
    }
    let boundary: Vec<FillBoundary> = order
        .iter()
        .map(|&k| FillBoundary {
            edge: edges[k].clone(),
            support: None,
            continuity: Continuity::C0,
        })
        .collect();
    let filled = make_filling_n(&mut model, &boundary, &[], tolerance, T).unwrap();
    let face = model
        .node(&filled.built.shape)
        .unwrap()
        .data()
        .as_face()
        .unwrap()
        .surface;
    let SurfaceGeometry::BSpline(patch) = model.geometry().surface(face).unwrap() else {
        panic!("the filling is not a spline patch")
    };
    patch.grid().points().iter().map(|w| w.point()).collect()
}

/// How far the farthest point of either net stands from the other net.
fn apart(a: &[Point], b: &[Point]) -> f64 {
    let one_way = |a: &[Point], b: &[Point]| {
        a.iter()
            .map(|p| {
                b.iter()
                    .map(|q| p.distance(*q))
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max)
    };
    if a.len() != b.len() {
        return f64::INFINITY;
    }
    one_way(a, b).max(one_way(b, a))
}

/// `count` corners round a circle of radius `radius` about z, the first
/// at longitude `from`, rising and falling by `wave` every other corner (a
/// twofold or threefold symmetry for six corners, depending on `wave`) and
/// stretched by `stretch` along x.
fn corners(count: u32, radius: f64, from: f64, wave: f64, stretch: f64) -> Vec<Point> {
    (0..count)
        .map(|k| {
            let a = std::f64::consts::TAU.mul_add(f64::from(k) / f64::from(count), from);
            let rise = if k % 2 == 0 { wave } else { -wave };
            Point::new(stretch * radius * a.cos(), radius * a.sin(), rise)
        })
        .collect()
}

/// `degrees` in radians.
fn deg(degrees: f64) -> f64 {
    degrees.to_radians()
}

/// The tolerance loops of size 4 are filled to.
const TOLERANCE: f64 = 1e-4;

/// How far two nets fitted to one loop may stand apart: the loop's points
/// sampled in another order round apart, and the fit carries that into its
/// controls by up to a few hundredths of a millionth on loops of this
/// size, far less than a grid turned by any angle the loop does not
/// repeat under moves them.
const ROUNDING: f64 = 5e-8;

/// `corners` walked the other way round.
fn reversed(corners: &[Point]) -> Vec<Point> {
    corners.iter().rev().copied().collect()
}

/// Each loop, given from each of its sides, its sides listed either way
/// round and its corners walked either way round, fills with one patch.
#[test]
fn a_filling_is_the_same_from_every_starting_side_and_either_way_round() {
    // A hexagon rising and falling every other corner (threefold), a
    // square saddle (fourfold seen along its normal), a stretched hexagon
    // (no rotational symmetry seen along its normal) and a flat octagon,
    // and loops standing where their own grid directions lie half way
    // between alike ones about the world's axes: a corner or a side's
    // middle on them.
    let loops = [
        ("threefold hexagon", corners(6, 2.0, 0.0, 0.5, 1.0)),
        ("saddle square", corners(4, 2.0, 0.0, 0.5, 1.0)),
        ("stretched hexagon", corners(6, 2.0, 0.0, 0.5, 1.6)),
        ("flat octagon", corners(8, 2.0, 0.0, 0.0, 1.0)),
        (
            "saddle square at 45 degrees",
            corners(4, 2.0, deg(45.0), 0.5, 1.0),
        ),
        (
            "flat octagon on its sides",
            corners(8, 2.0, deg(22.5), 0.0, 1.0),
        ),
        (
            "threefold hexagon at 15 degrees",
            corners(6, 2.0, deg(15.0), 0.5, 1.0),
        ),
        (
            "flat dodecagon on its sides",
            corners(12, 2.0, deg(15.0), 0.0, 1.0),
        ),
        (
            "flat triangle at 15 degrees",
            corners(3, 2.0, deg(15.0), 0.0, 1.0),
        ),
    ];
    for (name, loop_) in loops {
        let first = net(&loop_, 0, false, TOLERANCE);
        for (way, walked) in [("forward", loop_.clone()), ("reversed", reversed(&loop_))] {
            for start in 0..walked.len() {
                for backward in [false, true] {
                    let other = net(&walked, start, backward, TOLERANCE);
                    let d = apart(&first, &other);
                    assert!(
                        d <= ROUNDING,
                        "{name}, corners {way}, from side {start}, backward \
                         {backward}: nets {d} apart"
                    );
                }
            }
        }
    }
}

/// A loop turned, moved, scaled or mirrored fills with its patch carried
/// along: the same net where the loop's spread names the grid's direction
/// (a stretched loop, a fourfold one), and the net carried onto the moved
/// loop by one of its own turns where it has a threefold symmetry, its
/// heights repeating with it.
#[test]
fn a_turned_moved_scaled_or_mirrored_loop_fills_with_its_patch_carried_along() {
    let tilt = Direction::new(Vector::new(0.3, -0.5, 0.8), T).unwrap();
    let placements = [
        Transform::rotation(
            Axis {
                location: Point::ORIGIN,
                direction: Direction::Z,
            },
            0.37,
        ),
        Transform::rotation(
            Axis {
                location: Point::new(1.0, -2.0, 0.5),
                direction: tilt,
            },
            2.2,
        ),
        Transform::translation(Vector::new(5.0, -3.0, 7.0))
            * Transform::scaling(Point::ORIGIN, 2.5, T).unwrap(),
        Transform::plane_mirror(Point::new(1.0, 0.5, -2.0), tilt),
    ];
    // (name, corners, the turns about z through the loop's middle that
    // carry it onto itself)
    let loops: [(&str, Vec<Point>, u32); 3] = [
        ("stretched hexagon", corners(6, 2.0, 0.0, 0.5, 1.6), 1),
        ("saddle square", corners(4, 2.0, 0.0, 0.5, 1.0), 1),
        ("threefold hexagon", corners(6, 2.0, 0.0, 0.5, 1.0), 3),
    ];
    for (name, loop_, symmetry) in &loops {
        let first = net(loop_, 0, false, TOLERANCE);
        for placement in &placements {
            let moved: Vec<Point> = loop_.iter().map(|p| placement.apply(*p)).collect();
            // A scaled loop is filled to the tolerance scaled with it.
            let scale = placement.scale_factor().abs();
            let other = net(&moved, 0, false, TOLERANCE * scale);
            let best = (0..*symmetry)
                .map(|j| {
                    let turn = Transform::rotation(
                        Axis {
                            location: Point::ORIGIN,
                            direction: Direction::Z,
                        },
                        std::f64::consts::TAU * f64::from(j) / f64::from(*symmetry),
                    );
                    let carried: Vec<Point> = first
                        .iter()
                        .map(|p| placement.apply(turn.apply(*p)))
                        .collect();
                    apart(&carried, &other)
                })
                .fold(f64::INFINITY, f64::min);
            assert!(
                best <= ROUNDING * scale,
                "{name} under {placement:?}: nets {best} apart"
            );
        }
    }
}

/// A twelve-cornered loop rising and falling by 0.3 every other corner:
/// its grid along its own directions misses the tolerance on the finest
/// net, and along the directions halfway between them it meets it. It
/// fills, with one net, from every side either way round, wherever it
/// starts.
#[test]
#[ignore = "heavy: 192 fillings, each first fitted on every net along a direction that misses"]
fn a_wavy_dodecagon_fills_along_the_grid_its_own_directions_miss() {
    for from in [0.0, 7.0, 15.0, 22.5] {
        let loop_ = corners(12, 2.0, deg(from), 0.3, 1.0);
        let first = net(&loop_, 0, false, TOLERANCE);
        for (way, walked) in [("forward", loop_.clone()), ("reversed", reversed(&loop_))] {
            for start in 0..walked.len() {
                for backward in [false, true] {
                    let other = net(&walked, start, backward, TOLERANCE);
                    let d = apart(&first, &other);
                    assert!(
                        d <= ROUNDING,
                        "from {from} degrees, corners {way}, side {start}, backward \
                         {backward}: nets {d} apart"
                    );
                }
            }
        }
    }
}

/// The same loop from two of its sides and with its corners walked the
/// other way, so the default tier sees the second direction taken.
#[test]
fn a_wavy_dodecagon_fills_from_two_of_its_sides() {
    let loop_ = corners(12, 2.0, deg(7.0), 0.3, 1.0);
    let first = net(&loop_, 0, false, TOLERANCE);
    for other in [
        net(&loop_, 5, true, TOLERANCE),
        net(&reversed(&loop_), 0, false, TOLERANCE),
    ] {
        assert!(apart(&first, &other) <= ROUNDING);
    }
}

/// Wavy octagons fill on nets no heavier than their own grid directions
/// give: those meet the tolerance, so the halfway ones are not tried.
#[test]
fn a_wavy_octagon_fills_on_its_own_grid() {
    for (wave, most) in [(0.1, 18 * 18), (0.3, 60 * 60)] {
        for from in [0.0, 7.0, 15.0, 22.5] {
            let size = net(&corners(8, 2.0, deg(from), wave, 1.0), 0, false, TOLERANCE).len();
            assert!(
                size <= most,
                "wave {wave} from {from} degrees: {size} controls"
            );
        }
    }
}

/// A sixteen-cornered loop rising and falling by 0.1 every other corner:
/// its spread names no direction below order 16. It fills with one net
/// with its corners walked either way round, at each of seven starts.
#[test]
#[ignore = "heavy: 14 fillings of a sixteen-sided loop"]
fn a_sixteen_cornered_loop_fills_wherever_it_starts() {
    for from in [0.0, 2.0, 4.0, 5.625, 7.0, 9.0, 11.25] {
        let loop_ = corners(16, 2.0, deg(from), 0.1, 1.0);
        let first = net(&loop_, 0, false, TOLERANCE);
        let other = net(&reversed(&loop_), 0, false, TOLERANCE);
        let d = apart(&first, &other);
        assert!(d <= ROUNDING, "from {from} degrees: nets {d} apart");
    }
}

/// The same loop at one start, so the default tier sees an order past 12.
#[test]
fn a_sixteen_cornered_loop_fills_either_way_round() {
    let loop_ = corners(16, 2.0, deg(2.0), 0.1, 1.0);
    let first = net(&loop_, 0, false, TOLERANCE);
    let other = net(&reversed(&loop_), 0, false, TOLERANCE);
    assert!(apart(&first, &other) <= ROUNDING);
}

/// A 28-cornered loop rising and falling by 0.015 every other corner,
/// read at order 28: it fills with one net with its corners walked either
/// way round.
#[test]
fn a_twenty_eight_cornered_loop_fills_either_way_round() {
    let loop_ = corners(28, 2.0, deg(7.0), 0.015, 1.0);
    let first = net(&loop_, 0, false, TOLERANCE);
    let other = net(&reversed(&loop_), 0, false, TOLERANCE);
    assert!(apart(&first, &other) <= ROUNDING);
}

/// Loops of 36 and 40 corners rising and falling by 0.005, read at their
/// own orders: each fills with one net from two of its sides, its
/// corners walked either way round.
#[test]
fn loops_of_thirty_six_and_forty_corners_fill_either_way_round() {
    for count in [36, 40] {
        let loop_ = corners(count, 2.0, deg(3.0), 0.005, 1.0);
        let first = net(&loop_, 0, false, TOLERANCE);
        for other in [
            net(&loop_, 5, true, TOLERANCE),
            net(&reversed(&loop_), 0, false, TOLERANCE),
        ] {
            let d = apart(&first, &other);
            assert!(d <= ROUNDING, "{count} corners: nets {d} apart");
        }
    }
}

/// A 66-cornered loop rising and falling by 0.001: alike every way up to
/// the last order read, so it takes the world's direction. It fills with
/// one net from two of its sides, its corners walked either way round.
#[test]
fn a_loop_past_the_last_order_read_fills_along_the_world_s_direction() {
    let loop_ = corners(66, 2.0, deg(3.0), 0.001, 1.0);
    let first = net(&loop_, 0, false, TOLERANCE);
    for other in [
        net(&loop_, 5, true, TOLERANCE),
        net(&reversed(&loop_), 0, false, TOLERANCE),
    ] {
        assert!(apart(&first, &other) <= ROUNDING);
    }
}

/// The wavy dodecagon fitted once on a net of 40 controls a side: along
/// the loop's own directions that net misses the tolerance, along the
/// halfway ones it meets it, and the fixed fit takes the halfway ones.
#[test]
fn a_fixed_net_fit_takes_the_direction_that_meets_the_tolerance() {
    let loop_ = corners(12, 2.0, deg(7.0), 0.3, 1.0);
    for walked in [loop_.clone(), reversed(&loop_)] {
        let (gap, _) = fixed_fit(&walked, 40, None);
        assert!(gap <= TOLERANCE, "gap {gap}");
    }
}

/// The fixed fit of `walked`'s polygon on a net of `controls`, held to
/// `z <= cap` where one is given: the widest side gap and how far the
/// patch stands past the cap.
fn fixed_fit(walked: &[Point], controls: usize, cap: Option<f64>) -> (f64, f64) {
    let mut model = Model::new();
    let boundary: Vec<FillBoundary> = polygon(&mut model, walked)
        .into_iter()
        .map(|edge| FillBoundary {
            edge,
            support: None,
            continuity: Continuity::C0,
        })
        .collect();
    let below = move |p: Point| -> (f64, Vector) { (p.z - cap.unwrap_or(0.0), Vector::Z) };
    let region: Option<ogeom_algo::FillRegion<'_>> = cap.map(|_| &below as _);
    let (filled, past) =
        make_filling_n_fixed(&mut model, &boundary, &[], TOLERANCE, controls, region, T).unwrap();
    (filled.sides.iter().map(|s| s.gap).fold(0.0, f64::max), past)
}

/// Where every direction's fixed fit misses, the first direction's is
/// built. The sixteen-cornered loop on a net of 27 misses along both of
/// its directions, by a gap of 1.14e-4 along its own and 1.78e-4 halfway;
/// the wavy dodecagon on a net of 6 held to `z <= 0.25` stands 0.019
/// past the cap along its own direction and 5.07 halfway.
#[test]
fn a_fixed_net_fit_that_misses_every_way_is_the_first_direction_s() {
    let sixteen = corners(16, 2.0, deg(2.0), 0.1, 1.0);
    let dodecagon = corners(12, 2.0, deg(7.0), 0.3, 1.0);
    for walked in [sixteen.clone(), reversed(&sixteen)] {
        let (gap, _) = fixed_fit(&walked, 27, None);
        assert!(gap > TOLERANCE && gap < 1.5e-4, "gap {gap}");
    }
    for walked in [dodecagon.clone(), reversed(&dodecagon)] {
        let (gap, past) = fixed_fit(&walked, 6, Some(0.25));
        assert!(
            gap > TOLERANCE || past > TOLERANCE,
            "the fit meets every check"
        );
        assert!(past < 1.0, "past the cap by {past}");
    }
}
