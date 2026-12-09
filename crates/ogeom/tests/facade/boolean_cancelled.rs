//! A boolean whose watch is cancelled while it runs returns `Cancelled` or
//! the solid it builds unwatched, never anything between.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{make_box, make_cylinder, volume_properties};
use ogeom::boolean::cut;
use ogeom::core::progress::{Watch, watched};
use ogeom::core::{OgeomError, Tolerances};
use ogeom::math::{Direction, Frame, Point};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn read(model: &Model, shape: &Shape) -> (u64, usize) {
    let volume = volume_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass;
    let faces = explore_unique(model, shape, ShapeType::Face).unwrap().len();
    (volume.to_bits(), faces)
}

/// The cube with an upright bore, and a second bore across it whose
/// section with the first is marched.
fn crossing(model: &mut Model) -> (Shape, Shape) {
    let block = make_box(model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let upright = Frame::new(Point::new(5.0, 5.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let upright = make_cylinder(model, upright, 2.5, 12.0, T).unwrap().shape;
    let held = cut(model, &block, &upright, T).unwrap().shape;
    let across = Frame::new(Point::new(-1.0, 4.0, 5.5), Direction::X, Direction::Y, T).unwrap();
    let across = make_cylinder(model, across, 2.0, 12.0, T).unwrap().shape;
    (held, across)
}

#[test]
fn a_cut_cancelled_while_it_runs_returns_cancelled_or_the_whole_solid() {
    let mut model = Model::new();
    let (held, across) = crossing(&mut model);
    let started = ogeom::core::clock::Instant::now();
    let alone = cut(&mut model, &held, &across, T).unwrap().shape;
    let took = started.elapsed();
    let alone = read(&model, &alone);
    // Cancelled at growing delays, the cut is stopped at different points
    // of its work, some inside a march, until it outruns the cancel.
    let mut stopped = 0;
    for step in 0..=24u32 {
        let mut model = Model::new();
        let (held, across) = crossing(&mut model);
        let watch = Watch::new();
        let stop = watch.canceller();
        let built = std::thread::scope(|scope| {
            scope.spawn(move || {
                std::thread::sleep(took * step / 16);
                stop.cancel();
            });
            watched(&watch, || cut(&mut model, &held, &across, T))
        });
        match built {
            Ok(built) => assert_eq!(
                read(&model, &built.shape),
                alone,
                "cancelled after {step}/16 of the cut, it builds the whole solid"
            ),
            Err(OgeomError::Cancelled) => stopped += 1,
            Err(e) => panic!("cancelled after {step}/16 of the cut: {e}"),
        }
    }
    assert!(stopped > 0, "some cancel lands before the cut ends");
}

/// `run` cancelled at growing delays, from nothing to half again as long
/// as it takes: every attempt answers `Cancelled` or exactly what `run`
/// answers unwatched, and some are cancelled.
fn cancelled_or_whole<T: PartialEq + std::fmt::Debug>(
    what: &str,
    run: impl Fn() -> ogeom::core::OgeomResult<T> + Sync,
) {
    let started = ogeom::core::clock::Instant::now();
    let alone = run().unwrap();
    let took = started.elapsed();
    let mut stopped = 0;
    for step in 0..=48u32 {
        let watch = Watch::new();
        let stop = watch.canceller();
        let found = std::thread::scope(|scope| {
            scope.spawn(move || {
                std::thread::sleep(took * step / 32);
                stop.cancel();
            });
            watched(&watch, &run)
        });
        match found {
            Ok(found) => assert!(
                found == alone,
                "{what} cancelled after {step}/32 of its run answers in whole"
            ),
            Err(OgeomError::Cancelled) => stopped += 1,
            Err(e) => panic!("{what} cancelled after {step}/32 of its run: {e}"),
        }
    }
    assert!(stopped > 0, "some cancel lands before {what} ends");
}

#[test]
fn a_march_cancelled_while_it_runs_returns_cancelled_or_its_whole_answer() {
    use ogeom::geom::{CylinderSurface, SurfaceGeometry};
    use ogeom::intersect::{
        IntersectOptions, Marching, branches, intersect_surfaces_within, seeds, trace,
    };
    use ogeom::math::Cylinder;
    let cylinder = |frame: Frame, r: f64| -> SurfaceGeometry {
        CylinderSurface::new(Cylinder::new(frame, r, T).unwrap(), (0.0, 12.0))
            .unwrap()
            .into()
    };
    let upright = Frame::new(Point::new(5.0, 5.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let across = Frame::new(Point::new(-1.0, 4.0, 5.5), Direction::X, Direction::Y, T).unwrap();
    let (a, b) = (cylinder(upright, 2.5), cylinder(across, 2.0));
    let marching = Marching::default();
    cancelled_or_whole("the section", || {
        intersect_surfaces_within(&a, &b, (None, None), IntersectOptions::default(), T)
    });
    cancelled_or_whole("the branches", || branches(&a, &b, marching, T));
    let seed = seeds(&a, &b, marching, T).unwrap()[0];
    cancelled_or_whole("a trace", || trace(&a, &b, seed, marching, T));
}
