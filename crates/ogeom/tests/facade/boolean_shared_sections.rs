//! Booleans run inside `sharing_sections` take a section an earlier one
//! asked from its answer, and build what they build alone. The runs of one
//! boolean share what each pair of faces finds in the same way, and a
//! pair is taken again only where every input to it is the same.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{make_box, make_compound, make_cylinder, make_sphere, volume_properties};
use ogeom::boolean::{common, cut, fuse, sharing_sections};
use ogeom::core::progress::{Watch, watched};
use ogeom::core::{OgeomError, Tolerance, Tolerances};
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A 10 mm cube with a bore of radius 2 leaning through it, cut, read as
/// its volume's bits and its face count, with the sections the cut solved.
fn bored(model: &mut Model) -> ((u64, usize), usize) {
    let block = make_box(model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let axis = Direction::new(Vector::new(0.3, 0.2, 1.0), T).unwrap();
    let at = Frame::new(Point::new(3.5, 4.0, -2.0), axis, Direction::X, T).unwrap();
    let bore = make_cylinder(model, at, 2.0, 16.0, T).unwrap().shape;
    let (built, work) = ogeom_bool::work::counted(|| cut(model, &block, &bore, T));
    let shape = built.unwrap().shape;
    (read(model, &shape), work.sections_solved)
}

fn read(model: &Model, shape: &Shape) -> (u64, usize) {
    let volume = volume_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass;
    let faces = explore_unique(model, shape, ShapeType::Face).unwrap().len();
    (volume.to_bits(), faces)
}

#[test]
fn a_boolean_asking_sections_an_earlier_one_asked_solves_none_and_builds_the_same() {
    let alone = bored(&mut Model::new());
    assert!(alone.1 > 0, "the cut solves its sections");
    let (first, again, after) = sharing_sections(|| {
        let mut model = Model::new();
        let first = bored(&mut model);
        // A sharing inside another is the outer one, and ending it ends
        // nothing.
        let again = sharing_sections(|| bored(&mut model));
        let after = bored(&mut model);
        (first, again, after)
    });
    assert_eq!(
        first, alone,
        "the first cut inside solves as many and builds the same"
    );
    for later in [again, after] {
        assert_eq!(later.0, alone.0, "a later cut builds the same");
        assert_eq!(later.1, 0, "a later cut takes every section from the first");
    }
    // Outside, the answers are gone.
    assert_eq!(bored(&mut Model::new()), alone);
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
fn a_cut_cancelled_inside_a_sharing_leaves_no_answer_behind() {
    let mut model = Model::new();
    let (held, across) = crossing(&mut model);
    let started = ogeom::core::clock::Instant::now();
    let alone = cut(&mut model, &held, &across, T).unwrap().shape;
    let took = started.elapsed();
    let alone = read(&model, &alone);
    // Cancelled at growing delays, the watched cut stops at different
    // points of its work, some inside a march. Once it outruns its cancel,
    // longer delays add nothing; on a busy machine it may never.
    for step in 0..=24u32 {
        let finished = sharing_sections(|| {
            let mut model = Model::new();
            let (held, across) = crossing(&mut model);
            let watch = Watch::new();
            let stop = watch.canceller();
            let stopped = std::thread::scope(|scope| {
                scope.spawn(move || {
                    std::thread::sleep(took * step / 16);
                    stop.cancel();
                });
                watched(&watch, || cut(&mut model, &held, &across, T))
            });
            assert!(matches!(stopped, Ok(_) | Err(OgeomError::Cancelled)));
            let later = cut(&mut model, &held, &across, T)
                .expect("a cut after a cancelled one, outside its watch, succeeds")
                .shape;
            assert_eq!(read(&model, &later), alone, "and builds the same");
            stopped.is_ok()
        });
        if finished {
            break;
        }
    }
}

#[test]
fn a_boolean_run_again_finds_each_pair_of_faces_once() {
    // A slot 1e-4 wide through the top half of a unit block, one of whose
    // top edges, square to the slot, states 1e-4: the boolean takes more
    // than one run to build, each asking the same pairs of faces. The
    // slot's two walls cross the block's top, front and back faces, and
    // its floor the front and back: eight pairs of faces meet, each found
    // once however many runs ask it. Each result is the closed-form volume.
    let w = 1e-4;
    for swap in [false, true] {
        for op in ["fuse", "common", "cut"] {
            let mut model = Model::new();
            let mut cuboid = |at: (f64, f64, f64), size: (f64, f64, f64)| {
                let frame = Frame::WORLD.with_origin(Point::new(at.0, at.1, at.2));
                make_box(&mut model, frame, size, T).unwrap().shape
            };
            let block = cuboid((0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
            let slot = cuboid((0.5, -0.5, 0.5), (w, 2.0, 1.0));
            let loose: Vec<Shape> = explore_unique(&model, &block, ShapeType::Edge)
                .unwrap()
                .into_iter()
                .filter(|edge| {
                    explore_unique(&model, edge, ShapeType::Vertex)
                        .unwrap()
                        .iter()
                        .all(|v| {
                            let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                            (p.z - 1.0).abs() < 1e-3 && p.y.abs() < 1e-3
                        })
                })
                .collect();
            assert_eq!(loose.len(), 1);
            model
                .widen(&loose[0], Tolerance::new_in(1e-4, T).unwrap())
                .unwrap();
            let (a, b) = if swap {
                (&slot, &block)
            } else {
                (&block, &slot)
            };
            let (built, work) = ogeom_bool::work::counted(|| match op {
                "fuse" => fuse(&mut model, a, b, T),
                "common" => common(&mut model, a, b, T),
                _ => cut(&mut model, a, b, T),
            });
            let built = built.unwrap().shape;
            let want = match (op, swap) {
                ("fuse", _) => 1.0 + 1.5 * w,
                ("common", _) => 0.5 * w,
                (_, false) => 1.0 - 0.5 * w,
                (_, true) => 1.5 * w,
            };
            let got = volume_properties(&model, &built, Deflection::default(), T)
                .unwrap()
                .mass;
            assert!(
                ogeom::algo::check(&model, &built, T).unwrap().is_valid(),
                "{op} swapped {swap}"
            );
            assert!(
                (got - want).abs() < 1e-12,
                "{op} swapped {swap}: {got} against {want}"
            );
            assert!(work.pairs_shared > 0, "{op} swapped {swap} runs again");
            assert_eq!(
                work.face_pairs - work.pairs_shared,
                8,
                "{op} swapped {swap} finds each meeting pair once"
            );
        }
    }
}

/// A ball of radius 0.1 um at the origin in common with one of radius
/// 100 mm beside it, then the same small ball taken with a second like it
/// 2 um off as one solid, in common with the same large ball: each common
/// read as its volume's bits and face count or its refusal, the second
/// with the pairs of faces its runs took from an earlier one.
fn small_ball_twice(model: &mut Model) -> (String, String, usize) {
    let (r, big) = (1e-4, 100.0);
    let small = make_sphere(model, Frame::WORLD, r, T).unwrap().shape;
    let off = Frame::new(
        Point::new(-20.0 * r, 0.0, 0.0),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let lump = make_sphere(model, off, r, T).unwrap().shape;
    let lumped = make_compound(model, &[small.clone(), lump]).unwrap().shape;
    // The large sphere crosses the small one's circle at x = r / 2.
    let x = 3.0 * r * r / (4.0 * big * big);
    let d = r / 2.0 - big * x / (1.0 + (1.0 - x).sqrt());
    let at = Frame::new(Point::new(big + d, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap();
    let large = make_sphere(model, at, big, T).unwrap().shape;
    let first = common(model, &small, &large, T);
    let first = first.map_or_else(
        |e| e.to_string(),
        |b| format!("{:?}", read(model, &b.shape)),
    );
    let (second, work) = ogeom_bool::work::counted(|| common(model, &lumped, &large, T));
    let second = second.map_or_else(
        |e| e.to_string(),
        |b| format!("{:?}", read(model, &b.shape)),
    );
    (first, second, work.pairs_shared)
}

/// The same two faces in two booleans whose solids differ in size: the
/// width a fitted section is held to follows the smaller solid's size
/// below 10 um, so the second common, whose small solid is some six times
/// as wide, takes nothing the first found and ends inside one sharing as
/// it ends alone.
#[test]
fn a_pair_of_faces_in_solids_of_another_size_is_found_afresh() {
    let alone = small_ball_twice(&mut Model::new());
    let shared = sharing_sections(|| small_ball_twice(&mut Model::new()));
    assert_eq!(shared, alone);
}

/// A plate `n` by `n` by 2 with `n` by `n` bores of radius 0.3 at unit
/// pitch, its corner at `at`.
fn plate(model: &mut Model, n: u32, at: (f64, f64, f64)) -> Shape {
    let l = f64::from(n);
    let frame = Frame::WORLD.with_origin(Point::new(at.0, at.1, at.2));
    let block = make_box(model, frame, (l, l, 2.0), T).unwrap().shape;
    let mut bores = Vec::new();
    for i in 0..n {
        for j in 0..n {
            let centre = Point::new(
                at.0 + f64::from(i) + 0.5,
                at.1 + f64::from(j) + 0.5,
                at.2 - 1.0,
            );
            let axis = Frame::new(centre, Direction::Z, Direction::X, T).unwrap();
            bores.push(make_cylinder(model, axis, 0.3, 4.0, T).unwrap().shape);
        }
    }
    let bores = make_compound(model, &bores).unwrap().shape;
    cut(model, &block, &bores, T).unwrap().shape
}

/// Two plates of `n` by `n` bores, the second a half pitch across and 1
/// up, fused, the first with one top edge stating 1e-4 and the second
/// taken with a slot 1e-4 wide as one solid, so that the fuse takes more
/// than one run: whether the result is valid with its closed-form
/// volume, and the work counted.
fn plates_fused_in_runs(n: u32) -> (bool, ogeom_bool::work::Work) {
    let mut model = Model::new();
    let first = plate(&mut model, n, (0.0, 0.0, 0.0));
    let second = plate(&mut model, n, (0.5, 0.5, 1.0));
    let loose: Vec<Shape> = explore_unique(&model, &first, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|edge| {
            let ends = explore_unique(&model, edge, ShapeType::Vertex).unwrap();
            ends.len() == 2
                && ends.iter().all(|v| {
                    let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                    (p.z - 2.0).abs() < 1e-9 && p.y.abs() < 1e-9
                })
        })
        .collect();
    assert_eq!(loose.len(), 1);
    model
        .widen(&loose[0], Tolerance::new_in(1e-4, T).unwrap())
        .unwrap();
    let corner = Point::new(f64::from(n / 2) + 0.05, -0.5, 1.0);
    let slot = make_box(
        &mut model,
        Frame::WORLD.with_origin(corner),
        (1e-4, 0.9, 2.0),
        T,
    )
    .unwrap()
    .shape;
    let tool = make_compound(&mut model, &[second, slot]).unwrap().shape;
    let (built, work) = ogeom_bool::work::counted(|| fuse(&mut model, &first, &tool, T));
    let built = built.unwrap().shape;
    let valid = ogeom::algo::check(&model, &built, T).unwrap().is_valid();
    // Each plate is 2 (n^2 - n^2 pi r^2). They overlap 1 deep over the
    // square from 0.5 to n, less the bores of both: the first plate's bores
    // on its near rows and the second's on its far rows are halved by the
    // square's sides, so each plate's bores take (n - 0.5)^2 pi r^2 of it,
    // and no two bores meet (their centres are 0.71 apart). The slot adds
    // its own 1.8e-4 less the 0.4 by 1 of it inside the first plate; it
    // stops short of the second plate and of every bore.
    let (l, r2) = (f64::from(n), 0.09 * core::f64::consts::PI);
    let want = 4.0 * l * l * (1.0 - r2) - (l - 0.5).powi(2) * (1.0 - 2.0 * r2) + 1.4e-4;
    let got = volume_properties(&model, &built, Deflection::default(), T)
        .unwrap()
        .mass;
    assert!(
        (got - want).abs() < 1e-9 * want,
        "{n}: {got} against {want}"
    );
    (valid, work)
}

/// The runs of one boolean keep what each pair of faces found under a
/// question that names each face by an id, and hold each face's written
/// form once. Over plates with more and more bores the pairs grow, and
/// with them the bytes held by questions, a few hundred a pair kept
/// whatever the size of the faces in it, while no more faces are written
/// than were gathered.
#[test]
fn questions_name_faces_and_grow_with_the_pairs_not_with_the_faces() {
    let mut pairs = Vec::new();
    for n in [2, 3, 4] {
        let (valid, work) = plates_fused_in_runs(n);
        assert!(valid, "{n} by {n} bores: the fuse is valid");
        let kept = work.face_pairs - work.pairs_shared;
        assert!(work.pairs_shared > 0 && work.question_bytes > 0, "{work:?}");
        assert!(work.question_bytes <= 256 * kept, "{work:?}");
        assert!(work.faces_written <= work.faces_gathered, "{work:?}");
        pairs.push(work.face_pairs);
    }
    assert!(pairs.is_sorted() && pairs[0] < pairs[2], "{pairs:?}");
}
