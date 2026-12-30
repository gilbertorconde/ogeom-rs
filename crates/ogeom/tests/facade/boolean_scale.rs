//! A boolean's cost follows what the tool touches, not the size of the
//! solid it cuts: a solid of thousands of small faces takes a thin drill in
//! about the time its faces take to copy.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::cpu_time;
use cpu_time::cpu_time;
use std::time::Duration;

use ogeom::algo::{MeshSolidOptions, check, solid_from_mesh, volume_properties};
use ogeom::core::Tolerances;
use ogeom::math::{Direction, Frame, Point};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, ShapeType, Triangulation, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A closed slab over an `n` by `n` grid of unit cells: flat underneath and
/// on its four sides, and on top a flat disc of radius `flat` round the
/// middle, rising in a rippled bowl outside it, so every top triangle off
/// the disc is its own face.
fn rippled_slab(n: u32, height: f64, flat: f64) -> Triangulation {
    let centre = f64::from(n) / 2.0;
    let top_z = |x: f64, y: f64| {
        let d = (x - centre).hypot(y - centre);
        let rise = (d - flat).max(0.0);
        height + 0.05 * rise * rise * (1.0 + 0.3 * (1.7 * x).sin() * (1.3 * y).cos())
    };
    let mut mesh = Triangulation::new();
    let side = n + 1;
    for layer in 0..2 {
        for j in 0..side {
            for i in 0..side {
                let (x, y) = (f64::from(i), f64::from(j));
                let z = if layer == 0 { top_z(x, y) } else { 0.0 };
                mesh.positions.push(Point::new(x, y, z));
            }
        }
    }
    let top = |i: u32, j: u32| j * side + i;
    let bottom = |i: u32, j: u32| side * side + j * side + i;
    for j in 0..n {
        for i in 0..n {
            let (a, b, c, d) = (top(i, j), top(i + 1, j), top(i + 1, j + 1), top(i, j + 1));
            mesh.triangles.push([a, b, c]);
            mesh.triangles.push([a, c, d]);
            let (a, b, c, d) = (
                bottom(i, j),
                bottom(i + 1, j),
                bottom(i + 1, j + 1),
                bottom(i, j + 1),
            );
            mesh.triangles.push([a, c, b]);
            mesh.triangles.push([a, d, c]);
        }
    }
    // The rim, walked anticlockwise from above: each step's wall faces out.
    let mut rim: Vec<(u32, u32)> = Vec::new();
    rim.extend((0..n).map(|i| (i, 0)));
    rim.extend((0..n).map(|j| (n, j)));
    rim.extend((1..=n).rev().map(|i| (i, n)));
    rim.extend((1..=n).rev().map(|j| (0, j)));
    for k in 0..rim.len() {
        let (p, q) = (rim[k], rim[(k + 1) % rim.len()]);
        let (bp, bq, tq, tp) = (
            bottom(p.0, p.1),
            bottom(q.0, q.1),
            top(q.0, q.1),
            top(p.0, p.1),
        );
        mesh.triangles.push([bp, bq, tq]);
        mesh.triangles.push([bp, tq, tp]);
    }
    mesh
}

/// A converted mesh of a couple of thousand faces is drilled through its
/// flat middle in seconds, valid, and short by exactly the bore.
#[test]
fn a_thin_drill_through_a_many_faced_solid_is_quick() {
    let (n, height, flat, radius) = (32, 10.0, 6.0, 2.5);
    let mut model = Model::new();
    let out = solid_from_mesh(
        &mut model,
        &rippled_slab(n, height, flat),
        &MeshSolidOptions::default(),
        T,
    )
    .unwrap();
    assert!(out.closed, "{:?}", out.report);
    let faces = explore_unique(&model, &out.shape, ShapeType::Face)
        .unwrap()
        .len();
    assert!(faces > 1500, "{faces}");
    let before = volume_properties(&model, &out.shape, Deflection::default(), T)
        .unwrap()
        .mass;

    let middle = f64::from(n) / 2.0;
    let frame = Frame::new(
        Point::new(middle, middle, -500.0),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, frame, radius, 1000.0, T)
        .unwrap()
        .shape;
    // Processor time on this thread, the boolean's stages run on it.
    let (cut, took) = cpu_time(|| ogeom::boolean::cut(&mut model, &out.shape, &drill, T));
    let cut = cut.unwrap().shape;
    let diagnosis = check(&model, &cut, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let after = volume_properties(&model, &cut, Deflection::with_chord(1e-3).unwrap(), T)
        .unwrap()
        .mass;
    let bore = core::f64::consts::PI * radius * radius * height;
    assert!(
        ((before - after) - bore).abs() / bore < 1e-3,
        "removed {} against {bore}",
        before - after
    );
    assert!(
        took < Duration::from_secs(10),
        "{faces} faces took {took:?}"
    );
}

/// A converted mesh whose flat top is facets a few hundredths of a micron
/// out of one plane: the converter merges each near-coplanar group into one
/// planar face whose boundary stands off that plane by as much, and a drill
/// through the top crosses dozens of such faces. Each face's section with
/// the drill meets the face's boundary only as near as the boundary lies,
/// and neighbouring faces' sections end on their shared edge that far
/// apart. Both are within the edges' recorded radii, and the cut closes.
#[test]
fn a_drill_through_a_jittered_facet_top_closes() {
    let (n, size, height) = (24_u32, 20.0_f64, 10.0_f64);
    let at = |i: u32, j: u32| i * (n + 1) + j;
    let mut mesh = ogeom::topo::Triangulation::new();
    // The top grid, each vertex lifted by a deterministic jitter under the
    // converter's merge distance.
    for i in 0..=n {
        for j in 0..=n {
            let step = size / f64::from(n);
            let jitter = f64::from((i * 7 + j * 13) % 5) * 6e-6;
            mesh.positions.push(ogeom::math::Point::new(
                f64::from(i) * step,
                f64::from(j) * step,
                height + jitter,
            ));
        }
    }
    for i in 0..n {
        for j in 0..n {
            let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            mesh.triangles.push([a, b, c]);
            mesh.triangles.push([a, c, d]);
        }
    }
    // The bottom and the four walls, fanned from the grid's rim.
    let base = u32::try_from(mesh.positions.len()).unwrap();
    for (x, y) in [(0.0, 0.0), (size, 0.0), (size, size), (0.0, size)] {
        mesh.positions.push(ogeom::math::Point::new(x, y, 0.0));
    }
    let (b00, b10, b11, b01) = (base, base + 1, base + 2, base + 3);
    mesh.triangles.push([b00, b11, b10]);
    mesh.triangles.push([b00, b01, b11]);
    for k in 0..n {
        // y = 0 wall, x = size wall, y = size wall, x = 0 wall.
        mesh.triangles.push([at(k, 0), b00, at(k + 1, 0)]);
        mesh.triangles.push([at(n, k), b10, at(n, k + 1)]);
        mesh.triangles.push([at(k + 1, n), b11, at(k, n)]);
        mesh.triangles.push([at(0, k + 1), b01, at(0, k)]);
    }
    mesh.triangles.push([at(n, 0), b00, b10]);
    mesh.triangles.push([at(n, n), b10, b11]);
    mesh.triangles.push([at(0, n), b11, b01]);
    mesh.triangles.push([at(0, 0), b01, b00]);

    let mut model = ogeom::topo::Model::new();
    let options = ogeom::algo::MeshSolidOptions {
        recognize: false,
        ..Default::default()
    };
    let solid = ogeom::algo::solid_from_mesh(&mut model, &mesh, &options, T).unwrap();
    assert!(solid.closed, "{:?}", solid.report);
    let before = ogeom::algo::volume_properties(&model, &solid.shape, Deflection::default(), T)
        .unwrap()
        .mass;
    let frame = Frame::new(Point::new(10.3, 9.7, -1.0), Direction::Z, Direction::X, T).unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, frame, 2.5, 20.0, T)
        .unwrap()
        .shape;
    let cut = ogeom::boolean::cut(&mut model, &solid.shape, &drill, T)
        .unwrap()
        .shape;
    assert!(ogeom::algo::check(&model, &cut, T).unwrap().is_valid());
    let after =
        ogeom::algo::volume_properties(&model, &cut, Deflection::with_chord(1e-3).unwrap(), T)
            .unwrap()
            .mass;
    let hole = core::f64::consts::PI * 2.5 * 2.5 * height;
    assert!(
        ((before - after) - hole).abs() < hole * 1e-3,
        "{before} less {after} against {hole}"
    );
}

/// A slot cut across a plate's top between rows of holes splits the top in
/// two: each piece keeps exactly the holes standing in it, every hole's wall
/// is untouched, and the volume falls by exactly the slot.
#[test]
fn a_slot_between_rows_of_holes_splits_the_face_and_keeps_every_hole() {
    let (rows, pitch, radius, height) = (6_u32, 6.0, 1.0, 5.0);
    let size = 8.0 + pitch * f64::from(rows);
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (size, size, height), T)
        .unwrap()
        .shape;
    let mut pins = Vec::new();
    for i in 0..rows {
        for j in 0..rows {
            let at = Point::new(8.0 + pitch * f64::from(i), 8.0 + pitch * f64::from(j), -1.0);
            let frame = Frame::new(at, Direction::Z, Direction::X, T).unwrap();
            pins.push(
                ogeom::algo::make_cylinder(&mut model, frame, radius, height + 2.0, T)
                    .unwrap()
                    .shape,
            );
        }
    }
    let pins = model.add_compound(&pins).unwrap();
    let plate = ogeom::boolean::cut(&mut model, &block, &pins, T)
        .unwrap()
        .shape;
    // Across the whole plate, between the first two rows, from the top
    // down to half the plate's height.
    let (slot_y, slot_w, slot_d) = (10.5, 2.0, 2.5);
    let frame = Frame::new(
        Point::new(-1.0, slot_y, height - slot_d),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let slot = ogeom::algo::make_box(&mut model, frame, (size + 2.0, slot_w, slot_d + 1.0), T)
        .unwrap()
        .shape;
    let cut = ogeom::boolean::cut(&mut model, &plate, &slot, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &cut, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    // The plate's six faces and its walls, the top in two, and the slot's
    // floor and two sides.
    let faces = explore_unique(&model, &cut, ShapeType::Face).unwrap().len();
    assert_eq!(faces, 6 + 36 + 1 + 3);
    let volume = volume_properties(&model, &cut, Deflection::with_chord(1e-3).unwrap(), T)
        .unwrap()
        .mass;
    let holes = f64::from(rows * rows) * core::f64::consts::PI * radius * radius * height;
    let expected = size * size * height - holes - size * slot_w * slot_d;
    assert!(
        (volume - expected).abs() < expected * 1e-6,
        "{volume} against {expected}"
    );
}

/// A plate `side` across and a unit thick, and a compound of `n` by `n`
/// boxes 1 by 1 by 3 standing through it on a pitch of 2.5.
fn plate_and_posts(model: &mut Model, n: u32) -> (ogeom::topo::Shape, ogeom::topo::Shape, f64) {
    let side = 2.5 * f64::from(n) + 1.0;
    let plate = ogeom::algo::make_box(model, Frame::WORLD, (side, side, 1.0), T)
        .unwrap()
        .shape;
    let mut posts = Vec::new();
    for i in 0..n {
        for j in 0..n {
            let at = Point::new(1.0 + 2.5 * f64::from(i), 1.0 + 2.5 * f64::from(j), -1.0);
            let frame = Frame::new(at, Direction::Z, Direction::X, T).unwrap();
            posts.push(
                ogeom::algo::make_box(model, frame, (1.0, 1.0, 3.0), T)
                    .unwrap()
                    .shape,
            );
        }
    }
    let posts = model.add_compound(&posts).unwrap();
    (plate, posts, side * side - f64::from(n * n))
}

/// The faces each run at the confusion as given keeps are noted, with
/// each kept piece's neighbours along its strands, for a wider run to
/// answer for. The neighbours are looked up through the strands, so the
/// lookups follow the pieces, not their square: a plate cut by a grid of
/// posts makes a few lookups per piece whether the grid is 4 by 4 or 8 by
/// 8, and four times the posts make no more than five times the lookups.
#[test]
fn the_kept_faces_are_noted_in_work_linear_in_the_pieces() {
    let mut lookups = Vec::new();
    for n in [4, 8] {
        let mut model = Model::new();
        let (plate, posts, want) = plate_and_posts(&mut model, n);
        let (made, work) =
            ogeom_bool::work::counted(|| ogeom::boolean::cut(&mut model, &plate, &posts, T));
        let made = made.unwrap();
        let got = volume_properties(&model, &made.shape, Deflection::default(), T)
            .unwrap()
            .mass;
        assert!((got - want).abs() < 1e-9, "{n} by {n}: {got} where {want}");
        assert!(work.strand_pairs > 0, "{n} by {n}: no kept face noted");
        assert!(
            work.strand_pairs <= 8 * work.pieces,
            "{n} by {n}: {} lookups for {} pieces",
            work.strand_pairs,
            work.pieces
        );
        lookups.push(work.strand_pairs);
    }
    assert!(
        lookups[1] <= 5 * lookups[0],
        "four times the posts, {lookups:?} lookups"
    );
}

/// A run that takes two features for one only within what they state may
/// still build edges on a marched section, each stating how far that
/// section's curve may sit from the true intersection. Those edges weld
/// nothing, so the run's result is taken and no second run is made: two
/// crossed cylinders, whose one section is marched, gather their six faces
/// once.
#[test]
fn a_marched_section_s_edges_do_not_send_the_boolean_round_again() {
    let mut model = Model::new();
    let upright = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 1.0, 4.0, T)
        .unwrap()
        .shape;
    let frame = Frame::new(Point::new(-2.0, 0.0, 2.0), Direction::X, Direction::Y, T).unwrap();
    let across = ogeom::algo::make_cylinder(&mut model, frame, 0.6, 4.0, T)
        .unwrap()
        .shape;
    let (made, work) =
        ogeom_bool::work::counted(|| ogeom::boolean::fuse(&mut model, &upright, &across, T));
    let made = made.unwrap();
    assert!(check(&model, &made.shape, T).unwrap().is_valid());
    assert!(
        work.widest_section > 2.0 * T.confusion(),
        "the section states {}",
        work.widest_section
    );
    assert_eq!(work.faces_gathered, 6, "{work:?}");
}
