//! Slabs thickened from pieces of a planar face and fused back on to the
//! solid, or sunk into it and cut away, are fused or cut by taking out the
//! faces they cover, without the general fuse, to the solid and history the
//! general fuse gives.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{History, copied, make_box, make_edge, make_polygon, make_wire, shape_bounds};
use ogeom::core::{Tolerance, Tolerances};
use ogeom::geom::{BSplineCurve, Curve, Curve3d as _};
use ogeom::heal::{Projection, SplitOptions, split_face_with};
use ogeom::math::{Direction, Frame, KnotVector, Point, Vector};
use ogeom::offset::make_thick_sheet;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

pub(crate) const T: Tolerances = Tolerances::millimetres();

/// A closed polygon of `n` corners round `(cx, cy)` at height 25, every
/// other corner pulled in to 0.6 of the radius where `wobble` is set.
fn blob(cx: f64, cy: f64, r: f64, n: u32, wobble: bool) -> Vec<Point> {
    (0..n)
        .map(|i| {
            let a = core::f64::consts::TAU * f64::from(i) / f64::from(n);
            let rr = if wobble && i % 2 == 1 { r * 0.6 } else { r };
            Point::new(cx + rr * a.cos(), cy + rr * a.sin(), 25.0)
        })
        .collect()
}

/// What is cut from the box before its top is split.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Under {
    /// Nothing.
    Nothing,
    /// A 4 by 4 pocket up from the box's floor under the first centre, to
    /// 0.5 below the top.
    Pocket,
    /// A bore of radius 1.5 through the box at `(26, 4)`, clear of the
    /// slabs, its hole in the top left out of the general fuse's
    /// arrangement.
    Bore,
}

/// A box with its top split along a concave 16-gon round each of
/// `centres`, the first holding a hexagon, and the pieces inside the
/// polygons (outside the hexagon) thickened by `thickness` from their
/// copies, lifted by `lift`: up out of the box where `thickness` is above
/// zero, down into it below. What `under` says is cut from the box first.
/// The box and the slabs.
fn slabs_on_a_box(
    model: &mut Model,
    centres: &[(f64, f64)],
    thickness: f64,
    lift: f64,
    under: Under,
) -> (Shape, Shape) {
    let mut solid = make_box(model, Frame::WORLD, (30.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    if under == Under::Bore {
        let at = Frame::new(Point::new(26.0, 4.0, -1.0), Direction::Z, Direction::X, T).unwrap();
        let bore = ogeom::algo::make_cylinder(model, at, 1.5, 12.0, T)
            .unwrap()
            .shape;
        solid = ogeom_bool::cut(model, &solid, &bore, T).unwrap().shape;
    }
    if under == Under::Pocket {
        let (cx, cy) = centres[0];
        let at = Frame::new(
            Point::new(cx - 2.0, cy - 2.0, 0.0),
            Direction::Z,
            Direction::X,
            T,
        )
        .unwrap();
        let hole = make_box(model, at, (4.0, 4.0, 9.5), T).unwrap().shape;
        solid = ogeom_bool::cut(model, &solid, &hole, T).unwrap().shape;
    }
    let top = explore_unique(model, &solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| shape_bounds(model, f, T).unwrap().low().unwrap().z > 9.9)
        .unwrap();
    let (mut wires, mut groups) = (Vec::new(), Vec::new());
    for (k, &(cx, cy)) in centres.iter().enumerate() {
        let outer = wires.len();
        wires.push(
            make_polygon(model, &blob(cx, cy, 2.5, 16, true), true, T)
                .unwrap()
                .shape,
        );
        let hole = (k == 0).then(|| {
            wires.push(
                make_polygon(model, &blob(cx, cy, 0.8, 6, false), true, T)
                    .unwrap()
                    .shape,
            );
            wires.len() - 1
        });
        groups.push((outer, hole));
    }
    let down = Direction::new(Vector::new(0.0, 0.0, -1.0), T).unwrap();
    let split = split_face_with(
        model,
        &solid,
        &top,
        &wires,
        Projection::Along(down),
        SplitOptions { skip_misses: true },
        T,
    )
    .unwrap();
    let mut slabs = Vec::new();
    for piece in &split.pieces {
        let covered = groups.iter().any(|(o, h)| {
            piece.inside_of.contains(o) && !h.is_some_and(|h| piece.inside_of.contains(&h))
        });
        if covered {
            let mut sheet = copied(model, &piece.piece).unwrap().shape;
            if lift != 0.0 {
                sheet = ogeom::algo::transformed(
                    model,
                    &sheet,
                    ogeom::math::Transform::translation(Vector::new(0.0, 0.0, lift)),
                )
                .unwrap()
                .shape;
            }
            slabs.push(
                make_thick_sheet(model, &sheet, thickness, false, T)
                    .unwrap()
                    .shape,
            );
        }
    }
    let tool = model.add_compound(&slabs).unwrap();
    (split.built.shape, tool)
}

/// A box with its top split along an "o", its outline one closed edge, a
/// clamped cubic whose first and last control points are one, round a
/// hexagon; and along two concave 16-gons on a diagonal whose boxes
/// overlap at a corner no edge of either reaches, the pieces standing 1.6
/// apart. The pieces inside (the o outside its hexagon) are thickened by
/// `thickness` from their copies, out of the box where it is above zero
/// and into it below, the second 16-gon's corners first widened to
/// `widened` where it is above zero. The box and the slabs.
fn letters_on_a_box(model: &mut Model, thickness: f64, widened: f64) -> (Shape, Shape) {
    let solid = make_box(model, Frame::WORLD, (30.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let top = explore_unique(model, &solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| shape_bounds(model, f, T).unwrap().low().unwrap().z > 9.9)
        .unwrap();
    let mut ring: Vec<Point> = (0..16)
        .map(|i| {
            let a = core::f64::consts::TAU * f64::from(i) / 16.0;
            Point::new(
                2.6f64.mul_add(a.cos(), 6.0),
                2.6f64.mul_add(a.sin(), 10.0),
                25.0,
            )
        })
        .collect();
    ring.push(ring[0]);
    let knots = KnotVector::clamped_uniform(3, ring.len()).unwrap();
    let spline = BSplineCurve::new(knots, ring, T).unwrap();
    let range = spline.domain();
    let edge = make_edge(model, Curve::BSpline(spline), range, T)
        .unwrap()
        .shape;
    let mut wires = vec![make_wire(model, &[edge], T).unwrap().shape];
    for (cx, cy, r, n, wobble) in [
        (6.0, 10.0, 0.8, 6, false),
        (16.0, 7.0, 2.5, 16, true),
        (20.7, 11.7, 2.5, 16, true),
    ] {
        wires.push(
            make_polygon(model, &blob(cx, cy, r, n, wobble), true, T)
                .unwrap()
                .shape,
        );
    }
    let down = Direction::new(Vector::new(0.0, 0.0, -1.0), T).unwrap();
    let split = split_face_with(
        model,
        &solid,
        &top,
        &wires,
        Projection::Along(down),
        SplitOptions { skip_misses: true },
        T,
    )
    .unwrap();
    let mut slabs = Vec::new();
    for piece in &split.pieces {
        let inside = |k: usize| piece.inside_of.contains(&k);
        if !(inside(0) && !inside(1) || inside(2) || inside(3)) {
            continue;
        }
        if inside(3) && widened > 0.0 {
            for vertex in explore_unique(model, &piece.piece, ShapeType::Vertex).unwrap() {
                model
                    .widen(&vertex, Tolerance::new_in(widened, T).unwrap())
                    .unwrap();
            }
        }
        let sheet = copied(model, &piece.piece).unwrap().shape;
        slabs.push(
            make_thick_sheet(model, &sheet, thickness, false, T)
                .unwrap()
                .shape,
        );
    }
    assert_eq!(slabs.len(), 3);
    let tool = model.add_compound(&slabs).unwrap();
    (split.built.shape, tool)
}

/// What the history says of each face, edge and vertex of `roots`, in
/// their order: deleted, kept as it stands, copied to a new node, or the
/// number of its images.
fn records(model: &Model, history: &History, roots: [&Shape; 2]) -> Vec<String> {
    let mut out = Vec::new();
    for root in roots {
        for kind in [ShapeType::Face, ShapeType::Edge, ShapeType::Vertex] {
            for shape in explore_unique(model, root, kind).unwrap() {
                out.push(if history.is_deleted(&shape) {
                    "deleted".to_owned()
                } else if let Some(copy) = history.copy_of(&shape) {
                    if copy.is_same(&shape) {
                        "kept"
                    } else {
                        "copied"
                    }
                    .to_owned()
                } else {
                    format!("{} images", history.modified(&shape).len())
                });
            }
        }
    }
    out
}

/// A union's volume, whether it checks valid, and its history's records.
pub(crate) type Union = (f64, bool, Vec<String>);

/// The boolean the seated fuse makes, a union where `fuse` is set and a
/// cut otherwise, and the one the general fuse makes, with how many were
/// made without the general fuse.
pub(crate) fn seated_and_general(
    mut model: Model,
    a: &Shape,
    b: &Shape,
    fuse: bool,
) -> (Union, Union, ogeom_bool::work::Work) {
    let mut general = model.clone();
    let deflection = ogeom::mesh::Deflection::for_tolerances(T);
    let read = |model: &Model, built: &ogeom::algo::Built| {
        (
            ogeom::algo::volume_properties(model, &built.shape, deflection, T)
                .unwrap()
                .mass,
            ogeom::algo::check(model, &built.shape, T)
                .unwrap()
                .is_valid(),
            records(model, &built.history, [a, b]),
        )
    };
    let seated_op = if fuse {
        ogeom_bool::fuse_seated
    } else {
        ogeom_bool::cut_seated
    };
    let (seated, work) = ogeom_bool::work::counted(|| seated_op(&mut model, a, b, T));
    let unseated = ogeom_bool::work::unseated(|| seated_op(&mut general, a, b, T));
    (
        read(&model, &seated.unwrap()),
        read(&general, &unseated.unwrap()),
        work,
    )
}

/// The same solid and history both ways: equal volumes, both valid, and
/// every record the same.
pub(crate) fn assert_same(seated: &Union, general: &Union) {
    assert!(seated.1 && general.1);
    assert!(
        (seated.0 - general.0).abs() <= general.0 * 1e-12,
        "{} against {}",
        seated.0,
        general.0
    );
    assert_eq!(seated.2, general.2);
}

/// [`seated_and_general`] on a box whose top holds slabs as
/// [`slabs_on_a_box`] makes them, a union where `thickness` is above zero
/// and a cut below.
fn both_ways(
    centres: &[(f64, f64)],
    thickness: f64,
    lift: f64,
    under: Under,
) -> (Union, Union, ogeom_bool::work::Work) {
    let mut model = Model::new();
    let (a, b) = slabs_on_a_box(&mut model, centres, thickness, lift, under);
    seated_and_general(model, &a, &b, thickness > 0.0)
}

/// Two slabs on a box's top, one holding a hole down to the box, fuse
/// without the general fuse gathering a face, to the volume, validity and
/// history the general fuse gives.
#[test]
fn slabs_on_pieces_of_a_planar_face_fuse_as_the_general_fuse_does() {
    let (seated, general, work) = both_ways(&[(6.0, 10.0), (16.0, 10.0)], 1.0, 0.0, Under::Nothing);
    assert_eq!((work.seated_fills, work.faces_gathered), (1, 0));
    assert_same(&seated, &general);
}

/// A slab reaching the box's side, so the face it stands on shares a vertex
/// with a face off its plane, and a slab standing a hair above the face it
/// was copied from, so its bottom is no copy of a face, are both left to
/// the general fuse.
#[test]
fn slabs_touching_another_face_or_off_their_face_take_the_general_fuse() {
    let (_, _, work) = both_ways(&[(6.0, 18.5)], 1.0, 0.0, Under::Nothing);
    assert_eq!(work.seated_fills, 0);
    let (_, _, work) = both_ways(&[(6.0, 10.0)], 1.0, 1e-3, Under::Nothing);
    assert_eq!(work.seated_fills, 0);
}

/// Two slabs sunk into a box from pieces of its top, one holding a hole,
/// are cut without the general fuse gathering a face, to the volume,
/// validity and history the general cut gives.
#[test]
fn slabs_sunk_from_pieces_of_a_planar_face_cut_as_the_general_cut_does() {
    let (seated, general, work) =
        both_ways(&[(6.0, 10.0), (16.0, 10.0)], -1.0, 0.0, Under::Nothing);
    assert_eq!((work.seated_cuts, work.faces_gathered), (1, 0));
    assert_same(&seated, &general);
}

/// A slab sunk deeper than the ceiling of a pocket under it, a slab sunk
/// deeper than the box is tall, so it runs out through the floor, and a
/// slab reaching the box's side, so the face it is sunk from shares a
/// vertex with a face off its plane, are all left to the general cut.
#[test]
fn slabs_into_a_pocket_or_touching_another_face_take_the_general_cut() {
    let (_, _, work) = both_ways(&[(6.0, 10.0)], -1.0, 0.0, Under::Pocket);
    assert_eq!(work.seated_cuts, 0);
    let (_, _, work) = both_ways(&[(6.0, 10.0)], -12.0, 0.0, Under::Nothing);
    assert_eq!(work.seated_cuts, 0);
    let (_, _, work) = both_ways(&[(6.0, 18.5)], -1.0, 0.0, Under::Nothing);
    assert_eq!(work.seated_cuts, 0);
}

/// Slabs on an "o", its outline one closed edge, and on two pieces whose
/// boxes overlap, fuse standing on a box's top and cut sunk into it without
/// the general fuse gathering a face, to the volume, validity and history
/// the general boolean gives: the closed edge cut at its middle on the face
/// round the o, the o's wall and the o's far face; and with one piece's
/// corners widened past ten confusions, every face at them recorded as
/// modified.
#[test]
fn slabs_on_a_closed_outline_and_on_overlapping_boxes_fuse_and_cut_as_the_general_boolean_does() {
    for widened in [0.0, 1e-5] {
        for thickness in [1.0, -1.0] {
            let mut model = Model::new();
            let (a, b) = letters_on_a_box(&mut model, thickness, widened);
            let (seated, general, work) = seated_and_general(model, &a, &b, thickness > 0.0);
            assert_eq!(
                (work.seated_fills + work.seated_cuts, work.faces_gathered),
                (1, 0),
                "{widened} {thickness}"
            );
            assert_same(&seated, &general);
        }
    }
}

/// Two slabs on a box's top beside a bore through the box, whose hole in
/// the top the general fuse leaves out of its arrangement, fuse standing
/// on it and cut sunk into it without the general fuse gathering a face,
/// to the volume, validity and history the general boolean gives.
#[test]
fn slabs_beside_a_hole_left_out_fuse_and_cut_as_the_general_boolean_does() {
    let pair = [(6.0, 10.0), (16.0, 10.0)];
    let (seated, general, work) = both_ways(&pair, 1.0, 0.0, Under::Bore);
    assert_eq!((work.seated_fills, work.faces_gathered), (1, 0));
    assert_same(&seated, &general);
    let (seated, general, work) = both_ways(&pair, -1.0, 0.0, Under::Bore);
    assert_eq!((work.seated_cuts, work.faces_gathered), (1, 0));
    assert_same(&seated, &general);
}

/// A slab on a box's top whose outline's edges on the box are widened to
/// 1e-3, where the general fuse's sections end on them, fuses standing on
/// it and cuts sunk into it without the general fuse, to the volume,
/// validity and history the general boolean gives.
#[test]
fn slabs_at_loose_edges_fuse_and_cut_as_the_general_boolean_does() {
    for thickness in [1.0, -1.0] {
        let mut model = Model::new();
        let (a, b) = slabs_on_a_box(&mut model, &[(16.0, 10.0)], thickness, 0.0, Under::Nothing);
        for edge in explore_unique(&model, &a, ShapeType::Edge).unwrap() {
            let bounds = shape_bounds(&model, &edge, T).unwrap();
            let (low, high) = (bounds.low().unwrap(), bounds.high().unwrap());
            if low.z > 9.9 && low.x > 13.0 && high.x < 19.0 && low.y > 7.0 && high.y < 13.0 {
                model
                    .widen(&edge, Tolerance::new_in(1e-3, T).unwrap())
                    .unwrap();
            }
        }
        let (seated, general, work) = seated_and_general(model, &a, &b, thickness > 0.0);
        assert_eq!(work.seated_fills + work.seated_cuts, 1, "{thickness}");
        assert_same(&seated, &general);
    }
}
