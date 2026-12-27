//! Slabs thickened from pieces of a drum's or a cone's wall, the pieces
//! cut along curves wrapped onto it: their self-intersection check settles
//! every pair of faces by the hulls of the faces' pieces, measuring none,
//! and reports what measuring every pair reports, a crossing included.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::cpu_time::cpu_time;
use ogeom::algo::{SheetMethod, SheetPlacement, SurfaceSheet, copied, make_cone, make_cylinder};
use ogeom::geom::{Line2d, PlanarCurve, SurfaceGeometry};
use ogeom::heal::{Projection, SplitOptions, split_face_with};
use ogeom::math::{Axis, Direction, Frame, Point, Point2, Transform};
use ogeom::offset::make_thick_sheet;
use ogeom::topo::{Model, NodeData, Shape, ShapeType, explore_unique};
use ogeom_core::Tolerances;

const T: Tolerances = Tolerances::millimetres();

/// A closed polygon of 16 corners of radius `r` round `(cx, cy)` on the
/// sheet, every other corner pulled in to 0.6 of the radius, or a hexagon
/// where `hexagon` is set.
fn blob(cx: f64, cy: f64, r: f64, hexagon: bool) -> Vec<Point2> {
    let n = if hexagon { 6 } else { 16 };
    (0..n)
        .map(|i| {
            let a = core::f64::consts::TAU * f64::from(i) / f64::from(n);
            let rr = if !hexagon && i % 2 == 1 { r * 0.6 } else { r };
            Point2::new(cx + rr * a.cos(), cy + rr * a.sin())
        })
        .collect()
}

/// The pieces of a wall 40 tall about `z` (a drum of radius 20, or a cone
/// from radius 25 to 15) inside a 16-gon of radius 2.5 round each of
/// `centres`, the first holding a hexagon of radius 0.8, laid on a sheet
/// along the wall's parallels from `(0, -20, 20)`, its `x` round the wall
/// and its `y` up it; each copied off the solid.
fn pieces(model: &mut Model, cone: bool, centres: &[(f64, f64)]) -> Vec<Shape> {
    let solid = if cone {
        make_cone(model, Frame::WORLD, 25.0, 15.0, 40.0, T)
            .unwrap()
            .shape
    } else {
        make_cylinder(model, Frame::WORLD, 20.0, 40.0, T)
            .unwrap()
            .shape
    };
    let face = explore_unique(model, &solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let Some(NodeData::Face(d)) = model.node(f).map(|n| n.data()) else {
                return false;
            };
            matches!(
                model.geometry().surface(d.surface),
                Some(SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_))
            )
        })
        .unwrap();
    let sheet = SurfaceSheet::new(
        model,
        &face,
        &SheetPlacement {
            at: Point::new(0.0, -20.0, 20.0),
            x_direction: Direction::X,
            method: SheetMethod::Parallels,
        },
        30.0,
        T,
    )
    .unwrap();
    let ring = |model: &mut Model, corners: &[Point2]| {
        let mut edges = Vec::new();
        for (i, &from) in corners.iter().enumerate() {
            let to = corners[(i + 1) % corners.len()];
            let side = PlanarCurve::Line(Line2d::segment(from, to, T).unwrap());
            edges.extend(
                sheet
                    .chart_edges(model, &side, (0.0, from.distance(to)), 1e-4)
                    .unwrap(),
            );
        }
        model.add_compound(&edges).unwrap()
    };
    let (mut wires, mut groups) = (Vec::new(), Vec::new());
    for (k, &(cx, cy)) in centres.iter().enumerate() {
        let outer = wires.len();
        wires.push(ring(model, &blob(cx, cy, 2.5, false)));
        let hole = (k == 0).then(|| {
            wires.push(ring(model, &blob(cx, cy, 0.8, true)));
            wires.len() - 1
        });
        groups.push((outer, hole));
    }
    let split = split_face_with(
        model,
        &solid,
        &face,
        &wires,
        Projection::OnFace,
        SplitOptions { skip_misses: true },
        T,
    )
    .unwrap();
    split
        .pieces
        .iter()
        .filter(|piece| {
            groups.iter().any(|(o, h)| {
                piece.inside_of.contains(o) && !h.is_some_and(|h| piece.inside_of.contains(&h))
            })
        })
        .map(|piece| copied(model, &piece.piece).unwrap().shape)
        .collect()
}

/// The pairs of `shape`'s faces that share no edge or vertex and whose
/// boxes meet, as the check pairs them, each measured: those within the
/// confusion tolerance of touching.
fn measured_crossings(model: &Model, shape: &Shape) -> Vec<(Shape, Shape)> {
    let faces = explore_unique(model, shape, ShapeType::Face).unwrap();
    let below = |f: &Shape| -> Vec<_> {
        [ShapeType::Edge, ShapeType::Vertex]
            .iter()
            .flat_map(|&k| explore_unique(model, f, k).unwrap())
            .map(|s| s.node())
            .collect()
    };
    let boxes: Vec<_> = faces
        .iter()
        .map(|f| {
            ogeom::algo::shape_bounds(model, f, T)
                .unwrap()
                .expanded(T.confusion())
        })
        .collect();
    let mut asked = Vec::new();
    for i in 0..faces.len() {
        for j in i + 1..faces.len() {
            let (a, b) = (below(&faces[i]), below(&faces[j]));
            if boxes[i].intersects(&boxes[j]) && !a.iter().any(|n| b.contains(n)) {
                asked.push((i, j));
            }
        }
    }
    // Each pair measured on its own, side by side.
    let touching = ogeom_core::parallel::map_ordered(&asked, |_, &(i, j)| {
        ogeom::algo::distance_between_shapes(
            model,
            &faces[i],
            &faces[j],
            ogeom::intersect::ExtremaOptions::default(),
            T,
        )
        .unwrap()
        .distance
            <= T.confusion()
    });
    asked
        .iter()
        .zip(touching)
        .filter(|(_, touching)| *touching)
        .map(|(&(i, j), _)| (faces[i].clone(), faces[j].clone()))
        .collect()
}

fn nodes(pairs: &[(Shape, Shape)]) -> Vec<(ogeom::topo::TShapeId, ogeom::topo::TShapeId)> {
    let mut out: Vec<_> = pairs
        .iter()
        .map(|(a, b)| (a.node().min(b.node()), a.node().max(b.node())))
        .collect();
    out.sort_unstable();
    out
}

/// Wrapped slabs on a drum and a cone, standing out of the wall and sunk
/// into it: the hulls of the faces' pieces prove every pair of faces the
/// check asks about apart, so none is measured. Held by the box of the
/// whole wall, a curve drawn on it would leave every pair to be measured.
/// The boxes of the curves drawn on the wall, each its stretch of it,
/// settle most pairs before the check asks about them; some eighty to a
/// hundred are left in each case.
#[test]
fn wrapped_slabs_settle_every_self_check_pair_by_hulls() {
    for cone in [false, true] {
        for thickness in [1.0, -1.0] {
            let mut model = Model::new();
            let pieces = pieces(&mut model, cone, &[(-6.0, 0.0), (0.0, 3.0)]);
            assert_eq!(pieces.len(), 2);
            let (slabs, work) = ogeom_algo::crossing_work_counted(|| {
                pieces
                    .iter()
                    .map(|p| make_thick_sheet(&mut model, p, thickness, false, T))
                    .collect::<Result<Vec<_>, _>>()
            });
            slabs.unwrap();
            assert!(work.pairs > 80, "cone {cone}, {thickness}: {work:?}");
            assert_eq!(
                (work.cleared, work.measured),
                (work.pairs, 0),
                "cone {cone}, {thickness}"
            );
        }
    }
}

/// The check on a wrapped slab, and on two slabs whose pieces overlap on
/// the wall, reports exactly the pairs that measuring each pair it asks
/// about finds touching: none on one slab, and the crossing walls and
/// layers of the two.
#[test]
#[ignore = "heavy: measures every pair of faces the checks ask about, about 7 s"]
fn the_hull_settled_check_reports_what_measuring_every_pair_reports() {
    for cone in [false, true] {
        let mut model = Model::new();
        let piece = pieces(&mut model, cone, &[(0.0, 0.0)]).remove(0);
        let slab = make_thick_sheet(&mut model, &piece, 1.0, false, T)
            .unwrap()
            .shape;
        assert!(measured_crossings(&model, &slab).is_empty());
        assert!(
            ogeom::algo::check_self_intersection(&model, &slab, T)
                .unwrap()
                .is_empty()
        );
        // The same piece turned 0.15 about the axis, 3 round a drum of
        // radius 20, thickened too: the two slabs overlap.
        let turned = ogeom::algo::transformed(
            &mut model,
            &piece,
            Transform::rotation(Axis::new(Point::ORIGIN, Direction::Z), 0.15),
        )
        .unwrap()
        .shape;
        let other = make_thick_sheet(&mut model, &turned, 1.0, false, T)
            .unwrap()
            .shape;
        let both = model.add_compound(&[slab, other]).unwrap();
        let measured = measured_crossings(&model, &both);
        assert!(!measured.is_empty());
        let checked = ogeom::algo::check_self_intersection(&model, &both, T).unwrap();
        assert_eq!(nodes(&checked), nodes(&measured), "cone {cone}");
    }
}

/// Checking a wrapped slab for self-intersection, every pair of its faces
/// settled by hulls, takes less processor time than measuring three of the
/// pairs it asks about, as every pair was measured before.
#[test]
fn checking_a_wrapped_slab_costs_less_than_measuring_three_of_its_pairs() {
    let mut model = Model::new();
    let piece = pieces(&mut model, true, &[(0.0, 0.0)]).remove(0);
    let slab = make_thick_sheet(&mut model, &piece, 1.0, false, T)
        .unwrap()
        .shape;
    let walls: Vec<Shape> = explore_unique(&model, &slab, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let Some(NodeData::Face(d)) = model.node(f).map(|n| n.data()) else {
                return false;
            };
            matches!(
                model.geometry().surface(d.surface),
                Some(SurfaceGeometry::BSpline(_))
            )
        })
        .collect();
    // Walls two and three apart round the outline share no edge.
    let pairs = [(0, 2), (1, 3), (2, 4)];
    let mut best = (f64::INFINITY, f64::INFINITY);
    for _ in 0..3 {
        let (found, checked) = cpu_time(|| ogeom::algo::check_self_intersection(&model, &slab, T));
        assert!(found.unwrap().is_empty());
        let (_, measured) = cpu_time(|| {
            for &(i, j) in &pairs {
                ogeom::algo::distance_between_shapes(
                    &model,
                    &walls[i],
                    &walls[j],
                    ogeom::intersect::ExtremaOptions::default(),
                    T,
                )
                .unwrap();
            }
        });
        best = (
            best.0.min(checked.as_secs_f64()),
            best.1.min(measured.as_secs_f64()),
        );
    }
    assert!(
        best.0 * 1.5 < best.1,
        "the check took {:.4} s, three measurements {:.4} s",
        best.0,
        best.1
    );
}
