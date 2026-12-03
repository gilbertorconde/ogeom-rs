//! A face split along a curve that crosses onto it from a sibling face of
//! the same surface, measured against the closed-form sectors of a drum's
//! wall.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{
    SheetMethod, SheetPlacement, SurfaceSheet, check, face_normal, make_box, make_cylinder,
    surface_properties,
};
use ogeom::boolean::cut;
use ogeom::core::Tolerances;
use ogeom::geom::{Curve2d as _, Line2d, PlanarCurve};
use ogeom::heal::{Projection, split_face};
use ogeom::math::{Direction, Frame, Point, Point2, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn faces(model: &Model, shape: &Shape) -> Vec<Shape> {
    explore_unique(model, shape, ShapeType::Face).unwrap()
}

fn area(model: &Model, face: &Shape) -> f64 {
    let fine = Deflection {
        chord: 1e-4,
        angular: 0.01,
        ..Deflection::default()
    };
    surface_properties(model, face, fine, T).unwrap().mass
}

#[test]
fn a_line_crossing_onto_the_lower_half_of_a_slab_cut_drum_splits_it() {
    // A drum of radius 10 and height 10 cut through by a slab 1 thick
    // across y = 0: its wall comes back as two halves of the one cylinder.
    // A sheet laid at the top of the +y half, +x round the drum toward -x,
    // carries the line from (-4, -5) to (20, 5): from the bottom rim at
    // 90 - 22.9 degrees up and round, across the slab near 180 degrees, to
    // the top rim at 90 + 114.6 degrees on the -y half.
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 10.0, 10.0, T)
        .unwrap()
        .shape;
    let slab = make_box(
        &mut model,
        Frame::new(Point::new(-15.0, -0.5, -1.0), Direction::Z, Direction::X, T).unwrap(),
        (30.0, 1.0, 12.0),
        T,
    )
    .unwrap()
    .shape;
    let halves = cut(&mut model, &drum, &slab, T).unwrap().shape;
    let walls: Vec<Shape> = faces(&model, &halves)
        .into_iter()
        .filter(|f| {
            face_normal(&model, f, T)
                .is_ok_and(|(p, n)| n.z.abs() < 0.5 && (p.x.hypot(p.y) - 10.0).abs() < 1e-6)
        })
        .collect();
    assert_eq!(walls.len(), 2, "the wall in two halves");
    let lower = walls
        .iter()
        .find(|f| face_normal(&model, f, T).unwrap().0.y < 0.0)
        .unwrap()
        .clone();
    let upper = walls
        .iter()
        .find(|f| f.node() != lower.node())
        .unwrap()
        .clone();
    let sheet = SurfaceSheet::new(
        &model,
        &upper,
        &SheetPlacement {
            at: Point::new(0.0, 10.0, 5.0),
            x_direction: Direction::new(Vector::new(-1.0, 0.0, 0.0), T).unwrap(),
            method: SheetMethod::Geodesic,
        },
        30.0,
        T,
    )
    .unwrap();
    let (from, to) = (Point2::new(-4.0, -5.0), Point2::new(20.0, 5.0));
    let line: PlanarCurve = Line2d::segment(from, to, T).unwrap().into();
    let range = line.domain();
    let edge = sheet
        .chart_edge(&mut model, &line, range, 1e-6)
        .unwrap()
        .shape;

    // On the development, arc length round the wall from the sheet's origin
    // is s.x, and the height is s.y + 5. The lower half starts at
    // s0 = 10 (pi / 2 + asin(1 / 20)); above the line, between s0 and the
    // line's end at s.x = 20, lies a triangle of legs 20 - s0 along the top
    // rim and (20 - s0) 10 / 24 down the slab's edge.
    let s0 = 10.0 * (core::f64::consts::FRAC_PI_2 + (0.05_f64).asin());
    let triangle = (to.x - s0).powi(2) * (to.y - from.y) / (to.x - from.x) / 2.0;
    let whole = area(&model, &lower);
    let wall = 10.0 * 10.0 * (core::f64::consts::PI - 2.0 * (0.05_f64).asin());
    assert!((whole - wall).abs() <= 1e-6 * wall, "{whole} {wall}");

    for projection in [Projection::AlongNormals, Projection::OnFace] {
        let mut model = model.clone();
        let built = split_face(
            &mut model,
            &halves,
            &lower,
            core::slice::from_ref(&edge),
            projection,
            T,
        )
        .unwrap_or_else(|e| panic!("{projection:?}: {e}"));
        let pieces = built.history.trace(&lower).to_vec();
        assert_eq!(pieces.len(), 2, "{projection:?}: the half in two");
        let mut areas: Vec<f64> = pieces.iter().map(|p| area(&model, p)).collect();
        areas.sort_by(f64::total_cmp);
        eprintln!(
            "{projection:?}: {areas:?} against {triangle} and {}",
            wall - triangle
        );
        assert!(
            (areas[0] - triangle).abs() <= 1e-5 * triangle,
            "{projection:?}: {} {triangle}",
            areas[0]
        );
        assert!(
            (areas[1] - (wall - triangle)).abs() <= 1e-6 * wall,
            "{projection:?}: {} {}",
            areas[1],
            wall - triangle
        );
        let report = check(&model, &built.shape, T).unwrap();
        assert!(
            report.problems.is_empty(),
            "{projection:?}: {:?}",
            report.problems
        );
    }
}

/// A drum of radius 10 and height 20 whose side is two half faces (a
/// circle of two arcs, extruded), a geodesic sheet reaching `reach` laid
/// on the front half about (0, -10, 10), and 3 mm squares laid through
/// `chart_edges` with their corners at each of `corners` in the sheet,
/// each one compound. Returns the drum, its front half and the squares.
fn halved_drum_with_squares(
    model: &mut Model,
    reach: f64,
    corners: &[(f64, f64)],
) -> (Shape, Shape, Vec<Shape>) {
    halved_drum_with_squares_on(model, false, reach, corners)
}

/// The face of `shape` holding `p` inside it.
fn face_holding(model: &Model, shape: &Shape, p: Point) -> Shape {
    use ogeom::algo::{Containment, classify_on_face};
    faces(model, shape)
        .into_iter()
        .find(|f| {
            classify_on_face(model, f, p, Deflection::default(), T)
                .is_ok_and(|c| c == Containment::In)
        })
        .unwrap()
}

/// [`halved_drum_with_squares`], each half on a circle of its own where
/// `turned`: the back half's circle has its frame's x axis along -X, so
/// each arc spans 0 to pi on its own circle and the two halves stand on
/// two cylinders, one surface, whose charts are half a turn apart.
fn halved_drum_with_squares_on(
    model: &mut Model,
    turned: bool,
    reach: f64,
    corners: &[(f64, f64)],
) -> (Shape, Shape, Vec<Shape>) {
    use ogeom::algo::{
        Containment, classify_on_face, faces_from_planar_wires, make_edge, make_prism,
        make_wire_welded,
    };
    use ogeom::geom::{CircleCurve, Curve};
    use ogeom::math::{Circle, Plane};
    let half = core::f64::consts::PI;
    let back = if turned {
        (
            Frame::new(Point::ORIGIN, Direction::Z, -Direction::X, T).unwrap(),
            (0.0, half),
        )
    } else {
        (Frame::WORLD, (half, 2.0 * half))
    };
    let arcs: Vec<Shape> = [(Frame::WORLD, (0.0, half)), back]
        .into_iter()
        .map(|(frame, range)| {
            let circle = Circle::new(frame, 10.0, T).unwrap();
            make_edge(model, Curve::Circle(CircleCurve::new(circle)), range, T)
                .unwrap()
                .shape
        })
        .collect();
    let rim = make_wire_welded(model, &arcs, 1e-6, T).unwrap().shape;
    let floor = faces_from_planar_wires(model, Plane::new(Frame::WORLD), &[rim], T)
        .unwrap()
        .faces
        .remove(0);
    let drum = make_prism(model, &floor, Vector::new(0.0, 0.0, 20.0), T)
        .unwrap()
        .shape;
    let front = faces(model, &drum)
        .into_iter()
        .find(|f| {
            classify_on_face(
                model,
                f,
                Point::new(0.0, -10.0, 10.0),
                Deflection::default(),
                T,
            )
            .is_ok_and(|c| c == Containment::In)
        })
        .unwrap();
    let placement = SheetPlacement {
        at: Point::new(0.0, -10.0, 10.0),
        x_direction: Direction::X,
        method: SheetMethod::Geodesic,
    };
    let sheet = SurfaceSheet::new(model, &front, &placement, reach, T).unwrap();
    let squares = corners
        .iter()
        .map(|&(u, v)| {
            let c = [
                Point2::new(u, v),
                Point2::new(u + 3.0, v),
                Point2::new(u + 3.0, v + 3.0),
                Point2::new(u, v + 3.0),
            ];
            let mut edges = Vec::new();
            for k in 0..4 {
                let side = Line2d::segment(c[k], c[(k + 1) % 4], T).unwrap();
                edges.extend(
                    sheet
                        .chart_edges(model, &PlanarCurve::Line(side), (0.0, 3.0), 1e-4)
                        .unwrap(),
                );
            }
            model.add_compound(&edges).unwrap()
        })
        .collect();
    (drum, front, squares)
}

/// Each piece's area and the squares it lies inside, sorted by area.
fn pieces_of(model: &Model, split: &ogeom::heal::Split) -> Vec<(f64, Vec<usize>)> {
    let mut out: Vec<(f64, Vec<usize>)> = split
        .pieces
        .iter()
        .map(|p| (area(model, &p.piece), p.inside_of.clone()))
        .collect();
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

/// Two squares laid on the front half and two laid round the drum on the
/// back half: with `skip_misses` the back two are listed missed, and the
/// pieces are the split along the front two alone, the same areas (each
/// square's is 9, its sides being geodesics of the sheet) and the same
/// squares inside each.
#[test]
fn squares_laid_past_a_half_drum_are_missed_and_change_no_piece() {
    use ogeom::heal::{SplitOptions, split_face_with};
    let mut model = Model::new();
    let (drum, front, squares) = halved_drum_with_squares(
        &mut model,
        25.0,
        &[(-8.0, -6.0), (-6.0, 2.0), (17.0, -6.0), (-21.0, 2.0)],
    );
    let options = SplitOptions { skip_misses: true };
    let mut all = model.clone();
    let with = split_face_with(
        &mut all,
        &drum,
        &front,
        &squares,
        Projection::OnFace,
        options,
        T,
    )
    .unwrap();
    let mut two = model.clone();
    let without = split_face_with(
        &mut two,
        &drum,
        &front,
        &squares[..2],
        Projection::OnFace,
        options,
        T,
    )
    .unwrap();
    assert_eq!(with.missed, vec![2, 3]);
    assert!(without.missed.is_empty());
    let (a, b) = (pieces_of(&all, &with), pieces_of(&two, &without));
    eprintln!("with the misses {a:?}\nwithout {b:?}");
    assert_eq!(a.len(), 3);
    assert_eq!(a.len(), b.len());
    for ((x, i), (y, j)) in a.iter().zip(&b) {
        assert!((x - y).abs() < 1e-9 * y.max(1.0), "{x} against {y}");
        assert_eq!(i, j);
    }
    assert!(
        (a[0].0 - 9.0).abs() < 1e-3 && (a[1].0 - 9.0).abs() < 1e-3,
        "{a:?}"
    );
    let wall = 0.5 * core::f64::consts::TAU * 10.0 * 20.0;
    assert!((a[2].0 - (wall - 18.0)).abs() < 1e-3, "{a:?}");
    assert!(check(&all, &with.built.shape, T).unwrap().is_valid());
}

/// A square laid a whole turn round the drum (its corner 20 pi further
/// along the sheet) lands where the square laid without the turn does: the
/// early out for curves clear of the face in the chart takes every
/// period's copy of the face into account, so the square is not missed,
/// and the pieces are those of the square laid without the turn.
#[test]
fn a_square_laid_a_whole_turn_round_a_half_drum_still_cuts() {
    use ogeom::heal::{SplitOptions, split_face_with};
    let turn = core::f64::consts::TAU * 10.0;
    let options = SplitOptions { skip_misses: true };
    let split = |corner: (f64, f64)| {
        let mut model = Model::new();
        let (drum, front, squares) =
            halved_drum_with_squares(&mut model, 80.0, &[(-8.0, -6.0), corner]);
        let s = split_face_with(
            &mut model,
            &drum,
            &front,
            &squares,
            Projection::OnFace,
            options,
            T,
        )
        .unwrap();
        let mut pieces = pieces_of(&model, &s);
        pieces.sort_by(|a, b| a.1.cmp(&b.1));
        (s.missed.clone(), pieces)
    };
    let (missed, turned) = split((-6.0 + turn, 2.0));
    let (_, plain) = split((-6.0, 2.0));
    eprintln!("turned {turned:?}\nplain {plain:?}");
    assert!(missed.is_empty(), "{missed:?}");
    assert_eq!(turned.len(), plain.len());
    for ((x, i), (y, j)) in turned.iter().zip(&plain) {
        assert!((x - y).abs() < 1e-6 * y.max(1.0), "{x} against {y}");
        assert_eq!(i, j);
    }
}

/// Skipping the squares laid past the face costs little: the split with
/// the two missing squares takes under 1.25 times the split along the two
/// landing squares alone (medians of 15 runs taking turns, each on this
/// thread's processor clock), with the same three pieces.
#[test]
#[ignore = "heavy: a timing comparison over thirty splits"]
fn skipping_squares_laid_past_a_half_drum_costs_little() {
    use ogeom::heal::{SplitOptions, split_face_with};
    let mut model = Model::new();
    let (drum, front, squares) = halved_drum_with_squares(
        &mut model,
        25.0,
        &[(-8.0, -6.0), (-6.0, 2.0), (17.0, -6.0), (-21.0, 2.0)],
    );
    let time = |curves: &[Shape]| {
        let mut copy = model.clone();
        let (split, took) = crate::cpu_time::cpu_time(|| {
            split_face_with(
                &mut copy,
                &drum,
                &front,
                curves,
                Projection::OnFace,
                SplitOptions { skip_misses: true },
                T,
            )
            .unwrap()
        });
        let took = took.as_secs_f64();
        assert_eq!(split.pieces.len(), 3, "{:?}", split.missed);
        took
    };
    let (mut landing, mut all): (Vec<f64>, Vec<f64>) = (0..15)
        .map(|_| (time(&squares[..2]), time(&squares)))
        .unzip();
    landing.sort_by(f64::total_cmp);
    all.sort_by(f64::total_cmp);
    let (landing, all) = (landing[7], all[7]);
    eprintln!(
        "medians: {:.2} ms with the misses, {:.2} ms landing alone, ratio {:.3}",
        all * 1e3,
        landing * 1e3,
        all / landing
    );
    assert!(
        all < 1.25 * landing,
        "{:.1} ms with the misses, {:.1} ms without",
        all * 1e3,
        landing * 1e3
    );
}

/// The squares of the two halves, the back half's on a cylinder whose
/// chart is turned half a turn from the front half's, where the sheet and
/// its squares' traces are: splitting the back half, the two squares laid
/// on the front are listed missed, and the pieces are the split along the
/// two landing squares alone, each square's area 9 and the rest of the
/// half wall.
#[test]
fn squares_laid_past_a_half_drum_on_a_turned_twin_cylinder_are_missed_and_change_no_piece() {
    use ogeom::geom::{Surface as _, SurfaceGeometry};
    use ogeom::heal::{SplitOptions, split_face_with};
    use ogeom::topo::NodeData;
    let mut model = Model::new();
    let (drum, _, squares) = halved_drum_with_squares_on(
        &mut model,
        true,
        25.0,
        &[(17.0, -6.0), (-21.0, 2.0), (-8.0, -6.0), (-6.0, 2.0)],
    );
    let front = face_holding(&model, &drum, Point::new(0.0, -10.0, 10.0));
    let back = face_holding(&model, &drum, Point::new(0.0, 10.0, 10.0));
    let surface = |f: &Shape| -> SurfaceGeometry {
        let Some(NodeData::Face(data)) = model.node(f).map(|n| n.data()) else {
            unreachable!()
        };
        model.geometry().surface(data.surface).unwrap().clone()
    };
    let (a, b) = (surface(&front), surface(&back));
    assert!(
        a.point_at(0.0, 5.0, T)
            .unwrap()
            .distance(b.point_at(0.0, 5.0, T).unwrap())
            > 1.0,
        "the charts are turned apart"
    );
    let options = SplitOptions { skip_misses: true };
    let mut all = model.clone();
    let with = split_face_with(
        &mut all,
        &drum,
        &back,
        &squares,
        Projection::OnFace,
        options,
        T,
    )
    .unwrap();
    let mut two = model.clone();
    let without = split_face_with(
        &mut two,
        &drum,
        &back,
        &squares[..2],
        Projection::OnFace,
        options,
        T,
    )
    .unwrap();
    assert_eq!(with.missed, vec![2, 3]);
    assert!(without.missed.is_empty());
    let (x, y) = (pieces_of(&all, &with), pieces_of(&two, &without));
    eprintln!("with the misses {x:?}\nwithout {y:?}");
    assert_eq!(x.len(), 3);
    assert_eq!(x.len(), y.len());
    for ((p, i), (q, j)) in x.iter().zip(&y) {
        assert!((p - q).abs() < 1e-9 * q.max(1.0), "{p} against {q}");
        assert_eq!(i, j);
    }
    assert!(
        (x[0].0 - 9.0).abs() < 1e-3 && (x[1].0 - 9.0).abs() < 1e-3,
        "{x:?}"
    );
    let wall = 0.5 * core::f64::consts::TAU * 10.0 * 20.0;
    assert!((x[2].0 - (wall - 18.0)).abs() < 1e-3, "{x:?}");
    assert!(check(&all, &with.built.shape, T).unwrap().is_valid());
}

/// A square laid a whole turn round from one that lands on the back half,
/// whose cylinder is a turned twin of the sheet's, lands where that one
/// does: the trace carried into the back half's chart is held against
/// every period's copy of the face, so it is not missed, and the pieces
/// are those of the square laid without the turn.
#[test]
fn a_square_laid_a_whole_turn_round_onto_a_turned_twin_cylinder_still_cuts() {
    use ogeom::heal::{SplitOptions, split_face_with};
    let turn = core::f64::consts::TAU * 10.0;
    let split = |corner: (f64, f64)| {
        let mut model = Model::new();
        let (drum, _, squares) =
            halved_drum_with_squares_on(&mut model, true, 80.0, &[(17.0, -6.0), corner]);
        let back = face_holding(&model, &drum, Point::new(0.0, 10.0, 10.0));
        let s = split_face_with(
            &mut model,
            &drum,
            &back,
            &squares,
            Projection::OnFace,
            SplitOptions { skip_misses: true },
            T,
        )
        .unwrap();
        let mut pieces = pieces_of(&model, &s);
        pieces.sort_by(|a, b| a.1.cmp(&b.1));
        (s.missed.clone(), pieces)
    };
    let (missed, turned) = split((-21.0 + turn, 2.0));
    let (_, plain) = split((-21.0, 2.0));
    eprintln!("turned {turned:?}\nplain {plain:?}");
    assert!(missed.is_empty(), "{missed:?}");
    assert_eq!(turned.len(), 3);
    assert_eq!(turned.len(), plain.len());
    for ((x, i), (y, j)) in turned.iter().zip(&plain) {
        assert!((x - y).abs() < 1e-6 * y.max(1.0), "{x} against {y}");
        assert_eq!(i, j);
    }
}

/// Skipping the squares laid past the back half costs little where the
/// back half's cylinder is a turned twin of the sheet's: under 1.25 times
/// the split along the landing squares alone, medians of 15 runs taking
/// turns, on this thread's processor clock.
#[test]
#[ignore = "heavy: a timing comparison over thirty splits"]
fn skipping_squares_laid_past_a_half_drum_on_a_turned_twin_cylinder_costs_little() {
    use crate::cpu_time::cpu_time;
    use ogeom::heal::{SplitOptions, split_face_with};
    let mut model = Model::new();
    let (drum, _, squares) = halved_drum_with_squares_on(
        &mut model,
        true,
        25.0,
        &[(17.0, -6.0), (-21.0, 2.0), (-8.0, -6.0), (-6.0, 2.0)],
    );
    let back = face_holding(&model, &drum, Point::new(0.0, 10.0, 10.0));
    let time = |curves: &[Shape]| {
        let mut copy = model.clone();
        let (split, took) = cpu_time(|| {
            split_face_with(
                &mut copy,
                &drum,
                &back,
                curves,
                Projection::OnFace,
                SplitOptions { skip_misses: true },
                T,
            )
            .unwrap()
        });
        assert_eq!(split.pieces.len(), 3, "{:?}", split.missed);
        took.as_secs_f64()
    };
    let (mut landing, mut all): (Vec<f64>, Vec<f64>) = (0..15)
        .map(|_| (time(&squares[..2]), time(&squares)))
        .unzip();
    landing.sort_by(f64::total_cmp);
    all.sort_by(f64::total_cmp);
    let (landing, all) = (landing[7], all[7]);
    eprintln!(
        "medians: {:.2} ms with the misses, {:.2} ms landing alone, ratio {:.3}",
        all * 1e3,
        landing * 1e3,
        all / landing
    );
    assert!(
        all < 1.25 * landing,
        "{:.1} ms with the misses, {:.1} ms without",
        all * 1e3,
        landing * 1e3
    );
}
