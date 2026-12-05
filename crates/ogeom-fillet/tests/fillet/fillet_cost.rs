//! What one fillet call costs on a solid with many faces away from it, and
//! that rounding many edges of a holed plate at once gives the closed-form
//! solid.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::cpu_time;
use cpu_time::cpu_time;

use ogeom_core::Tolerances;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};
use std::time::Duration;

const T: Tolerances = Tolerances::millimetres();
const PI: f64 = core::f64::consts::PI;

/// A `side` x `side` x 10 plate with an `n` x `n` grid of through holes of
/// radius 1.5 at `pitch`, the grid centred on the plate; the plain plate
/// for `n` = 0.
fn plate(model: &mut Model, side: f64, n: u32, pitch: f64) -> Shape {
    let first = (side - pitch * f64::from(n.max(1) - 1)) / 2.0;
    let mut centres = Vec::new();
    for i in 0..n {
        for j in 0..n {
            centres.push((first + pitch * f64::from(i), first + pitch * f64::from(j)));
        }
    }
    drilled(model, side, &centres)
}

/// A `side` x `side` x 10 plate with through holes of radius 1.5 at
/// `centres`.
fn drilled(model: &mut Model, side: f64, centres: &[(f64, f64)]) -> Shape {
    let plate = ogeom_algo::make_box(model, Frame::WORLD, (side, side, 10.0), T)
        .unwrap()
        .shape;
    if centres.is_empty() {
        return plate;
    }
    let mut drums = Vec::new();
    for &(x, y) in centres {
        let at = Frame::new(Point::new(x, y, -1.0), Direction::Z, Direction::X, T).unwrap();
        drums.push(
            ogeom_algo::make_cylinder(model, at, 1.5, 12.0, T)
                .unwrap()
                .shape,
        );
    }
    let grid = model.add_compound(&drums).unwrap();
    ogeom_bool::cut(model, &plate, &grid, T).unwrap().shape
}

/// The edges of the top face: its outer edges, or its hole rims.
fn top_edges(model: &Model, solid: &Shape, rims: bool) -> Vec<Shape> {
    use ogeom_geom::Curve3d as _;
    explore_unique(model, solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let data = model.node(e).unwrap().data().as_edge().unwrap();
            let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                return false;
            };
            let curve = model.geometry().curve(*curve).unwrap();
            let mid = curve.point_at(f64::midpoint(range.0, range.1), T).unwrap();
            let circle = matches!(curve, ogeom_geom::Curve::Circle(_));
            mid.z > 9.99 && circle == rims
        })
        .collect()
}

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom_algo::volume_properties(
        model,
        shape,
        ogeom_mesh::Deflection {
            chord: 1e-3,
            ..ogeom_mesh::Deflection::default()
        },
        T,
    )
    .unwrap()
    .mass
}

/// The corner a fillet of radius `r` takes off a right-angled edge: its
/// area, and how far its centroid stands from either face.
fn corner(r: f64) -> (f64, f64) {
    (
        r * r * (1.0 - PI / 4.0),
        r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)),
    )
}

/// Fillet `edges` of `solid` at `radius`: the processor time it took on
/// this thread, the volume it removed, and the result's face count. The
/// result must be valid.
fn fillet(
    model: &mut Model,
    solid: &Shape,
    edges: &[Shape],
    radius: f64,
) -> (Duration, f64, usize) {
    let (rounded, took) = cpu_time(|| {
        ogeom_fillet::BlendRequest::new()
            .round(edges.iter().cloned(), radius)
            .build(model, solid, T)
    });
    let rounded = rounded.unwrap();
    assert!(
        ogeom_algo::check(model, &rounded.shape, T)
            .unwrap()
            .is_valid()
    );
    let faces = explore_unique(model, &rounded.shape, ShapeType::Face)
        .unwrap()
        .len();
    let removed = volume(model, solid) - volume(model, &rounded.shape);
    (took, removed, faces)
}

/// Rims on a checkerboard, each blend's box reaching into its diagonal
/// neighbours' though the blends stay apart, round in one call: the
/// blends whose boxes meet go in different booleans. Each blend removes
/// the corner between the plate and its bore turned about the bore's axis
/// (Pappus).
#[test]
fn rims_whose_blend_boxes_meet_round_together() {
    let mut model = Model::new();
    // Blends of radius 0.5 on holes of radius 1.5 reach 2 out: diagonal
    // neighbours 3.5 apart each way have meeting boxes and blends about
    // 0.95 apart.
    let mut centres = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            if (i + j) % 2 == 0 {
                centres.push((
                    3.5f64.mul_add(f64::from(i), 2.25),
                    3.5f64.mul_add(f64::from(j), 2.25),
                ));
            }
        }
    }
    let holed = drilled(&mut model, 15.0, &centres);
    let rims = top_edges(&model, &holed, true);
    let (_, removed, faces) = fillet(&mut model, &holed, &rims, 0.5);
    let (area, centroid) = corner(0.5);
    let want = 8.0 * area * 2.0 * PI * (1.5 + centroid);
    assert!(
        (removed - want).abs() < want * 1e-4,
        "{removed} against {want}"
    );
    // The plate's six faces, and per hole its wall and its blend.
    assert_eq!(faces, 6 + 8 * 2);
}

/// The outer edges of a small holed plate's top face meet at mitres, the
/// later blends at each corner running on through the earlier ones until
/// the ball leaves the plate.
#[test]
fn the_outer_edges_of_a_holed_plate_meet_at_mitres() {
    let mut model = Model::new();
    let holed = plate(&mut model, 20.0, 2, 10.0);
    let edges = top_edges(&model, &holed, false);
    assert_eq!(edges.len(), 4);
    let (_, removed, faces) = fillet(&mut model, &holed, &edges, 1.0);
    let (area, centroid) = corner(1.0);
    // Each blend's centroid line is its edge less the centroid's offset at
    // either mitre.
    let want = 4.0 * area * 2.0f64.mul_add(-centroid, 20.0);
    assert!(
        (removed - want).abs() < want * 1e-6,
        "{removed} against {want}"
    );
    assert_eq!(faces, 10 + 4);
}

/// The outer edges of a plate's top face fillet with the same boolean
/// work whether the plate is drilled with one hole or 256, and the plain
/// plate's: none. The blend engine rounds all three in one pass, a drilled
/// plate's top face rebuilt with its holes, so no trim is made, no face
/// gathered, no face pair asked for sections and no piece classified.
#[test]
fn the_holes_a_plate_s_outer_fillets_do_not_touch_add_no_boolean_work() {
    let (area, centroid) = corner(1.0);
    // Each blend runs to the mitres with its neighbours: its centroid's
    // line is the edge less the centroid's offset at either end.
    let want = 4.0 * area * 2.0f64.mul_add(-centroid, 100.0);
    let work = |n: u32| {
        let mut model = Model::new();
        let solid = plate(&mut model, 100.0, n, 80.0 / f64::from(n.max(1)));
        let edges = top_edges(&model, &solid, false);
        assert_eq!(edges.len(), 4);
        let ((_, removed, faces), work) =
            ogeom_bool::work::counted(|| fillet(&mut model, &solid, &edges, 1.0));
        assert!(
            (removed - want).abs() < want * 1e-4,
            "{removed} against {want}"
        );
        assert_eq!(faces, 10 + (n * n) as usize);
        work
    };
    // The plain plate is bounded by planes: the blend engine rounds it in
    // one pass, with no boolean.
    let plain = work(0);
    assert_eq!(plain.seated_cuts + plain.faces_gathered, 0);
    let one = work(1);
    let holed = work(16);
    assert_eq!(one, plain, "one hole against none");
    assert_eq!(holed, one, "256 holes against one");
}

/// The processor time of the outer edges' fillet on the plate with 256
/// holes against the plain plate, reported: the least of several runs of
/// each side, taken in turns. What the holed plate still pays for its
/// holes outside the booleans (meshing its top face for the ball's fit,
/// walking its faces) is linear in them and moves with the machine.
#[test]
#[ignore = "heavy"]
fn a_holed_plate_s_outer_fillet_time_against_the_plain_plate_s_is_reported() {
    let mut plates: Vec<(Model, Shape, Vec<Shape>)> = [0, 16]
        .into_iter()
        .map(|n| {
            let mut model = Model::new();
            let solid = plate(&mut model, 100.0, n, 80.0 / f64::from(n.max(1)));
            let edges = top_edges(&model, &solid, false);
            (model, solid, edges)
        })
        .collect();
    let least = |(model, solid, edges): &mut (Model, Shape, Vec<Shape>)| {
        (0..3).fold(Duration::MAX, |least, _| {
            let (rounded, took) = cpu_time(|| {
                ogeom_fillet::BlendRequest::new()
                    .round(edges.iter().cloned(), 1.0)
                    .build(model, solid, T)
            });
            rounded.unwrap();
            least.min(took)
        })
    };
    let (mut plain, mut holed) = (Duration::MAX, Duration::MAX);
    for _ in 0..4 {
        plain = plain.min(least(&mut plates[0]));
        holed = holed.min(least(&mut plates[1]));
    }
    eprintln!(
        "outer fillet: {holed:?} with 256 holes, {plain:?} plain, ratio {:.2}",
        holed.as_secs_f64() / plain.as_secs_f64()
    );
}

/// Every hole rim on a plate's top face fillets in time that grows about
/// linearly with the number of rims. The one boolean that cuts all the
/// blends still grows a little faster than its tool's lumps, so the bound
/// per hole is loose.
#[test]
#[ignore = "heavy"]
fn every_rim_of_a_holed_plate_fillets_in_about_linear_time() {
    let (area, centroid) = corner(0.5);
    let mut plates = Vec::new();
    for n in [4_u32, 8, 16] {
        let mut model = Model::new();
        let holed = plate(&mut model, 100.0, n, 80.0 / f64::from(n));
        let rims = top_edges(&model, &holed, true);
        let (took, removed, faces) = fillet(&mut model, &holed, &rims, 0.5);
        let holes = f64::from(n * n);
        eprintln!(
            "{} rims: {took:?}, removed {removed}, {faces} faces",
            rims.len()
        );
        let want = holes * area * 2.0 * PI * (1.5 + centroid);
        assert!(
            (removed - want).abs() < want * 1e-4,
            "{removed} against {want}"
        );
        assert_eq!(faces, 6 + 2 * (n * n) as usize);
        plates.push((model, holed, rims, holes, took.as_secs_f64() / holes));
    }
    // The least processor time per hole of each side; while the bound is
    // not met the 4 x 4 and 16 x 16 plates are filleted again in turns, up
    // to three more rounds, so other work on the machine does not decide it.
    let (mut small, mut large) = (plates[0].4, plates[2].4);
    let mut again = |at: usize| {
        let (model, holed, rims, holes, least) = &mut plates[at];
        let (rounded, took) = cpu_time(|| {
            ogeom_fillet::BlendRequest::new()
                .round(rims.iter().cloned(), 0.5)
                .build(model, holed, T)
        });
        rounded.unwrap();
        *least = least.min(took.as_secs_f64() / *holes);
        *least
    };
    let mut rounds = Vec::new();
    loop {
        rounds.push((large, small));
        if large < small * 6.0 {
            return;
        }
        assert!(
            rounds.len() < 4,
            "per hole at 16 x 16 against 4 x 4, (large s, small s) per round: {rounds:?}"
        );
        (small, large) = (again(0), again(2));
    }
}

/// The vertices of an edge, placed.
fn ends(model: &Model, edge: &Shape) -> Vec<Point> {
    explore_unique(model, edge, ShapeType::Vertex)
        .unwrap()
        .iter()
        .map(|v| {
            let data = model.node(v).unwrap().data().as_vertex().unwrap();
            v.transform(model.datums()).unwrap().apply(data.point)
        })
        .collect()
}

/// Two oblique boxes fused, and a round of radius 0.25 on a concave edge
/// of the fused solid where a face of one box meets a face of the other.
/// Built in turn, the round and an earlier one of one radius on all but
/// one axis stand within the section's chord of each other over a sheet;
/// the section walks that sheet to its point budget and must not fit what
/// it walked there. The same edge rounded at 0.11 takes the same route
/// and meets no sheet: the round at 0.25 costs at most five hundred times
/// that one, where fitting the sheet's walks costs over a thousand times
/// as much.
#[test]
#[ignore = "heavy"]
fn a_round_meeting_a_sheet_of_near_coincident_rounds_costs_what_one_beside_it_does() {
    let mut model = Model::new();
    // The axes as drawn, before they are made unit: the sheet comes and
    // goes with the last bit of the boxes' placement.
    let frame = |at: (f64, f64, f64), z: (f64, f64, f64), x: (f64, f64, f64)| {
        Frame::new(
            Point::new(at.0, at.1, at.2),
            Direction::new(ogeom_math::Vector::new(z.0, z.1, z.2), T).unwrap(),
            Direction::new(ogeom_math::Vector::new(x.0, x.1, x.2), T).unwrap(),
            T,
        )
        .unwrap()
    };
    let a = ogeom_algo::make_box(
        &mut model,
        frame(
            (-1.180119436738071, 1.7349885064909083, -0.44339536681301484),
            (
                -0.37487168522972847,
                0.8545550496926613,
                0.22470516091228365,
            ),
            (
                -0.9205783316360664,
                -0.3777180060872107,
                -0.0993209101833975,
            ),
        ),
        (2.386021356234318, 2.030566456882727, 2.4278202324241294),
        T,
    )
    .unwrap()
    .shape;
    let b = ogeom_algo::make_box(
        &mut model,
        frame(
            (-1.515630945265225, 1.2785237124212987, 0.02603336323721228),
            (-0.9960321422840859, 0.9341019464537574, 0.18027464731849685),
            (
                -0.6906963475357429,
                -0.7100426350804474,
                -0.1370328860850528,
            ),
        ),
        (4.309326120049329, 2.9503371998362615, 3.004820832258768),
        T,
    )
    .unwrap()
    .shape;
    let fused = ogeom_bool::fuse(&mut model, &a, &b, T).unwrap().shape;
    let edges = explore_unique(&model, &fused, ShapeType::Edge).unwrap();
    let find = |ends_at: [(f64, f64, f64); 2]| {
        edges
            .iter()
            .find(|e| {
                let at = ends(&model, e);
                ends_at
                    .iter()
                    .all(|&(x, y, z)| at.iter().any(|q| q.distance(Point::new(x, y, z)) < 1e-6))
            })
            .expect("the edge")
            .clone()
    };
    let edge = find([
        (
            -4.290_905_173_546_801,
            2.401_516_963_422_283_3,
            1.831_460_826_758_178_2,
        ),
        (
            -4.260_442_153_725_903,
            2.728_430_216_240_100_4,
            0.305_854_409_123_095_14,
        ),
    ]);
    let (reference, beside, _) = fillet(&mut model, &fused, core::slice::from_ref(&edge), 0.11);
    let (took, removed, _) = fillet(&mut model, &fused, &[edge], 0.25);
    assert!(
        removed < 0.0 && beside < 0.0,
        "a round in a concave edge adds material: {removed} at 0.25, {beside} at 0.11"
    );
    assert!(
        took < reference * 500,
        "the round meeting the sheet took {took:?} against {reference:?} for the one beside it"
    );
}
