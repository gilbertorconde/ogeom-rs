//! A tee of two pipes with its junction rounded, offset inward and
//! shelled open at the pipe ends. The round is a fit that meets each pipe
//! only nearly tangent, and the offset moves that meeting along the pipes'
//! shared normal. Heavy: each builds, rounds and meshes two tees.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom_algo::volume_properties(
        model,
        shape,
        ogeom_mesh::Deflection::with_chord(1e-4).unwrap(),
        T,
    )
    .unwrap()
    .mass
}

fn valid(model: &Model, shape: &Shape) {
    let diagnosis = ogeom_algo::check(model, shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
}

/// The widest tolerance any vertex or edge of `shape` carries.
fn widest(model: &Model, shape: &Shape) -> f64 {
    let mut widest = 0.0_f64;
    for kind in [ShapeType::Vertex, ShapeType::Edge] {
        for s in explore_unique(model, shape, kind).unwrap() {
            let data = model.node(&s).unwrap().data();
            let tolerance = match kind {
                ShapeType::Vertex => data.as_vertex().unwrap().tolerance.get(),
                _ => data.as_edge().unwrap().tolerance.get(),
            };
            widest = widest.max(tolerance);
        }
    }
    widest
}

/// A pipe of radius `main` along x over `|x| <= half` fused with a branch
/// of radius `branch` along z from the axis up to `top`, the junction
/// rounded at `round`; `held`, with the round's closed band held to its
/// seats, fitted again tighter where it stands past them.
fn tee(
    model: &mut Model,
    (main, branch): (f64, f64),
    (half, top): (f64, f64),
    round: f64,
    held: bool,
) -> Shape {
    let along_x = Frame::new(Point::new(-half, 0.0, 0.0), Direction::X, Direction::Y, T).unwrap();
    let pipe = ogeom_algo::make_cylinder(model, along_x, main, 2.0 * half, T)
        .unwrap()
        .shape;
    let up = ogeom_algo::make_cylinder(model, Frame::WORLD, branch, top, T)
        .unwrap()
        .shape;
    let fused = ogeom_bool::fuse(model, &pipe, &up, T).unwrap().shape;
    let junction: Vec<Shape> = explore_unique(model, &fused, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ogeom_algo::edge_vertices(model, e).unwrap().unwrap();
            [a, b].iter().all(|v| {
                let d = model.node(v).unwrap().data().as_vertex().unwrap().point;
                let p = v.transform(model.datums()).unwrap().apply(d);
                (p.x.hypot(p.y) - branch).abs() < 1e-6 && (p.y.hypot(p.z) - main).abs() < 1e-6
            })
        })
        .collect();
    assert_eq!(junction.len(), 2, "the junction is two edges");
    let build = || {
        ogeom_fillet::BlendRequest::new()
            .round(junction, round)
            .build(model, &fused, T)
            .unwrap()
            .shape
    };
    if held {
        ogeom_fillet::holding_closed_bands_to_seats(build)
    } else {
        build()
    }
}

/// The rounded tee of radii 8 and 5 moved 1 inward. The round is concave,
/// its rolling ball outside the part, so the move takes it away from the
/// ball's centre: the result is the tee of radii 7 and 4, its ends moved in
/// by 1, rounded at 2 along the same spine. That tee, built and rounded
/// directly, is the oracle; every node of the offset's mesh stands 1 from
/// the part to the round's fit.
#[test]
#[ignore = "heavy"]
fn a_rounded_tee_offsets_inward() {
    offsets_inward(false);
}

/// The same with the round's band fitted tighter, held to its seats: the
/// band meets each pipe as nearly tangent as before, and the corner where
/// its seam ends on a pipe moves along the two faces' shared normal, as
/// every other point of that meeting does.
#[test]
#[ignore = "heavy"]
fn a_rounded_tee_whose_band_is_held_to_its_seats_offsets_inward() {
    offsets_inward(true);
}

fn offsets_inward(held: bool) {
    let mut m = Model::new();
    let part = tee(&mut m, (8.0, 5.0), (30.0, 30.0), 1.0, held);
    let moved = ogeom_offset::offset_shape(&mut m, &part, -1.0, T)
        .unwrap()
        .shape;
    valid(&m, &moved);
    // The nearly tangent meetings are moved by one rule, so their corners
    // and edges agree: no tolerance widens much past the round's own.
    let wide = widest(&m, &moved);
    assert!(wide < 1e-3, "a tolerance widened to {wide}");

    let oracle = tee(&mut m, (7.0, 4.0), (29.0, 29.0), 2.0, false);
    let (got, want) = (volume(&m, &moved), volume(&m, &oracle));
    assert!(
        (got - want).abs() < 1e-6 * want,
        "offset volume {got}, want {want}"
    );

    let measure = ogeom_algo::PointDistance::of(&m, &part, T).unwrap();
    let mut worst = 0.0_f64;
    for face in explore_unique(&m, &moved, ShapeType::Face).unwrap() {
        let mesh = ogeom_mesh::triangulate::triangulate_face(
            &m,
            &face,
            ogeom_mesh::Deflection::default(),
            T,
        )
        .unwrap();
        for p in &mesh.positions {
            let (distance, _) = measure.nearest(*p, T).unwrap();
            worst = worst.max((distance - 1.0).abs());
        }
    }
    assert!(
        worst < 5e-4,
        "an offset point stands {worst} off 1 from the part"
    );
}

/// The rounded tee shelled 1 thick with its three pipe ends open: the
/// cavity is the tee of radii 7 and 4 rounded at 2, running out through
/// the openings to the old end planes.
#[test]
#[ignore = "heavy"]
fn a_rounded_tee_shells_open_at_its_ends() {
    shells_open(false);
}

/// The same with the round's band fitted tighter, held to its seats.
#[test]
#[ignore = "heavy"]
fn a_rounded_tee_whose_band_is_held_to_its_seats_shells_open_at_its_ends() {
    shells_open(true);
}

fn shells_open(held: bool) {
    let mut m = Model::new();
    let part = tee(&mut m, (8.0, 5.0), (30.0, 30.0), 1.0, held);
    let ends: Vec<Shape> = explore_unique(&m, &part, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let b = ogeom_algo::tight_bounds(&m, f, T).unwrap();
            let (lo, hi) = (b.low().unwrap(), b.high().unwrap());
            (lo.x - hi.x).abs() < 1e-9 || ((lo.z - hi.z).abs() < 1e-9 && lo.z > 1.0)
        })
        .collect();
    assert_eq!(ends.len(), 3, "three pipe ends");
    let shell = ogeom_offset::make_thick_solid(&mut m, &part, &ends, 1.0, T)
        .unwrap()
        .shape;
    valid(&m, &shell);
    let wide = widest(&m, &shell);
    assert!(wide < 1e-3, "a tolerance widened to {wide}");

    let cavity = tee(&mut m, (7.0, 4.0), (30.0, 30.0), 2.0, false);
    let want = volume(&m, &part) - volume(&m, &cavity);
    let got = volume(&m, &shell);
    assert!(
        (got - want).abs() < 1e-6 * want,
        "shell volume {got}, want {want}"
    );
}

/// A knife edge on curved faces: the lens two spheres of radius 100
/// share where they barely overlap, its rim closing at half a degree,
/// offset inward by more than the lens is thick. At the rim the two caps'
/// normals lie within a tangent chain's turn of each other only turned
/// against each other, which is no nearly tangent meeting: the rim is not
/// moved along their mean normal, and the offset refuses.
#[test]
fn a_curved_knife_edge_offset_past_its_thickness_is_refused() {
    let mut m = Model::new();
    let radius = 100.0;
    // The centres stand apart so that the spheres cross at half a degree.
    let apart = radius / 0.25_f64.to_radians().tan().hypot(1.0);
    let at = |z: f64| Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
    let a = ogeom_algo::make_sphere(&mut m, at(-apart), radius, T)
        .unwrap()
        .shape;
    let b = ogeom_algo::make_sphere(&mut m, at(apart), radius, T)
        .unwrap()
        .shape;
    let lens = ogeom_bool::common(&mut m, &a, &b, T).unwrap().shape;
    valid(&m, &lens);
    let refused = ogeom_offset::offset_shape(&mut m, &lens, -1.0, T);
    assert!(
        matches!(refused, Err(ogeom_core::OgeomError::Construction(_))),
        "a knife edge moved past its own thickness is refused, got {refused:?}"
    );
}
