//! A tee of two pipes with its junction rounded, offset inward and
//! shelled open at the pipe ends, and a leaning tee with a small round
//! offset both ways. The round is a fit that meets each pipe only nearly
//! tangent, and the offset moves that meeting along the two faces' mean
//! normal. Heavy: each builds, rounds and meshes a tee or two.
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
    let build = |model: &mut Model| {
        ogeom_fillet::BlendRequest::new()
            .round(junction.clone(), round)
            .build(model, &fused, T)
            .unwrap()
            .shape
    };
    if !held {
        return build(model);
    }
    // The band held to its seats is a different fit, refitted at a tenth
    // of its target: finer than the one fitted to the target alone.
    let mut scratch = model.clone();
    let loose_round = build(&mut scratch);
    let loose = band_poles(&scratch, &loose_round);
    let rounded = ogeom_fillet::holding_closed_bands_to_seats(|| build(model));
    let tight = band_poles(model, &rounded);
    assert!(
        tight > loose,
        "the band held to its seats has {tight} poles, as many as {loose}"
    );
    rounded
}

/// The most control points any B-spline face of `shape` has: the round's
/// band, on a tee whose other faces are cylinders and planes.
fn band_poles(model: &Model, shape: &Shape) -> usize {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .iter()
        .filter_map(|f| {
            let id = model.node(f).unwrap().data().as_face().unwrap().surface;
            match model.geometry().surface(id).unwrap() {
                ogeom_geom::SurfaceGeometry::BSpline(b) => {
                    Some(b.grid().u_count() * b.grid().v_count())
                }
                _ => None,
            }
        })
        .max()
        .unwrap_or(0)
}

/// The farthest any mesh node of an offset face of `shape` stands off
/// `amount` from the faces `walls`, and how many offset faces there are.
/// Every face is an offset face, but for those of `part` a shell keeps as
/// they stand (its outer walls, and its rims on the open ends' planes):
/// with `keeps`, a face every node of which lies on `part` is one, and any
/// other is held to `amount` at every node, so a face sagging back toward
/// the part fails rather than passing for a kept one.
fn offset_faces_off(
    model: &Model,
    (part, walls): (&Shape, &[Shape]),
    shape: &Shape,
    amount: f64,
    keeps: bool,
) -> (f64, usize) {
    let measure = |faces: &[Shape]| -> Vec<_> {
        faces
            .iter()
            .map(|f| ogeom_algo::PointDistance::of(model, f, T).unwrap())
            .collect()
    };
    let nearest = |measures: &[ogeom_algo::PointDistance], p: Point| {
        measures
            .iter()
            .map(|m| m.nearest(model, p, T).unwrap().0)
            .fold(f64::INFINITY, f64::min)
    };
    let (from, on) = (
        measure(walls),
        measure(&explore_unique(model, part, ShapeType::Face).unwrap()),
    );
    let (mut worst, mut faces) = (0.0_f64, 0);
    for face in explore_unique(model, shape, ShapeType::Face).unwrap() {
        let mesh = ogeom_mesh::triangulate::triangulate_face(
            model,
            &face,
            ogeom_mesh::Deflection::default(),
            T,
        )
        .unwrap();
        if keeps && mesh.positions.iter().all(|p| nearest(&on, *p) < 1e-6) {
            continue;
        }
        faces += 1;
        for p in &mesh.positions {
            worst = worst.max((nearest(&from, *p) - amount).abs());
        }
    }
    (worst, faces)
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
/// its seam ends on a pipe moves along the two faces' mean normal, as
/// every other point of that meeting does.
#[test]
#[ignore = "heavy"]
fn a_rounded_tee_whose_band_is_held_to_its_seats_offsets_inward() {
    offsets_inward(true);
}

fn offsets_inward(held: bool) {
    moves_in(held, (8.0, 5.0), 30.0, 1.0, 1.0);
}

/// The tee twice the size, rounded at twice the radius and moved twice as
/// far, its band held to its seats: the corners moved as nearly tangent
/// own a breadth that scales with the move, and it stays within twice the
/// share of it a nearly tangent rebuild is held to.
#[test]
#[ignore = "heavy"]
fn a_rounded_tee_twice_the_size_whose_band_is_held_to_its_seats_offsets_twice_as_far_inward() {
    moves_in(true, (16.0, 10.0), 60.0, 2.0, 2.0);
}

/// The tee moved 3 inward, more than half its branch's radius: the tee of
/// radii 5 and 2, its ends in by 3, rounded at 4, a round wider than the
/// branch it meets.
#[test]
#[ignore = "heavy"]
fn a_rounded_tee_offsets_past_half_its_branch_inward() {
    moves_in(false, (8.0, 5.0), 30.0, 1.0, 3.0);
}

/// The tee of radii `pipes` over `reach`, rounded at `round`, moved `by`
/// inward: the tee of radii less `by`, its ends in by `by`, rounded at
/// `round + by` along the same spine.
fn moves_in(held: bool, (main, branch): (f64, f64), reach: f64, round: f64, by: f64) {
    let mut m = Model::new();
    let part = tee(&mut m, (main, branch), (reach, reach), round, held);
    let (moved, near) = ogeom_offset::counting_near_tangent_corners(|| {
        ogeom_offset::offset_shape(&mut m, &part, -by, T)
    });
    let moved = moved.unwrap().shape;
    // The band held to its seats meets the pipes too closely for the exact
    // rebuild, and the corners where its seam ends move along the mean
    // normal of the band and the pipe.
    assert!(!held || near > 0, "no corner moved along a mean normal");
    valid(&m, &moved);
    // The nearly tangent meetings are moved by one rule, so their corners
    // and edges agree: no tolerance widens much past the round's own, nor
    // past twice the share of the move.
    let wide = widest(&m, &moved);
    assert!(wide < 1e-3 * by.max(1.0), "a tolerance widened to {wide}");

    let oracle = tee(
        &mut m,
        (main - by, branch - by),
        (reach - by, reach - by),
        round + by,
        false,
    );
    let (got, want) = (volume(&m, &moved), volume(&m, &oracle));
    assert!(
        (got - want).abs() < 1e-6 * want,
        "offset volume {got}, want {want}"
    );

    let all = explore_unique(&m, &part, ShapeType::Face).unwrap();
    let (worst, faces) = offset_faces_off(&m, (&part, &all), &moved, by, false);
    assert!(faces >= 3, "{faces} faces stand {by} off the part");
    assert!(
        worst < 5e-4,
        "an offset point stands {worst} off {by} from the part"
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

    // The cavity's walls, the pipes' and the round's, each stand 1 from
    // the part's walls all over, out to the openings.
    let walls: Vec<Shape> = explore_unique(&m, &part, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| ends.iter().all(|e| e.node() != f.node()))
        .collect();
    let (worst, faces) = offset_faces_off(&m, (&part, &walls), &shell, 1.0, true);
    assert!(faces >= 3, "{faces} faces stand 1 off the part");
    assert!(
        worst < 5e-4,
        "a cavity point stands {worst} off 1 from the part"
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

/// A pipe of radius 2.73 fused with a leaning branch of radius 1.10
/// standing off its axis, every wall moved out by `grow` (the radii and
/// the open ends), and the edges of the closed crease between them.
fn leaning_tee(model: &mut Model, grow: f64) -> (Shape, Vec<Shape>) {
    use ogeom_math::Vector;
    let v = |c: [f64; 3]| Vector::new(c[0], c[1], c[2]);
    let (r1, r2, slant, off, reach, tall): (f64, f64, f64, f64, f64, f64) = (
        2.726_661_323_681_121,
        1.096_464_249_497_580_3,
        0.353_099_137_931_056_1,
        -0.619_847_906_123_462,
        7.823_125_573_178_701,
        7.090_386_519_262_651,
    );
    let g = Frame::new(
        Point::new(
            2.591_470_878_496_285_7,
            -2.200_762_690_028_047,
            2.873_839_924_694_173,
        ),
        Direction::new(
            v([
                0.470_499_730_918_581_2,
                0.696_618_775_450_420_7,
                0.541_620_055_846_807_6,
            ]),
            T,
        )
        .unwrap(),
        Direction::new(
            v([
                -2.879_936_767_247_759e-17,
                0.613_803_231_254_678_7,
                -0.789_459_051_060_481_3,
            ]),
            T,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    let (gx, gy, gz) = (g.x().vector(), g.y().vector(), g.z().vector());
    let pipe_frame = Frame::new(
        g.origin() - gx * (reach + grow),
        Direction::new(gx, T).unwrap(),
        Direction::new(-gz, T).unwrap(),
        T,
    )
    .unwrap();
    let pipe = ogeom_algo::make_cylinder(model, pipe_frame, r1 + grow, 2.0 * (reach + grow), T)
        .unwrap()
        .shape;
    let (s, c) = slant.sin_cos();
    let axis = gx * s + gz * c;
    let start = g.origin() + gy * off;
    let branch_frame = Frame::new(
        start,
        Direction::new(axis, T).unwrap(),
        Direction::new(-(gx * c - gz * s), T).unwrap(),
        T,
    )
    .unwrap();
    let branch = ogeom_algo::make_cylinder(model, branch_frame, r2 + grow, tall + grow, T)
        .unwrap()
        .shape;
    let sharp = ogeom_bool::fuse(model, &pipe, &branch, T).unwrap().shape;
    let nearest = |model: &Model, at: Point| {
        explore_unique(model, &sharp, ShapeType::Face)
            .unwrap()
            .into_iter()
            .min_by(|a, b| {
                let d = |f: &Shape| {
                    ogeom_algo::PointDistance::of(model, f, T)
                        .unwrap()
                        .nearest(model, at, T)
                        .unwrap()
                        .0
                };
                d(a).total_cmp(&d(b))
            })
            .unwrap()
    };
    let pipe_wall = nearest(model, g.origin() + gx * (reach * 0.8) + gy * (r1 + grow));
    let branch_wall = nearest(model, start + axis * (tall * 0.85) + gy * (r2 + grow));
    let theirs = explore_unique(model, &branch_wall, ShapeType::Edge).unwrap();
    let crease = explore_unique(model, &pipe_wall, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| theirs.iter().any(|t| t.node() == e.node()))
        .collect();
    (sharp, crease)
}

/// The leaning tee with its crease rounded at a radius under a twentieth
/// of the branch's, moved 0.02 inward: the tee of radii less 0.02, its
/// ends in by 0.02, rounded at 0.02 more along the same spine.
#[test]
#[ignore = "heavy"]
fn a_rounded_leaning_tee_offsets_inward() {
    moves_leaning(-0.02);
}

/// The same moved 0.02 outward, toward the rolling ball's centre: the tee
/// of radii more 0.02, its ends out by 0.02, rounded at 0.02 less.
#[test]
#[ignore = "heavy"]
fn a_rounded_leaning_tee_offsets_outward() {
    moves_leaning(0.02);
}

/// The rounded leaning tee moved `by`: valid, no tolerance wider than the
/// rounded part's own, its volume that of the tee built and rounded
/// directly with every wall moved `by` and the round's radius less `by`,
/// no node nearer the part than `by`, and every node of the moved round
/// `by` off the part to twice a fitted support's target.
fn moves_leaning(by: f64) {
    const ROUND: f64 = 0.053_160_476_314_268_304;
    let rounded = |m: &mut Model, grow: f64, radius: f64| {
        let (sharp, crease) = leaning_tee(m, grow);
        ogeom_fillet::BlendRequest::new()
            .round(crease, radius)
            .build(m, &sharp, T)
            .unwrap()
            .shape
    };
    let mut m = Model::new();
    let part = rounded(&mut m, 0.0, ROUND);
    let moved = ogeom_offset::offset_shape(&mut m, &part, by, T)
        .unwrap()
        .shape;
    valid(&m, &moved);
    let (own, wide) = (widest(&m, &part), widest(&m, &moved));
    assert!(
        wide <= own,
        "a tolerance widened to {wide}, past the part's {own}"
    );

    let oracle = rounded(&mut m, by, ROUND - by);
    let (got, want) = (volume(&m, &moved), volume(&m, &oracle));
    assert!(
        (got - want).abs() < 1e-6 * want,
        "offset volume {got}, want {want}"
    );

    let measures: Vec<_> = explore_unique(&m, &part, ShapeType::Face)
        .unwrap()
        .iter()
        .map(|f| ogeom_algo::PointDistance::of(&m, f, T).unwrap())
        .collect();
    let (mut nearest, mut worst, mut nodes) = (f64::INFINITY, 0.0_f64, 0);
    for face in explore_unique(&m, &moved, ShapeType::Face).unwrap() {
        let surface = m.node(&face).unwrap().data().as_face().unwrap().surface;
        let round = matches!(
            m.geometry().surface(surface).unwrap(),
            ogeom_geom::SurfaceGeometry::BSpline(_)
        );
        let mesh = ogeom_mesh::triangulate::triangulate_face(
            &m,
            &face,
            ogeom_mesh::Deflection::default(),
            T,
        )
        .unwrap();
        for p in &mesh.positions {
            let d = measures
                .iter()
                .map(|x| x.nearest(&m, *p, T).unwrap().0)
                .fold(f64::INFINITY, f64::min);
            nearest = nearest.min(d);
            if round {
                worst = worst.max((d - by.abs()).abs());
                nodes += 1;
            }
        }
    }
    // The moved part's sharp convex corners stand farther off, by the
    // diagonal of the move; its round has none.
    assert!(nodes > 0, "the moved part has no round");
    assert!(
        nearest > by.abs() - 2e-4,
        "a node stands {nearest} off the part, nearer than {by}"
    );
    assert!(
        worst < 2e-4,
        "a node of the moved round stands {worst} off {by} from the part"
    );
}
