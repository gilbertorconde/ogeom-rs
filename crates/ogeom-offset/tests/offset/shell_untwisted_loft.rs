//! Shelling a square-to-circle loft whose sections start together: each
//! side face closes to tangent with its neighbour where both meet the
//! circle, and the walls run on past the old rim to the opening.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;

use ogeom_core::Tolerances;
use ogeom_math::{Circle, Direction, Frame, Point, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A 30 square at z = 0 lofted to a circle of radius 10 at z = 30, the
/// circle starting toward the square's (-15, -15) corner, and its top face.
fn adapter(model: &mut Model) -> (Shape, Shape) {
    let square = ogeom_algo::make_polygon(
        model,
        &[
            Point::new(-15.0, -15.0, 0.0),
            Point::new(15.0, -15.0, 0.0),
            Point::new(15.0, 15.0, 0.0),
            Point::new(-15.0, 15.0, 0.0),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let x = Direction::new(Vector::new(-1.0, -1.0, 0.0), T).unwrap();
    let top = Frame::new(Point::new(0.0, 0.0, 30.0), Direction::Z, x, T).unwrap();
    let circle = Circle::new(top, 10.0, T).unwrap();
    let edge = ogeom_algo::make_edge(
        model,
        ogeom_geom::CircleCurve::new(circle).into(),
        (0.0, 2.0 * PI),
        T,
    )
    .unwrap()
    .shape;
    let ring = ogeom_algo::make_wire(model, &[edge], T).unwrap().shape;
    let loft = ogeom_offset::make_loft_solid(model, &[square, ring], &[], false, T)
        .unwrap()
        .shape;
    let top = explore_unique(model, &loft, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let b = ogeom_algo::tight_bounds(model, f, T).unwrap();
            (b.low().unwrap().z - 30.0).abs() < 1e-9
        })
        .expect("the top face");
    (loft, top)
}

/// How far the oracles below let a moved wall stand off its thickness:
/// the moved free-form faces' fit target and as much again for the fit's
/// own error, far below the millimetre walls a wrong branch would leave.
const WALL_SLACK: f64 = 2e-4;

/// The shell `thickness` thick, open at the top, checked valid and against
/// the loft it was moved from, and the share of the first order volume a
/// wall that thin holds: the thickness times the area of the faces that
/// moved.
///
/// - Every point of every moved face, below the opening by more than the
///   thickness (where its foot on the loft lies within the loft), stands
///   the thickness off the nearest of the loft's moved faces.
/// - Every point of every edge between two moved faces stands the
///   thickness off the two nearest of the loft's moved faces: a seam on
///   the wrong branch of the two walls' meeting stands off one of them.
fn held_share(thickness: f64) -> f64 {
    let mut m = Model::new();
    let (loft, top) = adapter(&mut m);
    let shell =
        ogeom_offset::make_thick_solid(&mut m, &loft, std::slice::from_ref(&top), thickness, T)
            .unwrap()
            .shape;
    let found = ogeom_algo::check(&m, &shell, T).unwrap();
    assert!(found.is_valid(), "the shell {thickness} thick: {found}");

    let moved_faces: Vec<Shape> = explore_unique(&m, &loft, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| f.node() != top.node())
        .collect();
    let surfaces: Vec<_> = moved_faces
        .iter()
        .map(|f| {
            let id = m.node(f).unwrap().data().as_face().unwrap().surface;
            m.geometry().surface(id).unwrap().clone()
        })
        .collect();
    // The distances of `p` off the loft's moved faces, nearest first.
    let off = |p: Point| -> Vec<f64> {
        let mut d: Vec<f64> = surfaces
            .iter()
            .map(|s| {
                ogeom_algo::project_on_surface(s, p, 32, T)
                    .unwrap()
                    .distance
            })
            .collect();
        d.sort_by(f64::total_cmp);
        d
    };
    let below = |p: Point| p.z <= 30.0 - thickness;
    // The walls hollow the loft: each stands inside it, not outside.
    let inside =
        ogeom_algo::SolidMesh::of(&m, &loft, Deflection::with_chord(1e-2).unwrap(), T).unwrap();
    let deflection = Deflection::curvature_only(0.01, 0.05).unwrap();
    let mut walls = 0;
    for face in explore_unique(&m, &shell, ShapeType::Face).unwrap() {
        let mesh = ogeom_mesh::triangulate_face(&m, &face, deflection, T).unwrap();
        let points: Vec<Point> = mesh
            .positions
            .iter()
            .copied()
            .filter(|&p| below(p))
            .collect();
        // A face of the loft kept as it was stands on it.
        if points.iter().all(|&p| off(p)[0] <= 1e-6) {
            continue;
        }
        walls += 1;
        // A wall on the wrong side stands outside the loft all along it:
        // a dozen of its points tell.
        for &p in points.iter().step_by(points.len().div_ceil(12)) {
            assert_eq!(
                inside.holds(p, T).unwrap(),
                ogeom_algo::Containment::In,
                "a wall point {p:?} stands inside the loft, {thickness} thick"
            );
        }
        for p in points {
            let d = off(p)[0];
            assert!(
                (d - thickness).abs() <= WALL_SLACK,
                "a wall point {p:?} stands {d} off the loft, {thickness} thick"
            );
        }
    }
    assert_eq!(walls, moved_faces.len(), "a wall for every moved face");
    let mut seams = 0;
    for edge in explore_unique(&m, &shell, ShapeType::Edge).unwrap() {
        let (curve, (a, b)) = ogeom_algo::placed_edge_curve(&m, &edge, T)
            .unwrap()
            .unwrap();
        let points: Vec<Point> = (0..=100)
            .map(|i| {
                use ogeom_geom::Curve3d as _;
                curve
                    .point_at(a + (b - a) * f64::from(i) / 100.0, T)
                    .unwrap()
            })
            .filter(|&p| below(p))
            .collect();
        if points.is_empty() || points.iter().any(|&p| off(p)[0] <= 1e-6) {
            continue;
        }
        let own = m
            .node(&edge)
            .unwrap()
            .data()
            .tolerance()
            .map_or(0.0, |t| t.get());
        // A seam's own tolerance is the walls' fit target, not a width
        // that would hide a seam off its walls.
        assert!(own <= 1e-4 * 1.1, "a seam {thickness} thick carries {own}");
        seams += 1;
        for p in points {
            for d in off(p).into_iter().take(2) {
                assert!(
                    (d - thickness).abs() <= own + WALL_SLACK,
                    "a seam point {p:?} stands {d} off a loft face, {thickness} thick, \
                     edge tolerance {own}"
                );
            }
        }
    }
    assert!(seams > 0, "the walls meet in seams");

    let volume = ogeom_algo::volume_properties(&m, &shell, deflection, T)
        .unwrap()
        .mass;
    let moved: f64 = moved_faces
        .iter()
        .map(|f| {
            ogeom_algo::surface_properties(&m, f, deflection, T)
                .unwrap()
                .mass
        })
        .sum();
    volume / (thickness * moved)
}

/// Shelled half a millimetre and a tenth thick, inward, open at the top.
/// Both build valid, every wall stands its thickness off the loft, and
/// every seam the thickness off both faces it follows. A wall moved inward
/// loses area as it goes, so each holds a little less than its thickness
/// times the area it moved, and the loss is second order: five times
/// thinner, a fifth of the share lost.
#[test]
fn an_untwisted_loft_shells_open_at_its_circle() {
    let (thick, thin) = (held_share(0.5), held_share(0.1));
    let (lost_thick, lost_thin) = (1.0 - thick, 1.0 - thin);
    assert!(lost_thick > 0.0 && lost_thin > 0.0, "{thick} {thin}");
    let ratio = lost_thick / lost_thin;
    assert!(
        (4.5..=5.5).contains(&ratio),
        "{lost_thick} / {lost_thin} = {ratio}"
    );
}

/// A wall of two millimetres, past the twisted loft's radius of curvature
/// behind its corners, builds valid on the untwisted adapter, whose side
/// faces curve gently everywhere: every wall stands its thickness off the
/// loft and every seam the thickness off both faces it follows, as at the
/// thinner walls above.
#[test]
#[ignore = "heavy"]
fn an_untwisted_loft_shells_a_thick_wall() {
    let share = held_share(2.0);
    assert!(share > 0.0 && share < 1.0, "{share}");
}
