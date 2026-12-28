//! A second round asked over a loop of edges that runs along earlier
//! rounds: a box's upright edges rounded at `R`, then its bottom loop
//! (four straight edges and the four quarter arcs at the feet of the
//! upright rounds) rounded at `r` in a later call; and the concave
//! counterpart, a pocket's upright corners rounded at `R`, then its floor
//! loop.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, BlendSection};
use ogeom_geom::{Curve3d as _, SurfaceGeometry};
use ogeom_math::{Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The edges of `s` whose start, middle and end points all satisfy `keep`.
fn edges_where(m: &Model, s: &Shape, keep: impl Fn(&[Point; 3]) -> bool) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
            let at = |t: f64| c.point_at(t, T).unwrap();
            keep(&[at(a), at(0.5 * (a + b)), at(b)])
        })
        .collect()
}

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// The 40 x 30 x 20 box with its four upright edges rounded at `big`, then
/// its bottom loop rounded at `small` in a second call.
fn rounded_twice(m: &mut Model, big: f64, small: f64) -> ogeom_core::OgeomResult<Shape> {
    let b = ogeom_algo::make_box(m, Frame::WORLD, (40.0, 30.0, 20.0), T)
        .unwrap()
        .shape;
    let upright = edges_where(m, &b, |q| (q[0].z - q[2].z).abs() > 1.0);
    assert_eq!(upright.len(), 4);
    let f = BlendRequest::new()
        .round(upright, big)
        .build(m, &b, T)?
        .shape;
    let bottom = edges_where(m, &f, |q| q.iter().all(|p| p.z.abs() < 1e-9));
    assert_eq!(bottom.len(), 8);
    Ok(BlendRequest::new()
        .round(bottom, small)
        .build(m, &f, T)?
        .shape)
}

/// The volume by hand. Each upright round takes `R^2 (1 - pi/4)` per unit
/// of height. Along the bottom loop the round takes the corner region of
/// a square of side `r` less its quarter disc, of area
/// `A = r^2 (1 - pi/4)`, whose centroid stands
/// `x = r (5/6 - pi/4) / (1 - pi/4)` in from the walls. The straight edges
/// sweep it along their lengths; the four quarter arcs together turn it
/// once about the upright axes at radius `R - x` (Pappus).
fn by_hand(big: f64, small: f64) -> f64 {
    let (w, d, h) = (40.0, 30.0, 20.0);
    let upright = 4.0 * big * big * (1.0 - FRAC_PI_4) * h;
    let a = small * small * (1.0 - FRAC_PI_4);
    let x = small * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
    let straight = 2.0 * (w - 2.0 * big) + 2.0 * (d - 2.0 * big);
    w * d * h - upright - a * straight - 2.0 * PI * (big - x) * a
}

/// Rounds past half the earlier radius sweep a spindle-shaped torus over
/// the arcs, its tube wider than its spine circle; the patch the ball
/// rolls stays on the tube's outer side and closes the loop. Each radius
/// builds a valid solid with the hand-computed volume.
#[test]
fn a_bottom_loop_rounded_after_its_upright_edges_builds_past_half_their_radius() {
    for (big, small) in [(4.0, 2.0), (4.0, 2.5), (4.0, 3.5), (2.0, 1.25), (10.0, 6.0)] {
        let mut m = Model::new();
        let s = rounded_twice(&mut m, big, small)
            .unwrap_or_else(|e| panic!("R {big} then r {small}: {e}"));
        let diagnosis = ogeom_algo::check(&m, &s, T).unwrap();
        assert!(
            diagnosis.is_valid(),
            "R {big} then r {small}: {:?}",
            diagnosis.problems
        );
        let (got, want) = (volume(&m, &s), by_hand(big, small));
        assert!(
            (got - want).abs() < 1e-4 * want,
            "R {big} then r {small}: volume {got}, by hand {want}"
        );
    }
}

/// How many faces of `s` lie on planes, cylinders and spheres, and the
/// centre and radius of each sphere. Any other surface fails the test: the
/// rounds here are all closed forms.
fn faces_by_kind(m: &Model, s: &Shape) -> (usize, usize, Vec<(Point, f64)>) {
    let (mut planes, mut cylinders, mut spheres) = (0, 0, Vec::new());
    for f in explore_unique(m, s, ShapeType::Face).unwrap() {
        assert!(f.location().is_identity(), "a face placed off its surface");
        let data = m.node(&f).unwrap().data().as_face().unwrap();
        match m.geometry().surface(data.surface).unwrap() {
            SurfaceGeometry::Plane(_) => planes += 1,
            SurfaceGeometry::Cylinder(_) => cylinders += 1,
            SurfaceGeometry::Sphere(b) => spheres.push((b.sphere().centre(), b.sphere().radius())),
            other => panic!("a face on {other:?}"),
        }
    }
    (planes, cylinders, spheres)
}

/// The corner check shared by every route that builds these rounds: a
/// valid solid of the volume `want` (within 1e-6 of it: every face is a
/// closed form, and a ball on the wrong side, or a corner left open,
/// changes the volume by a share of `R^3`, far past that), its faces
/// `planes` planes, eight cylinders (four upright rounds, four straight
/// bands) and one sphere of radius `R` per corner, about the four
/// `centres`, each once.
fn closes_on_balls(
    what: &str,
    m: &Model,
    s: &Shape,
    want: f64,
    planes: usize,
    big: f64,
    centres: &[Point; 4],
) {
    let diagnosis = ogeom_algo::check(m, s, T).unwrap();
    assert!(diagnosis.is_valid(), "{what}: {:?}", diagnosis.problems);
    let got = volume(m, s);
    assert!(
        (got - want).abs() < 1e-6 * want,
        "{what}: volume {got}, by hand {want}"
    );
    let (p, c, spheres) = faces_by_kind(m, s);
    assert_eq!(
        (p, c, spheres.len()),
        (planes, 8, 4),
        "{what}: faces by kind"
    );
    for centre in centres {
        let on = spheres
            .iter()
            .filter(|(at, radius)| {
                at.distance(*centre) < T.confusion() && (radius - big).abs() < T.confusion()
            })
            .count();
        assert_eq!(on, 1, "{what}: one ball about {centre:?}");
    }
}

/// The rounds of `edges` at `radius`, asked as one radius or as a radius
/// per edge.
fn round(m: &mut Model, s: &Shape, edges: Vec<Shape>, radius: f64, per_edge: bool) -> Shape {
    let request = if per_edge {
        edges.into_iter().fold(BlendRequest::new(), |q, e| {
            q.edge(e, BlendSection::Round(radius))
        })
    } else {
        BlendRequest::new().round(edges, radius)
    };
    request
        .build(m, s, T)
        .unwrap_or_else(|e| panic!("radius {radius}: {e}"))
        .shape
}

/// At the earlier radius the ball over each quarter arc touches the floor
/// on the upright round's axis: the round there is the eighth of the
/// sphere of radius `R` about the point `R` up that axis, between the
/// planes through the axis at the arc's ends. Each corner takes the
/// quarter cylinder of radius `R` and height `R` less the quarter of the
/// lower half ball, `pi R^3 / 4 - pi R^3 / 6 = pi R^3 / 12`, and the
/// straight rounds take `R^2 (1 - pi/4)` per unit length. The same solid
/// comes of rounding the upright and bottom edges in one request.
#[test]
fn a_bottom_loop_rounded_at_its_upright_edges_radius_closes_on_eighths_of_a_ball() {
    for big in [4.0, 2.0, 10.0] {
        box_corners_close_on_balls(big, &[false]);
    }
}

/// The box's corners of [`a_bottom_loop_rounded_at_its_upright_edges_radius_closes_on_eighths_of_a_ball`]
/// at `big`, both calls asked as one radius or as a radius per edge
/// (`per_edge`), then both edge sets in one request.
fn box_corners_close_on_balls(big: f64, per_edge: &[bool]) {
    let (w, d, h) = (40.0, 30.0, 20.0);
    let section = big * big * (1.0 - FRAC_PI_4);
    let straight = 2.0 * (w - 2.0 * big) + 2.0 * (d - 2.0 * big);
    let want = w * d * h - 4.0 * section * h - section * straight - 4.0 * PI * big.powi(3) / 12.0;
    let centres = [
        (big, big),
        (w - big, big),
        (big, d - big),
        (w - big, d - big),
    ]
    .map(|(x, y)| Point::new(x, y, big));
    for &per_edge in per_edge {
        let mut m = Model::new();
        let b = ogeom_algo::make_box(&mut m, Frame::WORLD, (w, d, h), T)
            .unwrap()
            .shape;
        let upright = edges_where(&m, &b, |q| (q[0].z - q[2].z).abs() > 1.0);
        let f = round(&mut m, &b, upright, big, per_edge);
        let bottom = edges_where(&m, &f, |q| q.iter().all(|p| p.z.abs() < 1e-9));
        assert_eq!(bottom.len(), 8);
        let s = round(&mut m, &f, bottom, big, per_edge);
        let what = format!("R {big} twice, per edge {per_edge}");
        closes_on_balls(&what, &m, &s, want, 6, big, &centres);
    }
    let mut m = Model::new();
    let b = ogeom_algo::make_box(&mut m, Frame::WORLD, (w, d, h), T)
        .unwrap()
        .shape;
    let both = edges_where(&m, &b, |q| {
        (q[0].z - q[2].z).abs() > 1.0 || q.iter().all(|p| p.z.abs() < 1e-9)
    });
    let s = round(&mut m, &b, both, big, false);
    closes_on_balls(&format!("R {big} at once"), &m, &s, want, 6, big, &centres);
}

/// The 60 x 40 x 20 block less the 30 x 20 pocket 8 deep, its corner at
/// (15, 10) and its floor at height 12, and that pocket's upright edges
/// and floor loop picked out on `s`.
fn pocket(m: &mut Model) -> Shape {
    let block = ogeom_algo::make_box(m, Frame::WORLD, (60.0, 40.0, 20.0), T)
        .unwrap()
        .shape;
    let at = Frame::new(
        Point::new(15.0, 10.0, 12.0),
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap();
    let cavity = ogeom_algo::make_box(m, at, (30.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    ogeom_bool::cut(m, &block, &cavity, T).unwrap().shape
}

fn in_pocket(q: &[Point; 3]) -> bool {
    q.iter()
        .all(|p| p.x > 14.9 && p.x < 45.1 && p.y > 9.9 && p.y < 30.1 && p.z > 11.9)
}

fn pocket_uprights(m: &Model, s: &Shape) -> Vec<Shape> {
    edges_where(m, s, |q| in_pocket(q) && (q[0].z - q[2].z).abs() > 1.0)
}

fn pocket_floor(m: &Model, s: &Shape) -> Vec<Shape> {
    edges_where(m, s, |q| {
        in_pocket(q) && q.iter().all(|p| (p.z - 12.0).abs() < 1e-9)
    })
}

/// The concave counterpart: a pocket's upright corners rounded at `R`,
/// then its floor loop at `R`. Over each corner's quarter arc the ball
/// rolls in the pocket touching the floor on the corner round's axis, the
/// fill there the eighth of a ball's square box less the ball: the same
/// section as the convex corner's, `R^2 (1 - pi/4)`, turned a quarter about
/// the axis, `pi R^3 / 12` by Pappus. The uprights fill `R^2 (1 - pi/4)` per
/// unit of the pocket's depth, the straight floor bands as much per unit of
/// length. One request of uprights and floor builds the same solid. At
/// `R = 5`, past half the pocket's depth, the cylinder about a floor band's
/// spine through its edge reaches above the block's top, which the fill
/// itself stays below.
#[test]
fn a_pocket_floor_rounded_at_its_rounded_corners_radius_closes_on_eighths_of_a_ball() {
    for big in [1.5, 5.0] {
        pocket_corners_close_on_balls(big, &[false]);
    }
}

/// The pocket's corners of [`a_pocket_floor_rounded_at_its_rounded_corners_radius_closes_on_eighths_of_a_ball`]
/// at `big`, both calls asked as one radius or as a radius per edge
/// (`per_edge`), then both edge sets in one request.
fn pocket_corners_close_on_balls(big: f64, per_edge: &[bool]) {
    let (w, d, depth) = (30.0, 20.0, 8.0);
    let section = big * big * (1.0 - FRAC_PI_4);
    let straight = 2.0 * (w - 2.0 * big) + 2.0 * (d - 2.0 * big);
    let want = 60.0 * 40.0 * 20.0 - w * d * depth
        + 4.0 * section * depth
        + section * straight
        + 4.0 * PI * big.powi(3) / 12.0;
    let centres = [
        (15.0 + big, 10.0 + big),
        (45.0 - big, 10.0 + big),
        (15.0 + big, 30.0 - big),
        (45.0 - big, 30.0 - big),
    ]
    .map(|(x, y)| Point::new(x, y, 12.0 + big));
    // Six planes outside, the floor and four walls in the pocket.
    let planes = 11;
    for &per_edge in per_edge {
        let mut m = Model::new();
        let p = pocket(&mut m);
        let uprights = pocket_uprights(&m, &p);
        assert_eq!(uprights.len(), 4);
        let f = round(&mut m, &p, uprights, big, per_edge);
        let floor = pocket_floor(&m, &f);
        assert_eq!(floor.len(), 8);
        let s = round(&mut m, &f, floor, big, per_edge);
        let what = format!("pocket R {big} twice, per edge {per_edge}");
        closes_on_balls(&what, &m, &s, want, planes, big, &centres);
    }
    let mut m = Model::new();
    let p = pocket(&mut m);
    let mut both = pocket_uprights(&m, &p);
    both.extend(pocket_floor(&m, &p));
    let s = round(&mut m, &p, both, big, false);
    let what = format!("pocket R {big} at once");
    closes_on_balls(&what, &m, &s, want, planes, big, &centres);
}

/// The corners of the two tests above with each edge asked its own radius,
/// and the pocket's at a radius past its depth's half and near its walls'
/// lengths.
#[test]
#[ignore = "heavy"]
fn the_corners_close_on_balls_with_a_radius_per_edge() {
    for big in [4.0, 2.0, 10.0] {
        box_corners_close_on_balls(big, &[true]);
    }
    for big in [1.5, 5.0] {
        pocket_corners_close_on_balls(big, &[true]);
    }
    pocket_corners_close_on_balls(6.0, &[false, true]);
}

/// A convex loop over earlier rounds asked wider than them: no ball of the
/// later radius fits inside the upright round's cylinder, so none touches
/// the top and that cylinder together along its arc. Refused by that name.
#[test]
fn a_top_loop_wider_than_the_upright_rounds_under_it_is_refused_by_name() {
    for (big, small) in [(5.0, 6.0), (3.0, 4.0)] {
        let mut m = Model::new();
        let b = ogeom_algo::make_box(&mut m, Frame::WORLD, (40.0, 30.0, 20.0), T)
            .unwrap()
            .shape;
        let upright = edges_where(&m, &b, |q| (q[0].z - q[2].z).abs() > 1.0);
        let f = round(&mut m, &b, upright, big, false);
        let top = edges_where(&m, &f, |q| q.iter().all(|p| (p.z - 20.0).abs() < 1e-9));
        assert_eq!(top.len(), 8);
        let refused = BlendRequest::new().round(top, small).build(&mut m, &f, T);
        let Err(ogeom_core::OgeomError::Construction(why)) = refused else {
            panic!("R {big} then r {small}: built or refused otherwise: {refused:?}");
        };
        let why = why.to_string();
        assert!(
            why.contains(&format!(
                "a round of radius {small} over an open arc of radius {big}"
            )) && why.contains("is wider than its wall"),
            "R {big} then r {small}: {why}"
        );
    }
}

/// A result that is either refused by name or a valid solid whose mesh
/// closes, of the volume `want` (to 1e-6 of it, as
/// [`closes_on_balls`]): a fill that reached past the solid's material
/// adds to the volume.
fn sound_or_refused(
    what: &str,
    m: &Model,
    built: ogeom_core::OgeomResult<ogeom_algo::Built>,
    want: f64,
) {
    let s = match built {
        Ok(b) => b.shape,
        Err(ogeom_core::OgeomError::Construction(_)) => return,
        Err(e) => panic!("{what}: refused otherwise: {e}"),
    };
    let diagnosis = ogeom_algo::check(m, &s, T).unwrap();
    assert!(diagnosis.is_valid(), "{what}: {:?}", diagnosis.problems);
    let mesh = ogeom_algo::check_tessellation(m, &s, ogeom_mesh::Deflection::default(), T).unwrap();
    assert!(mesh.is_valid(), "{what}: {:?}", mesh.problems);
    let got = volume(m, &s);
    assert!(
        (got - want).abs() < 1e-6 * want,
        "{what}: volume {got}, by hand {want}"
    );
}

/// The fill over a pocket's rounded corners at `big` added to a block,
/// by the volume of [`pocket_corners_close_on_balls`].
fn pocket_fill(big: f64, (w, d, depth): (f64, f64, f64)) -> f64 {
    let section = big * big * (1.0 - FRAC_PI_4);
    let straight = 2.0 * (w - 2.0 * big) + 2.0 * (d - 2.0 * big);
    4.0 * section * depth + section * straight + 4.0 * PI * big.powi(3) / 12.0
}

/// A block whose walls round the 30 x 20 pocket, 8 deep, are `wall` thick;
/// the pocket's uprights rounded at `R`, less `bore` (a vertical hole of its
/// radius at its point in plan, between its two heights) where given, then
/// its floor loop rounded at `R`.
fn thin_walled(
    m: &mut Model,
    wall: f64,
    big: f64,
    bore: Option<(f64, f64, f64, (f64, f64))>,
) -> ogeom_core::OgeomResult<ogeom_algo::Built> {
    let block = ogeom_algo::make_box(
        m,
        Frame::WORLD,
        (30.0 + 2.0 * wall, 20.0 + 2.0 * wall, 20.0),
        T,
    )
    .unwrap()
    .shape;
    let at = Frame::new(
        Point::new(wall, wall, 12.0),
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap();
    let cavity = ogeom_algo::make_box(m, at, (30.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let p = ogeom_bool::cut(m, &block, &cavity, T).unwrap().shape;
    let inside = |q: &[Point; 3]| {
        q.iter().all(|p| {
            p.x > wall - 0.1
                && p.x < wall + 30.1
                && p.y > wall - 0.1
                && p.y < wall + 20.1
                && p.z > 11.9
        })
    };
    let corners = [0.0, 30.0].map(|x| [0.0, 20.0].map(|y| (wall + x, wall + y)));
    let uprights = edges_where(m, &p, |q| {
        (q[0].z - q[2].z).abs() > 1.0
            && corners.iter().flatten().any(|(x, y)| {
                q.iter()
                    .all(|p| (p.x - x).abs() < 1e-9 && (p.y - y).abs() < 1e-9)
            })
    });
    assert_eq!(uprights.len(), 4);
    let mut f = BlendRequest::new()
        .round(uprights, big)
        .build(m, &p, T)?
        .shape;
    if let Some((x, y, r, (z0, z1))) = bore {
        let hole = ogeom_algo::make_cylinder(
            m,
            Frame::new(
                Point::new(x, y, z0),
                ogeom_math::Direction::Z,
                ogeom_math::Direction::X,
                T,
            )
            .unwrap(),
            r,
            z1 - z0,
            T,
        )
        .unwrap()
        .shape;
        f = ogeom_bool::cut(m, &f, &hole, T).unwrap().shape;
    }
    let floor = edges_where(m, &f, |q| {
        inside(q) && q.iter().all(|p| (p.z - 12.0).abs() < 1e-9)
    });
    assert_eq!(floor.len(), 8);
    BlendRequest::new().round(floor, big).build(m, &f, T)
}

/// The fill over a pocket's corner arcs stands back into the corner's
/// material only as far as that material reaches: walls thinner than a
/// quarter of the radius are kept, or the request refused by name, never
/// filled past.
#[test]
fn a_pocket_floor_fill_keeps_to_thin_walls() {
    let big = 5.0;
    for wall in [2.0, 1.0, 0.7] {
        let mut m = Model::new();
        let built = thin_walled(&mut m, wall, big, None);
        let (w, d) = (30.0 + 2.0 * wall, 20.0 + 2.0 * wall);
        let want = w * d * 20.0 - 30.0 * 20.0 * 8.0 + pocket_fill(big, (30.0, 20.0, 8.0));
        sound_or_refused(&format!("wall {wall}"), &m, built, want);
    }
}

/// A pocket 19.7 deep in the 20 high block, its floor 0.3 thick, under a
/// fraction of the radius: its corners and floor loop at radius 5 build
/// as the deeper pocket's do, the fill's volume by
/// [`pocket_corners_close_on_balls`].
#[test]
fn a_thin_pocket_floor_rounds_at_its_rounded_corners_radius() {
    let (big, depth) = (5.0, 19.7);
    let mut m = Model::new();
    let block = ogeom_algo::make_box(&mut m, Frame::WORLD, (60.0, 40.0, 20.0), T)
        .unwrap()
        .shape;
    let floor = 20.0 - depth;
    let at = Frame::new(
        Point::new(15.0, 10.0, floor),
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap();
    let cavity = ogeom_algo::make_box(&mut m, at, (30.0, 20.0, depth + 2.0), T)
        .unwrap()
        .shape;
    let p = ogeom_bool::cut(&mut m, &block, &cavity, T).unwrap().shape;
    let inside = |q: &[Point; 3]| {
        q.iter()
            .all(|p| p.x > 14.9 && p.x < 45.1 && p.y > 9.9 && p.y < 30.1 && p.z > floor - 0.1)
    };
    let uprights = edges_where(&m, &p, |q| inside(q) && (q[0].z - q[2].z).abs() > 1.0);
    assert_eq!(uprights.len(), 4);
    let f = round(&mut m, &p, uprights, big, false);
    let loop_ = edges_where(&m, &f, |q| {
        inside(q) && q.iter().all(|p| (p.z - floor).abs() < 1e-9)
    });
    assert_eq!(loop_.len(), 8);
    let s = round(&mut m, &f, loop_, big, false);
    let want = 60.0 * 40.0 * 20.0 - 30.0 * 20.0 * depth + pocket_fill(big, (30.0, 20.0, depth));
    let diagnosis = ogeom_algo::check(&m, &s, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let got = volume(&m, &s);
    assert!(
        (got - want).abs() < 1e-6 * want,
        "volume {got}, by hand {want}"
    );
}

/// As [`a_pocket_floor_fill_keeps_to_thin_walls`], a bore of radius 2 in the
/// corner, its wall half a millimetre behind the corner round's on the line
/// through the round's axis at 45 degrees, is kept: through the block, and
/// blind from the top down to a millimetre above the floor, its end within
/// the height the floor's ball touches the corner round at.
#[test]
fn a_pocket_floor_fill_keeps_to_a_bore_behind_its_corner() {
    let (big, wall) = (5.0, 4.0);
    let (r, web) = (2.0, 0.5);
    let at = wall + big - (big + web + r) / 2.0_f64.sqrt();
    let (w, d) = (30.0 + 2.0 * wall, 20.0 + 2.0 * wall);
    for (z0, depth) in [(-1.0, 20.0), (13.0, 7.0)] {
        let mut m = Model::new();
        let built = thin_walled(&mut m, wall, big, Some((at, at, r, (z0, 21.0))));
        let want = w * d * 20.0 - 30.0 * 20.0 * 8.0 - PI * r * r * depth
            + pocket_fill(big, (30.0, 20.0, 8.0));
        sound_or_refused(&format!("bore from {z0}"), &m, built, want);
    }
}

/// The refusal of a top loop wider than its upright rounds reads the solid
/// where it is placed: the same box moved off the origin is refused in the
/// same words.
#[test]
fn a_placed_top_loop_wider_than_its_upright_rounds_is_refused_by_name() {
    let (big, small) = (3.0, 4.0);
    let mut m = Model::new();
    let b = ogeom_algo::make_box(&mut m, Frame::WORLD, (40.0, 30.0, 20.0), T)
        .unwrap()
        .shape;
    let upright = edges_where(&m, &b, |q| (q[0].z - q[2].z).abs() > 1.0);
    let f = round(&mut m, &b, upright, big, false);
    let datum = m.add_datum(ogeom_math::Transform::translation(ogeom_math::Vector::new(
        25.0, -12.0, 7.0,
    )));
    let f = f.located(ogeom_topo::Location::of(datum));
    let top = edges_where(&m, &f, |q| q.iter().all(|p| (p.z - 27.0).abs() < 1e-9));
    assert_eq!(top.len(), 8);
    let refused = BlendRequest::new().round(top, small).build(&mut m, &f, T);
    let Err(ogeom_core::OgeomError::Construction(why)) = refused else {
        panic!("built or refused otherwise: {refused:?}");
    };
    let why = why.to_string();
    assert!(
        why.contains(&format!(
            "a round of radius {small} over an open arc of radius {big}"
        )) && why.contains("is wider than its wall"),
        "{why}"
    );
}

/// The box of [`a_placed_top_loop_wider_than_its_upright_rounds_is_refused_by_name`]
/// with its upright rounds at `big`, placed by `place`, and its top loop
/// at height `top` there.
fn placed_top_loop(
    m: &mut Model,
    big: f64,
    place: ogeom_math::Transform,
    top: f64,
) -> (Shape, Vec<Shape>) {
    let b = ogeom_algo::make_box(m, Frame::WORLD, (40.0, 30.0, 20.0), T)
        .unwrap()
        .shape;
    let upright = edges_where(m, &b, |q| (q[0].z - q[2].z).abs() > 1.0);
    let f = round(m, &b, upright, big, false);
    let datum = m.add_datum(place);
    let f = f.located(ogeom_topo::Location::of(datum));
    let loop_ = edges_where(m, &f, |q| q.iter().all(|p| (p.z - top).abs() < 1e-9));
    assert_eq!(loop_.len(), 8);
    (f, loop_)
}

/// The refusal's words for a top loop of radius `small` over upright
/// rounds of radius `big`.
fn wider_than_wall(
    what: &str,
    refused: ogeom_core::OgeomResult<ogeom_algo::Built>,
    small: f64,
    big: f64,
) {
    let Err(ogeom_core::OgeomError::Construction(why)) = refused else {
        panic!("{what}: built or refused otherwise: {refused:?}");
    };
    let why = why.to_string();
    assert!(
        why.contains(&format!(
            "a round of radius {small} over an open arc of radius {big}"
        )) && why.contains("is wider than its wall"),
        "{what}: {why}"
    );
}

/// The same box scaled by a half and by two about the origin: its upright
/// rounds' radius scales with it, and so does its top loop's request. Read
/// on the edges' curves carried to their scaled parameters, the request is
/// refused in the same words at the scaled radii, and a refused placed
/// request leaves no more behind in the model than the same request on the
/// solid built in place.
#[test]
fn a_scaled_top_loop_wider_than_its_upright_rounds_is_refused_by_name() {
    let (big, small) = (3.0, 4.0);
    for factor in [0.5, 2.0] {
        let mut m = Model::new();
        let place = ogeom_math::Transform::scaling(Point::ORIGIN, factor, T).unwrap();
        let (f, top) = placed_top_loop(&mut m, big, place, 20.0 * factor);
        let before = m.node_count();
        let refused = BlendRequest::new()
            .round(top, small * factor)
            .build(&mut m, &f, T);
        let placed_growth = m.node_count() - before;
        wider_than_wall(
            &format!("scaled {factor}"),
            refused,
            small * factor,
            big * factor,
        );
        // The same request on the solid baked where it stands.
        let baked = ogeom_algo::baked_shape(&mut m, &f, T).unwrap().shape;
        let top = edges_where(&m, &baked, |q| {
            q.iter().all(|p| (p.z - 20.0 * factor).abs() < 1e-9)
        });
        let before = m.node_count();
        let refused = BlendRequest::new()
            .round(top, small * factor)
            .build(&mut m, &baked, T);
        let baked_growth = m.node_count() - before;
        wider_than_wall(
            &format!("baked {factor}"),
            refused,
            small * factor,
            big * factor,
        );
        assert!(
            placed_growth <= baked_growth,
            "scaled {factor}: the placed request left {placed_growth} nodes, the baked one \
             {baked_growth}"
        );
    }
}

/// The box of [`a_top_loop_wider_than_the_upright_rounds_under_it_is_refused_by_name`]
/// in a compound beside another box, and with a void inside it: refused in
/// the same words.
#[test]
fn a_top_loop_wider_than_its_upright_rounds_in_a_compound_or_round_a_void_is_refused_by_name() {
    let (big, small) = (3.0, 4.0);
    let rounded = |m: &mut Model| {
        let b = ogeom_algo::make_box(m, Frame::WORLD, (40.0, 30.0, 20.0), T)
            .unwrap()
            .shape;
        let upright = edges_where(m, &b, |q| (q[0].z - q[2].z).abs() > 1.0);
        round(m, &b, upright, big, false)
    };
    let top_of = |m: &Model, s: &Shape| {
        let top = edges_where(m, s, |q| {
            q.iter().all(|p| (p.z - 20.0).abs() < 1e-9 && p.x < 41.0)
        });
        assert_eq!(top.len(), 8);
        top
    };
    let mut m = Model::new();
    let f = rounded(&mut m);
    let at = Frame::new(
        Point::new(60.0, 0.0, 0.0),
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap();
    let other = ogeom_algo::make_box(&mut m, at, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let both = ogeom_algo::make_compound(&mut m, &[f, other])
        .unwrap()
        .shape;
    let top = top_of(&m, &both);
    let refused = BlendRequest::new()
        .round(top, small)
        .build(&mut m, &both, T);
    wider_than_wall("compound", refused, small, big);

    let mut m = Model::new();
    let f = rounded(&mut m);
    let at = Frame::new(
        Point::new(15.0, 10.0, 5.0),
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap();
    let void = ogeom_algo::make_box(&mut m, at, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let voided = ogeom_bool::cut(&mut m, &f, &void, T).unwrap().shape;
    assert_eq!(m.children_of(&voided).unwrap().len(), 2);
    let top = top_of(&m, &voided);
    let refused = BlendRequest::new()
        .round(top, small)
        .build(&mut m, &voided, T);
    wider_than_wall("voided", refused, small, big);
}

/// A pocket's floor loop asked wider than its rounded corners (5): the
/// ball rolling along the floor stops against both walls at each corner,
/// its centre `r` above the floor and from both walls, clear of the
/// corner's round. Each corner fills the `r` by `r` kite less the corner's
/// material, `r` tall, less the quarter of the ball's lower half:
/// `r (r^2 - (1 - pi/4) 25) - pi r^3 / 6`; each straight band runs between the
/// two balls' planes, `2 r` shorter than its wall. A hair wider than the
/// corners the ball passes the arcs' ends `sqrt(r^2 + d^2) - r` off, `d`
/// how far its feet stand past them, and the flat at its centre's height
/// pinches to that: from 1e-7 there down the loop is refused by name. So
/// is any arc asked alone, its walls' edges not asked with it.
#[test]
fn a_pocket_floor_loop_wider_than_its_corners_stops_the_ball() {
    let corner = 5.0_f64;
    for wider in [6.0, 5.5, 5.001, 5.00001, 5.000_000_1] {
        let mut m = Model::new();
        let p = pocket(&mut m);
        let uprights = pocket_uprights(&m, &p);
        let f = round(&mut m, &p, uprights, corner, false);
        let floor = pocket_floor(&m, &f);
        assert_eq!(floor.len(), 8);
        let arcs: Vec<Shape> = floor
            .iter()
            .filter(|e| {
                let (curve, _) = ogeom_algo::placed_edge_curve(&m, e, T).unwrap().unwrap();
                matches!(curve, ogeom_geom::Curve::Circle(_))
            })
            .cloned()
            .collect();
        assert_eq!(arcs.len(), 4);
        let mut requests = vec![BlendRequest::new().round([arcs[0].clone()], wider)];
        if wider - corner > 0.1 {
            let mut scratch = m.clone();
            let s = BlendRequest::new()
                .round(floor.clone(), wider)
                .build(&mut scratch, &f, T)
                .unwrap_or_else(|e| panic!("r {wider}: {e}"))
                .shape;
            let found = ogeom_algo::check(&scratch, &s, T).unwrap();
            assert!(found.is_valid(), "r {wider}: {found}");
            let r = wider;
            let section = r * r * (1.0 - FRAC_PI_4);
            let corner_material = corner * corner * (1.0 - FRAC_PI_4);
            let want = 60.0 * 40.0 * 20.0 - 30.0 * 20.0 * 8.0
                + 4.0 * corner_material * 8.0
                + section * 2.0f64.mul_add(20.0 - 2.0 * r, 2.0 * (30.0 - 2.0 * r))
                + 4.0 * r.mul_add(r * r - corner_material, -PI * r.powi(3) / 6.0);
            let got = volume(&scratch, &s);
            assert!(
                (got - want).abs() < 1e-6 * want,
                "r {wider}: volume {got}, by hand {want}"
            );
            let (_, _, spheres) = faces_by_kind(&scratch, &s);
            assert_eq!(spheres.len(), 4, "r {wider}");
        } else {
            requests.push(BlendRequest::new().round(floor.clone(), wider));
        }
        for request in requests {
            let mut scratch = m.clone();
            let got = request.build(&mut scratch, &f, T);
            let Err(e) = got else {
                panic!("r {wider}: built");
            };
            let e = e.to_string();
            assert!(
                e.contains("is wider than the corner's round: no ball of that radius fits")
                    || e.contains("the width of the flat at its centre's height"),
                "r {wider}: refused otherwise: {e}"
            );
        }
    }
}

/// A pocket's floor loop asked a little narrower than its rounded corners
/// (5): each corner's band is the torus band of the floor's section turned
/// a quarter about the corner round's axis, `r^2 (1 - pi/4)` in section,
/// its centroid `r (10 - 3 pi) / (3 (4 - pi))` off the wall toward the
/// axis, `pi / 2` times that section times its distance from the axis by
/// Pappus; the straight bands as much per unit of length. At the corners'
/// radius less the confusion distance it still closes so.
#[test]
fn a_pocket_floor_loop_narrower_than_its_corners_closes_on_their_tori() {
    let corner = 5.0_f64;
    for r in [corner - 1e-7, 4.999, 4.0] {
        let mut m = Model::new();
        let p = pocket(&mut m);
        let uprights = pocket_uprights(&m, &p);
        let f = round(&mut m, &p, uprights, corner, false);
        let floor = pocket_floor(&m, &f);
        let s = round(&mut m, &f, floor, r, false);
        let found = ogeom_algo::check(&m, &s, T).unwrap();
        assert!(found.is_valid(), "r {r}: {found}");
        let section = r * r * (1.0 - FRAC_PI_4);
        let centroid = r * 3.0_f64.mul_add(-PI, 10.0) / (3.0 * (4.0 - PI));
        let straight = 2.0 * 2.0_f64.mul_add(-corner, 30.0) + 2.0 * 2.0_f64.mul_add(-corner, 20.0);
        let want = 60.0 * 40.0 * 20.0 - 30.0 * 20.0 * 8.0
            + 4.0 * corner * corner * (1.0 - FRAC_PI_4) * 8.0
            + section * straight
            + 4.0 * section * FRAC_PI_2 * (corner - centroid);
        let got = volume(&m, &s);
        assert!(
            (got - want).abs() < 1e-9 * want,
            "r {r}: volume {got}, by hand {want}"
        );
    }
}

/// `s` placed mirrored in the plane `x = 0`.
fn mirrored(m: &mut Model, s: &Shape) -> Shape {
    let mirror = ogeom_math::Transform::plane_mirror(Point::ORIGIN, ogeom_math::Direction::X);
    let datum = m.add_datum(mirror);
    s.located(ogeom_topo::Location::of(datum))
}

/// The corners of the box's and the pocket's loops over their rounds, the
/// rounded solid mirrored before its loop is asked. A mirror leaves each
/// circle's frame left-handed, its parameter turning against the frame's
/// third axis: each corner's ball piece is turned the way its arc runs,
/// and the solid is the mirror image of the unmirrored one, of the same
/// volume and its balls about the mirrored centres.
#[test]
fn a_mirrored_loop_over_rounds_closes_on_eighths_of_a_ball() {
    let (w, d, h) = (40.0, 30.0, 20.0);
    for big in [5.0, 3.0] {
        let section = big * big * (1.0 - FRAC_PI_4);
        let straight = 2.0 * (w - 2.0 * big) + 2.0 * (d - 2.0 * big);
        let want =
            w * d * h - 4.0 * section * h - section * straight - 4.0 * PI * big.powi(3) / 12.0;
        let centres = [
            (big, big),
            (w - big, big),
            (big, d - big),
            (w - big, d - big),
        ]
        .map(|(x, y)| Point::new(-x, y, big));
        let mut m = Model::new();
        let b = ogeom_algo::make_box(&mut m, Frame::WORLD, (w, d, h), T)
            .unwrap()
            .shape;
        let upright = edges_where(&m, &b, |q| (q[0].z - q[2].z).abs() > 1.0);
        let f = round(&mut m, &b, upright, big, false);
        let f = mirrored(&mut m, &f);
        let bottom = edges_where(&m, &f, |q| q.iter().all(|p| p.z.abs() < 1e-9));
        assert_eq!(bottom.len(), 8);
        let s = round(&mut m, &f, bottom, big, false);
        closes_on_balls(
            &format!("mirrored box R {big}"),
            &m,
            &s,
            want,
            6,
            big,
            &centres,
        );
    }
    let big = 5.0_f64;
    let (pw, pd, depth) = (30.0, 20.0, 8.0);
    let section = big * big * (1.0 - FRAC_PI_4);
    let straight = 2.0 * (pw - 2.0 * big) + 2.0 * (pd - 2.0 * big);
    let want = 60.0 * 40.0 * 20.0 - pw * pd * depth
        + 4.0 * section * depth
        + section * straight
        + 4.0 * PI * big.powi(3) / 12.0;
    let centres = [
        (15.0 + big, 10.0 + big),
        (45.0 - big, 10.0 + big),
        (15.0 + big, 30.0 - big),
        (45.0 - big, 30.0 - big),
    ]
    .map(|(x, y)| Point::new(-x, y, 12.0 + big));
    let mut m = Model::new();
    let p = pocket(&mut m);
    let uprights = pocket_uprights(&m, &p);
    let f = round(&mut m, &p, uprights, big, false);
    let f = mirrored(&mut m, &f);
    let floor = edges_where(&m, &f, |q| {
        q.iter().all(|p| {
            p.x < -14.9 && p.x > -45.1 && p.y > 9.9 && p.y < 30.1 && (p.z - 12.0).abs() < 1e-9
        })
    });
    assert_eq!(floor.len(), 8);
    let s = round(&mut m, &f, floor, big, false);
    closes_on_balls("mirrored pocket R 5", &m, &s, want, 11, big, &centres);
}
