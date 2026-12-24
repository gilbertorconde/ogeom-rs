//! A pocket's floor loop rounded at its rounded corners' radius, the fill
//! over each corner arc fused on with a standoff reaching back into the
//! material behind the corner's wall. Most cases here put something of the
//! solid inside that standoff, or within the proofs' fit of it: walls,
//! webs and ledges thinner than the standoff by less than the fit, a
//! radius so small the fit is a large share of it. Each of those is
//! declined. The rest (walls past the
//! standoff, a triangle pocket, the pocket moved, turned, scaled or
//! mirrored) are built to their closed-form volume, the air behind the
//! corners still air.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_4, PI};
use ogeom_algo::Containment;
use ogeom_core::{OgeomResult, Tolerances};
use ogeom_fillet::BlendRequest;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point, Vector};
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

fn frame(at: Point) -> Frame {
    Frame::new(at, Direction::Z, Direction::X, T).unwrap()
}

/// The result refused with `refusal` where that is given, else a valid
/// solid whose mesh closes, of the volume `want` to a part in a billion
/// (the volume of planes, cylinders, spheres and tori is integrated
/// exactly, so this is rounding), with each of `air` outside it. A fill
/// fused past the material it stands on adds volume, or turns air in.
fn exact_or_refused(
    what: &str,
    m: &Model,
    built: OgeomResult<ogeom_algo::Built>,
    want: f64,
    air: &[Point],
    refusal: Option<&str>,
) {
    let s = match (built, refusal) {
        (Ok(b), None) => b.shape,
        (Ok(_), Some(why)) => panic!("{what}: built, where refused as {why:?}"),
        (Err(e), Some(why)) => {
            assert!(
                e.to_string().contains(why),
                "{what}: refused otherwise: {e}"
            );
            return;
        }
        (Err(e), None) => panic!("{what}: refused: {e}"),
    };
    let diagnosis = ogeom_algo::check(m, &s, T).unwrap();
    assert!(diagnosis.is_valid(), "{what}: {diagnosis}");
    let deflection = ogeom_mesh::Deflection::default();
    let mesh = ogeom_algo::check_tessellation(m, &s, deflection, T).unwrap();
    assert!(mesh.is_valid(), "{what}: {mesh}");
    let got = ogeom_algo::volume_properties(m, &s, deflection, T)
        .unwrap()
        .mass;
    assert!(
        (got - want).abs() < 1e-9 * want,
        "{what}: volume {got}, by hand {want}"
    );
    for p in air {
        let found = ogeom_algo::classify_in_solid_exact(m, &s, *p, T).unwrap();
        assert_eq!(found, Containment::Out, "{what}: at {p:?}");
    }
}

/// What the floor loop's round at `big` adds to a pocket of `w` by `d`
/// whose depth is past `big`, its four corners rounded at `big`: the
/// straight bands' section `R^2 (1 - pi/4)` along the walls between the
/// corners, and over the corners a ball's eighth less its cylinder, `pi
/// R^3 / 12` each (a turn of the arc fills `pi R^3 / 3`).
fn floor_fill(big: f64, (w, d): (f64, f64)) -> f64 {
    let section = big * big * (1.0 - FRAC_PI_4);
    section * (2.0 * (w - 2.0 * big) + 2.0 * (d - 2.0 * big)) + PI * big.powi(3) / 3.0
}

/// What rounding a pocket's four upright corners at `big` adds, over its
/// `depth`.
fn upright_fill(big: f64, depth: f64) -> f64 {
    4.0 * big * big * (1.0 - FRAC_PI_4) * depth
}

/// The refusal of a round no route builds.
const DECLINED: &str = "the blend engine builds no round of this kind here";

/// The block `size`, less a `w` by `d` pocket from `corner` (its floor's
/// corner) up through the block's top, its upright corners rounded at
/// `big`; less `extra` where given; its floor loop then asked at `big`.
fn rounded_pocket(
    m: &mut Model,
    size: (f64, f64, f64),
    corner: Point,
    (w, d): (f64, f64),
    big: f64,
    extra: Option<&dyn Fn(&mut Model) -> Shape>,
) -> OgeomResult<ogeom_algo::Built> {
    let f = pocket_uprights_rounded(m, size, corner, (w, d), big, extra);
    let near = 0.01 * big;
    let floor = edges_where(m, &f, |q| {
        q.iter().all(|p| {
            p.x > corner.x - near
                && p.x < corner.x + w + near
                && p.y > corner.y - near
                && p.y < corner.y + d + near
                && (p.z - corner.z).abs() < 1e-9 * big.max(1.0)
        })
    });
    assert_eq!(floor.len(), 8);
    BlendRequest::new().round(floor, big).build(m, &f, T)
}

/// [`rounded_pocket`]'s solid before its floor loop is asked.
fn pocket_uprights_rounded(
    m: &mut Model,
    size: (f64, f64, f64),
    corner: Point,
    (w, d): (f64, f64),
    big: f64,
    extra: Option<&dyn Fn(&mut Model) -> Shape>,
) -> Shape {
    let block = ogeom_algo::make_box(m, Frame::WORLD, size, T)
        .unwrap()
        .shape;
    let cavity = ogeom_algo::make_box(m, frame(corner), (w, d, size.2 - corner.z + 2.0), T)
        .unwrap()
        .shape;
    let p = ogeom_bool::cut(m, &block, &cavity, T).unwrap().shape;
    let near = 0.01 * big;
    let inside = |q: &[Point; 3]| {
        q.iter().all(|p| {
            p.x > corner.x - near
                && p.x < corner.x + w + near
                && p.y > corner.y - near
                && p.y < corner.y + d + near
                && p.z > corner.z - near
        })
    };
    let uprights = edges_where(m, &p, |q| {
        inside(q) && (q[0].z - q[2].z).abs() > 0.5 * (size.2 - corner.z)
    });
    assert_eq!(uprights.len(), 4);
    let mut f = BlendRequest::new()
        .round(uprights, big)
        .build(m, &p, T)
        .unwrap()
        .shape;
    if let Some(extra) = extra {
        let tool = extra(m);
        f = ogeom_bool::cut(m, &f, &tool, T).unwrap().shape;
    }
    f
}

/// A 30 by 20 pocket 8 deep in walls `wall` thick, at radius 5: walls a
/// little thinner than the standoff's quarter and twentieth of the radius,
/// by 1.9e-4, less than the fit of 2e-4. A standoff reaching back to within
/// 1.9e-4 of the block's outside is not taken: under a twentieth no
/// standoff fits and the round is declined; under a quarter the twentieth
/// is taken, and the point 1e-4 outside the block, behind the corner's
/// wall, stays air. So for a wall 1e-6 under the twentieth, less than a
/// hundredth of the fit: a standoff would stand 1e-6 outside the block.
#[test]
fn a_corner_fill_keeps_to_walls_thinner_than_its_standoff_by_less_than_the_fit() {
    let big = 5.0;
    for wall in [0.25 - 1.9e-4, 0.25 - 1e-6, 1.25 - 1.9e-4] {
        let mut m = Model::new();
        let (w, d) = (30.0 + 2.0 * wall, 20.0 + 2.0 * wall);
        let built = rounded_pocket(
            &mut m,
            (w, d, 20.0),
            Point::new(wall, wall, 12.0),
            (30.0, 20.0),
            big,
            None,
        );
        let want = w * d * 20.0 - 30.0 * 20.0 * 8.0
            + upright_fill(big, 8.0)
            + floor_fill(big, (30.0, 20.0));
        // Behind the corner at (wall + 5, wall + 5), just off the meridian
        // along -x, half the wall's contact height up.
        let air = [Point::new(-1e-4, wall + big - 0.01, 14.5)];
        let refusal = (wall < 0.25).then_some(DECLINED);
        exact_or_refused(&format!("wall {wall}"), &m, built, want, &air, refusal);
    }
}

/// At radius 0.006 the fit is a thirtieth of the radius: walls of 1e-4 and
/// 1.6e-4 round a pocket 0.036 by 0.024, 0.012 deep. The standoff's
/// twentieth of the radius is under twice the fit and its quarter is
/// thicker than the walls, so no standoff fits: the round is declined.
#[test]
fn a_corner_fill_at_a_small_radius_keeps_to_walls_under_the_fit() {
    let big = 0.006;
    let (pw, pd, depth) = (6.0 * big, 4.0 * big, 2.0 * big);
    for wall in [1e-4, 1.6e-4] {
        let mut m = Model::new();
        let size = (pw + 2.0 * wall, pd + 2.0 * wall, 2.0 * depth);
        let built = rounded_pocket(
            &mut m,
            size,
            Point::new(wall, wall, depth),
            (pw, pd),
            big,
            None,
        );
        let want = size.0 * size.1 * size.2 - pw * pd * depth
            + upright_fill(big, depth)
            + floor_fill(big, (pw, pd));
        let air = [Point::new(
            -0.5 * wall,
            wall + big - 0.05 * big,
            depth + 0.5 * big,
        )];
        exact_or_refused(
            &format!("wall {wall}"),
            &m,
            built,
            want,
            &air,
            Some(DECLINED),
        );
    }
}

/// A bore of radius 2 behind a corner of the 30 by 20 pocket in the 60 by
/// 40 block, on the line through the corner round's axis at 45 degrees,
/// its web to the corner's wall thinner than the standoff by 1.5e-4: under
/// a twentieth of the radius the round is declined; under a quarter the
/// twentieth is taken, and the bore's air next to the web stays air.
#[test]
fn a_corner_fill_keeps_to_a_bore_behind_a_web_thinner_than_its_standoff() {
    let (big, r) = (5.0, 2.0);
    let s = 0.5_f64.sqrt();
    for web in [0.25 - 1.5e-4, 1.25 - 1.5e-4] {
        let mut m = Model::new();
        let reach = big + web + r;
        let (cx, cy) = (20.0 - reach * s, 15.0 - reach * s);
        let bore = move |m: &mut Model| {
            ogeom_algo::make_cylinder(m, frame(Point::new(cx, cy, -1.0)), r, 22.0, T)
                .unwrap()
                .shape
        };
        let built = rounded_pocket(
            &mut m,
            (60.0, 40.0, 20.0),
            Point::new(15.0, 10.0, 12.0),
            (30.0, 20.0),
            big,
            Some(&bore),
        );
        let want = 60.0 * 40.0 * 20.0 - 30.0 * 20.0 * 8.0 - PI * r * r * 20.0
            + upright_fill(big, 8.0)
            + floor_fill(big, (30.0, 20.0));
        // In the bore, 1e-4 past its wall toward the corner.
        let at = big + web + 1e-4;
        let air = [Point::new(20.0 - at * s, 15.0 - at * s, 14.5)];
        let refusal = (web < 0.25).then_some(DECLINED);
        exact_or_refused(&format!("web {web}"), &m, built, want, &air, refusal);
    }
}

/// The block's top stepped down beside the pocket, at x below 14.9, to
/// 1.5e-4 under the height the corner's ball touches the wall at (the
/// standoff's top): the step's face enters every standoff, so the round is
/// declined.
#[test]
fn a_corner_fill_keeps_to_a_ledge_under_its_standoffs_top_by_less_than_the_fit() {
    let big = 5.0;
    let ledge = 12.0 + big - 1.5e-4;
    let step = move |m: &mut Model| {
        ogeom_algo::make_box(
            m,
            frame(Point::new(-1.0, -1.0, ledge)),
            (15.9, 42.0, 21.0 - ledge),
            T,
        )
        .unwrap()
        .shape
    };
    let mut m = Model::new();
    let built = rounded_pocket(
        &mut m,
        (60.0, 40.0, 20.0),
        Point::new(15.0, 10.0, 12.0),
        (30.0, 20.0),
        big,
        Some(&step),
    );
    let want = 60.0 * 40.0 * 20.0 - 30.0 * 20.0 * 8.0 - 14.9 * 40.0 * (20.0 - ledge)
        + upright_fill(big, 8.0)
        + floor_fill(big, (30.0, 20.0));
    // Over the step, 6 from the corner round's axis at (20, 15).
    let air = [Point::new(14.0, 14.5, ledge + 0.5e-4)];
    exact_or_refused("ledge", &m, built, want, &air, Some(DECLINED));
}

/// The 60 by 60 by 20 block less an equilateral triangle pocket 8 deep
/// from its floor at height 12, its sides `70 / sqrt 3` long and its
/// corner at (-10, 0); its three upright corners rounded at `big`, the one
/// at (-10, 0) about the axis through the origin.
fn triangle_pocket(m: &mut Model, big: f64) -> Shape {
    let side = 70.0 / 3.0_f64.sqrt();
    let block = ogeom_algo::make_box(
        m,
        frame(Point::new(-20.0, -30.0, 0.0)),
        (60.0, 60.0, 20.0),
        T,
    )
    .unwrap()
    .shape;
    let corners = [
        Point::new(-10.0, 0.0, 12.0),
        Point::new(25.0, -side / 2.0, 12.0),
        Point::new(25.0, side / 2.0, 12.0),
    ];
    let wire = ogeom_algo::make_polygon(m, &corners, true, T)
        .unwrap()
        .shape;
    let plane = ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(frame(corners[0])));
    let face = ogeom_algo::make_face(m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    let prism = ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, 10.0), T)
        .unwrap()
        .shape;
    let p = ogeom_bool::cut(m, &block, &prism, T).unwrap().shape;
    let uprights = edges_where(m, &p, |q| {
        q.iter().all(|p| p.z > 11.9 && p.x > -15.0 && p.x < 30.0) && (q[0].z - q[2].z).abs() > 5.0
    });
    assert_eq!(uprights.len(), 3);
    BlendRequest::new()
        .round(uprights, big)
        .build(m, &p, T)
        .unwrap()
        .shape
}

/// What the triangle pocket's floor loop at `big` adds: the straight bands
/// along its three sides between the corners' contacts, and over the three
/// corners of 60 degrees, a third of a turn each, a ball's share less its
/// cylinder's, `pi R^3 / 3` in all. With the pocket's area less its
/// rounded corners, each the kite of the corner and its round's contacts
/// less the round's sector.
fn triangle_fills(big: f64) -> (f64, f64) {
    let s3 = 3.0_f64.sqrt();
    let side = 70.0 / s3;
    let corner_fill = big * big * (s3 - PI / 3.0);
    let pocket = side * side * s3 / 4.0 - 3.0 * corner_fill;
    let fill =
        big * big * (1.0 - FRAC_PI_4) * 3.0 * (side - 2.0 * big * s3) + PI * big.powi(3) / 3.0;
    (pocket, fill)
}

/// The triangle pocket with nothing behind its corners: its floor loop
/// closes on its corners' balls, to the volume by hand.
#[test]
fn a_triangle_pocket_floor_closes_on_its_corners() {
    let big = 5.0;
    let mut m = Model::new();
    let f = triangle_pocket(&mut m, big);
    let floor = edges_where(&m, &f, |q| q.iter().all(|p| (p.z - 12.0).abs() < 1e-9));
    assert_eq!(floor.len(), 6);
    let built = BlendRequest::new().round(floor, big).build(&mut m, &f, T);
    let (pocket, fill) = triangle_fills(big);
    let want = 60.0 * 60.0 * 20.0 - pocket * 8.0 + fill;
    exact_or_refused("triangle", &m, built, want, &[], None);
}

/// Walls thinner than a quarter of the radius but past its twentieth by
/// more than the fit: the twentieth is taken and the loop closes, the
/// point 1e-4 outside the block behind a corner still air.
#[test]
fn a_corner_fill_keeps_to_walls_past_its_standoff() {
    walls_past_standoff(0.5);
}

/// [`a_corner_fill_keeps_to_walls_past_its_standoff`] in walls 1.2 and 1.3.
#[test]
#[ignore = "heavy"]
fn a_corner_fill_keeps_to_thicker_walls_past_its_standoff() {
    walls_past_standoff(1.2);
    walls_past_standoff(1.3);
}

fn walls_past_standoff(wall: f64) {
    let big = 5.0;
    let mut m = Model::new();
    let (w, d) = (30.0 + 2.0 * wall, 20.0 + 2.0 * wall);
    let built = rounded_pocket(
        &mut m,
        (w, d, 20.0),
        Point::new(wall, wall, 12.0),
        (30.0, 20.0),
        big,
        None,
    );
    let want =
        w * d * 20.0 - 30.0 * 20.0 * 8.0 + upright_fill(big, 8.0) + floor_fill(big, (30.0, 20.0));
    let air = [Point::new(-1e-4, wall + big - 0.01, 14.5)];
    exact_or_refused(&format!("wall {wall}"), &m, built, want, &air, None);
}

/// The 30 by 20 pocket in the 60 by 40 block turned before its floor loop
/// is asked: it closes as the pocket does.
#[test]
fn a_turned_pocket_floor_closes_as_the_pocket_does() {
    let turn = ogeom_math::Axis {
        location: Point::new(5.0, 5.0, 5.0),
        direction: Direction::new(Vector::new(1.0, 2.0, 3.0), T).unwrap(),
    };
    placed_closes(
        "turned",
        ogeom_math::Transform::rotation(turn, 37.0_f64.to_radians()),
        1.0,
    );
}

/// The pocket moved, scaled up and down, and mirrored: each copy closes as
/// the pocket does, its volume scaled by the cube of the scale.
#[test]
#[ignore = "heavy"]
fn a_placed_pocket_floor_closes_as_the_pocket_does() {
    use ogeom_math::Transform;
    placed_closes(
        "moved",
        Transform::translation(Vector::new(100.0, -50.0, 25.0)),
        1.0,
    );
    placed_closes(
        "doubled",
        Transform::scaling(Point::ORIGIN, 2.0, T).unwrap(),
        2.0,
    );
    placed_closes(
        "halved",
        Transform::scaling(Point::ORIGIN, 0.5, T).unwrap(),
        0.5,
    );
    placed_closes(
        "mirrored",
        Transform::plane_mirror(Point::ORIGIN, Direction::X),
        1.0,
    );
}

/// The pocket at radius 5, moved `by` (scaling by `scale`) before its
/// floor loop is asked at the radius scaled.
fn placed_closes(what: &str, by: ogeom_math::Transform, scale: f64) {
    let big = 5.0;
    let want = 60.0 * 40.0 * 20.0 - 30.0 * 20.0 * 8.0
        + upright_fill(big, 8.0)
        + floor_fill(big, (30.0, 20.0));
    let mut m = Model::new();
    let f = pocket_uprights_rounded(
        &mut m,
        (60.0, 40.0, 20.0),
        Point::new(15.0, 10.0, 12.0),
        (30.0, 20.0),
        big,
        None,
    );
    let moved = ogeom_algo::transformed(&mut m, &f, by).unwrap().shape;
    let at = by.apply(Point::new(30.0, 20.0, 12.0));
    let up = by.apply_direction(Direction::Z, T).unwrap().vector();
    let floor = edges_where(&m, &moved, |q| {
        q.iter().all(|p| (*p - at).dot(up).abs() < 1e-9 * scale)
    });
    assert_eq!(floor.len(), 8, "{what}");
    let built = BlendRequest::new()
        .round(floor, big * scale)
        .build(&mut m, &moved, T);
    exact_or_refused(what, &m, built, want * scale.powi(3), &[], None);
}
