//! Distances to faces the trimming rings' band of a thousandth of a
//! millimetre covers: a ball a fraction of a micrometre across, the sides
//! of a plate a tenth of a micrometre thick, a pin as thin, and a spline
//! patch whose normals are refused; and to feet in that band on larger
//! faces, beside an edge stating a loose tolerance and on a rim. Every
//! reader (the signed and unsigned distance, the nearest point, the
//! distance between shapes) reads each face's own foot, held to the closed
//! form, or refuses by name.
#![allow(clippy::unwrap_used, reason = "test code")]

use ogeom_algo::distance::{DistanceOptions, ShapeFeature, to_shape};
use ogeom_core::{OgeomError, Tolerances};
use ogeom_geom::{BSplineSurface, Surface as _};
use ogeom_intersect::ExtremaOptions;
use ogeom_math::{ControlGrid, Frame, KnotVector, Point};
use ogeom_topo::{Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// The distance each reader gives from `p` to `shape`, signed where
/// `signed`, and the closest point the nearest-point reader gives.
struct Read {
    signed: f64,
    unsigned: f64,
    face: bool,
    nearest: (f64, Point),
    between: f64,
}

fn read(model: &mut Model, shape: &Shape, p: Point, signed: bool) -> Read {
    let closest = |signed: bool| {
        let options = DistanceOptions {
            signed,
            ..DistanceOptions::default()
        };
        to_shape(model, shape, &[p], None, &options, T).unwrap()[0]
            .clone()
            .unwrap()
    };
    let signed = closest(signed);
    let unsigned = closest(false);
    let nearest = ogeom_algo::PointDistance::of(model, shape, T)
        .unwrap()
        .nearest(model, p, T)
        .unwrap();
    let vertex = ogeom_algo::make_vertex(model, p).shape;
    let between =
        ogeom_algo::distance_between_shapes(model, &vertex, shape, ExtremaOptions::default(), T)
            .unwrap()
            .distance;
    Read {
        signed: signed.distance,
        unsigned: unsigned.distance,
        face: matches!(signed.feature, ShapeFeature::Face(_)),
        nearest,
        between,
    }
}

/// Every reader holds `want` (signed, of the point `p` whose nearest point
/// on the shape is `foot`) to `within`.
fn holds(read: &Read, want: f64, foot: Point, within: f64, what: &str) {
    assert!(
        (read.signed - want).abs() <= within,
        "{what}: signed {} for {want}",
        read.signed
    );
    assert!(read.face, "{what}: not read on a face");
    for (reader, got) in [
        ("unsigned", read.unsigned),
        ("nearest", read.nearest.0),
        ("between", read.between),
    ] {
        assert!(
            (got - want.abs()).abs() <= within,
            "{what}: {reader} {got} for {}",
            want.abs()
        );
    }
    assert!(
        read.nearest.1.distance(foot) <= within,
        "{what}: nearest point {:?} for {foot:?}",
        read.nearest.1
    );
}

/// A ball of radius 1.5e-4 or 1.5e-5 about the origin, points at `k r`
/// along a direction clear of its seam: each reads `(k - 1) r`, signed,
/// at the point `r` along that direction, on the ball's face.
#[test]
fn a_tiny_ball_is_read_on_its_face_in_every_reader() {
    let direction = (0.6, 0.48, 0.64);
    for r in [1.5e-4, 1.5e-5] {
        let mut model = Model::new();
        let ball = ogeom_algo::make_sphere(&mut model, Frame::WORLD, r, T)
            .unwrap()
            .shape;
        let at = |s: f64| Point::new(direction.0 * s, direction.1 * s, direction.2 * s);
        for k in [0.5, 0.99, 1.01, 1.5] {
            let got = read(&mut model, &ball, at(k * r), true);
            holds(
                &got,
                (k - 1.0) * r,
                at(r),
                r * 1e-9,
                &format!("r {r}, k {k}"),
            );
        }
    }
}

/// A plate ten millimetres square and a tenth of a micrometre thick: its
/// four sides are strips that thin. Points over the middle of a side read
/// their height over it, out and in.
#[test]
fn the_strips_round_a_thin_plate_are_read_on_their_faces() {
    let w = 1e-4;
    let mut model = Model::new();
    let plate = ogeom_algo::make_box(&mut model, Frame::WORLD, (10.0, w, 10.0), T)
        .unwrap()
        .shape;
    for h in [-1e-5, 1e-5, 1e-4, 1e-3] {
        let got = read(&mut model, &plate, Point::new(-h, w / 2.0, 5.0), true);
        let foot = Point::new(0.0, w / 2.0, 5.0);
        holds(&got, h, foot, 1e-12, &format!("side x = 0, h {h}"));
        let got = read(&mut model, &plate, Point::new(5.0, w / 2.0, 10.0 + h), true);
        let foot = Point::new(5.0, w / 2.0, 10.0);
        holds(&got, h, foot, 1e-12, &format!("top, h {h}"));
    }
}

/// A pin of radius 1e-4, ten millimetres long: points in and out of its
/// side at mid-length read `(k - 1) r`, at the point `r` from the axis.
#[test]
fn a_thin_pin_s_side_is_read_on_its_face() {
    let r = 1e-4;
    let mut model = Model::new();
    let pin = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, r, 10.0, T)
        .unwrap()
        .shape;
    let (c, s) = (2.0_f64.cos(), 2.0_f64.sin());
    for k in [0.5, 1.5, 3.0] {
        let got = read(
            &mut model,
            &pin,
            Point::new(k * r * c, k * r * s, 5.0),
            true,
        );
        let foot = Point::new(r * c, r * s, 5.0);
        holds(&got, (k - 1.0) * r, foot, r * 1e-9, &format!("k {k}"));
    }
}

/// A flat bilinear patch 2e-4 across, as a face over its whole chart:
/// its tangents' cross product is below the confusion distance, so no
/// normal is read on it. The nearest point and the distance between shapes
/// read a point's height over its middle; the distance to the shape, which
/// reads its side off the normal, gives that height or refuses by name.
#[test]
fn a_tiny_patch_with_no_normal_is_read_or_refused() {
    let s = 2e-4;
    let corners = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(0.0, s, 0.0),
        Point::new(s, 0.0, 0.0),
        Point::new(s, s, 0.0),
    ];
    let grid = ControlGrid::new(corners.to_vec(), 2, 2).unwrap();
    let linear = KnotVector::clamped_uniform(1, 2).unwrap();
    let patch = BSplineSurface::new(linear.clone(), linear, &grid, T).unwrap();
    assert!(patch.normal_at(0.5, 0.5, T).is_err());
    let mut model = Model::new();
    let face = ogeom_algo::make_natural_face(&mut model, patch.into())
        .unwrap()
        .shape;
    let h = 1e-4;
    let (p, foot) = (
        Point::new(s / 2.0, s / 2.0, h),
        Point::new(s / 2.0, s / 2.0, 0.0),
    );
    let (d, q) = ogeom_algo::PointDistance::of(&model, &face, T)
        .unwrap()
        .nearest(&model, p, T)
        .unwrap();
    assert!(
        (d - h).abs() <= 1e-12 && q.distance(foot) <= 1e-12,
        "{d} at {q:?}"
    );
    let vertex = ogeom_algo::make_vertex(&mut model, p).shape;
    let between =
        ogeom_algo::distance_between_shapes(&model, &vertex, &face, ExtremaOptions::default(), T)
            .unwrap();
    assert!(
        (between.distance - h).abs() <= 1e-12,
        "{}",
        between.distance
    );
    let options = DistanceOptions {
        signed: false,
        ..DistanceOptions::default()
    };
    match to_shape(&model, &face, &[p], None, &options, T) {
        Ok(found) => {
            let got = found[0].as_ref().map(|c| c.distance);
            assert!(got.is_some_and(|d| (d - h).abs() <= 1e-12), "{got:?}");
        }
        Err(OgeomError::NotDone(_)) => {}
        Err(other) => panic!("{other}"),
    }
}

/// A box ten millimetres on a side whose edges and vertices state a
/// tolerance of a hundredth of a millimetre. A point 2e-4 over one face and
/// 3e-4 over its neighbour, beside the edge they share, reads its height
/// over the first, not the edge's 3.6e-4: the edges' tolerance does not
/// let a face's foot that much nearer go unplaced.
#[test]
fn a_foot_beside_a_loose_edge_is_placed_in_every_reader() {
    let mut model = Model::new();
    let cube = ogeom_algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    model
        .widen(&cube, ogeom_core::Tolerance::new(1e-2).unwrap())
        .unwrap();
    let got = read(&mut model, &cube, Point::new(5.0, 2e-4, 3e-4), false);
    let foot = Point::new(5.0, 0.0, 3e-4);
    holds(&got, 2e-4, foot, 1e-12, "beside the edge y = z = 0");
}

/// A cylinder of radius 5 standing on the plane of a ball's centre, 2 in
/// radius, whose centre is hypot(9, 3) from the axis: the nearest points
/// are on the cylinder's rim and the ball's equator, hypot(9, 3) - 7 apart.
/// The cylinder's side reaches its nearest point on its edge, in the band
/// of its trim.
#[test]
fn a_rim_and_a_ball_beside_it_are_read_at_the_rim() {
    let mut model = Model::new();
    let frame = |x: f64, y: f64| {
        Frame::new(
            Point::new(x, y, -8.0),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap()
    };
    let drum = ogeom_algo::make_cylinder(&mut model, frame(15.0, 7.0), 5.0, 9.0, T)
        .unwrap()
        .shape;
    let ball = ogeom_algo::make_sphere(&mut model, frame(6.0, 10.0), 2.0, T)
        .unwrap()
        .shape;
    let found =
        ogeom_algo::distance_between_shapes(&model, &drum, &ball, ExtremaOptions::default(), T)
            .unwrap();
    let want = 9.0_f64.hypot(3.0) - 7.0;
    assert!(
        (found.distance - want).abs() <= 1e-9,
        "{} for {want}",
        found.distance
    );
}
