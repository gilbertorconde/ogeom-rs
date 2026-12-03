//! A face blend along the rim of a drum cut by a slanted plane, its wall
//! split just below the rim. The round's boolean meets the rim edge where
//! a section runs along it over a stretch shorter than the reach of the
//! shallow angle it leaves at, and must not close that stretch to nothing.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{PointDistance, make_box, make_cylinder, make_edge, volume_properties};
use ogeom::core::Tolerances;
use ogeom::geom::{Curve3d as _, PlaneSurface, SurfaceGeometry};
use ogeom::intersect::{IntersectOptions, SurfaceIntersection, intersect_surfaces};
use ogeom::math::{Direction, Frame, Plane, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The face of `solid` nearest `at`.
fn face_at(model: &Model, solid: &Shape, at: Point) -> Shape {
    explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .map(|f| {
            let d = PointDistance::of(model, &f, T)
                .unwrap()
                .nearest(at, T)
                .unwrap()
                .0;
            (d, f)
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// `face` of `solid` split along where the plane through `on` square to
/// `normal` crosses it.
fn split_by_plane(
    model: &mut Model,
    solid: &Shape,
    face: &Shape,
    on: Point,
    normal: Vector,
) -> Shape {
    let data = model.node(face).unwrap().data().as_face().unwrap();
    let surface = model.geometry().surface(data.surface).unwrap().clone();
    let plane: SurfaceGeometry = PlaneSurface::over(
        Plane::through(on, Direction::new(normal, T).unwrap()),
        (-200.0, 200.0),
        (-200.0, 200.0),
    )
    .unwrap()
    .into();
    let SurfaceIntersection::Along(curves) =
        intersect_surfaces(&plane, &surface, IntersectOptions::default(), T).unwrap()
    else {
        panic!("the plane misses the wall");
    };
    let edges: Vec<Shape> = curves
        .into_iter()
        .map(|c| {
            let range = c.curve.domain();
            make_edge(model, c.curve, range, T).unwrap().shape
        })
        .collect();
    ogeom::heal::split_face(
        model,
        solid,
        face,
        &edges,
        ogeom::heal::Projection::OnFace,
        T,
    )
    .unwrap()
    .shape
}

/// A drum of radius 2.67 tilted 6.8 degrees at its cap, its wall split
/// 0.062 below the rim, blended at 0.143 between the wall and the cap.
/// The round takes material from the sharp solid only, along the rim: a
/// result, if any, is a solid whose volume is short of the sharp one by
/// less than the round's whole section, r^2, along the rim's length. A
/// refusal is an answer too.
#[test]
#[ignore = "heavy"]
fn a_blend_at_a_split_slanted_rim_is_a_solid_or_a_refusal() {
    let mut model = Model::new();
    let g = Frame::new(
        Point::new(1.8787538431798954, -0.48982334015632567, 1.8042917006385162),
        Direction::new(
            Vector::new(
                -0.37977796639403183,
                -0.7695824207485445,
                0.5133338035980329,
            ),
            T,
        )
        .unwrap(),
        Direction::new(
            Vector::new(
                -3.889155895067124e-18,
                0.5549088687714084,
                0.8319111415042089,
            ),
            T,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    let (radius, tilt, height): (f64, f64, f64) =
        (2.670124819298944, 0.11904821437020217, 8.081619245580061);
    let n = Vector::new(-0.4860996908095393, -0.7186795114130741, 0.4971990048963649);
    let p = Point::new(-0.30961620123717504, -4.92433841291531, 4.76224191888547);
    let ux = Vector::new(-0.8739033645631937, 0.3997580309851111, -0.2765617943028947);
    let size = 22.762118522775836;
    let drum = make_cylinder(&mut model, g, radius, height, T)
        .unwrap()
        .shape;
    let uy = n.cross(ux);
    let lid = Frame::new(
        p - ux * (size / 2.0) - uy * (size / 2.0),
        Direction::new(n, T).unwrap(),
        Direction::new(ux, T).unwrap(),
        T,
    )
    .unwrap();
    let lid = make_box(&mut model, lid, (size, size, size), T)
        .unwrap()
        .shape;
    let sharp = ogeom::boolean::cut(&mut model, &drum, &lid, T)
        .unwrap()
        .shape;
    let chord = Deflection::with_chord(2e-4).unwrap();
    let sharp_volume = volume_properties(&model, &sharp, chord, T).unwrap().mass;
    let wall_point = Point::new(-0.5571660242930654, -0.7241229987431339, 0.6249000693841473);
    let wall = face_at(&model, &sharp, wall_point);
    let split = split_by_plane(&mut model, &sharp, &wall, p - n * 0.06216147494846527, n);
    let wall = face_at(&model, &split, wall_point);
    let cap = face_at(&model, &split, p);
    let r = 0.14341565475839446;
    let Ok(blended) = ogeom::fillet::blend_faces(&mut model, &split, &wall, &cap, r, T) else {
        return;
    };
    let rim = std::f64::consts::TAU * radius / tilt.cos();
    let volume = volume_properties(&model, &blended.shape, chord, T)
        .expect("a blend that returns a solid encloses a volume")
        .mass;
    let taken = sharp_volume - volume;
    assert!(
        taken > 0.0 && taken < r * r * rim,
        "took {taken} of {sharp_volume}, against at most {}",
        r * r * rim
    );
}
