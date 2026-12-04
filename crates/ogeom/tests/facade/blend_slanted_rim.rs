//! Rounds along the rim of a drum cut by a slanted plane. The round's
//! boolean meets the rim edge where a section leaves it at a shallow
//! angle, over a stretch shorter than the reach of that angle, which
//! closes onto the one point where the rim pierces the face across.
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

/// The area a ball of radius `r` takes out of a corner whose faces meet at
/// the interior angle `theta`: the triangle between the corner and the two
/// contacts, less the ball's sector between them.
fn corner_section(r: f64, theta: f64) -> f64 {
    r * r * (1.0 / (theta / 2.0).tan() - (std::f64::consts::PI - theta) / 2.0)
}

/// A drum of radius 1.59 cut by a plane tilted 29.7 degrees, its rim
/// rounded at 0.0693. Where the round's sections leave the rim at a
/// shallow angle, each stretch they share with the rim closes onto one
/// point and is dropped; kept, it left the round's pieces unsewn and the
/// round refused.
///
/// The cap leans by the tilt, so along the rim the faces meet at between a
/// right angle less the tilt and a right angle plus it. The round takes at
/// most the section at the sharpest of those along the whole rim (no
/// longer than the circle of the cap's long axis), and at least the
/// section at the bluntest along a circle the round's width inside the
/// drum's.
#[test]
#[ignore = "heavy"]
fn a_rim_round_on_a_steeply_slanted_drum_takes_its_section_along_the_rim() {
    let mut model = Model::new();
    let g = Frame::new(
        Point::new(-0.5836130922743457, 2.320159200869721, 0.6842047241629827),
        Direction::new(
            Vector::new(0.18763450114831337, 0.9161856874854492, -0.3541145012925033),
            T,
        )
        .unwrap(),
        Direction::new(
            Vector::new(
                -0.9822389189900915,
                0.17501652714729274,
                -0.06764555599946953,
            ),
            T,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    let (radius, tilt, height): (f64, f64, f64) =
        (1.589659666980579, 0.5180887063032512, 8.484027462834256);
    let n = Vector::new(
        -0.19852229274939637,
        0.9798143751034347,
        -0.023509351802818212,
    );
    let p = Point::new(0.4629894428742847, 7.430532065779172, -1.2910031001841888);
    let ux = Vector::new(
        4.27891009054656e-19,
        -0.023986775651612766,
        -0.9997122759043421,
    );
    let size = 18.84266613075657;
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
    let wall = face_at(
        &model,
        &sharp,
        Point::new(0.15998647927106147, 3.183591779264499, 1.900165955694991),
    );
    let cap = face_at(&model, &sharp, p);
    let theirs = explore_unique(&model, &cap, ShapeType::Edge).unwrap();
    let rim: Vec<Shape> = explore_unique(&model, &wall, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| theirs.iter().any(|t| t.node() == e.node()))
        .collect();
    let r = 0.06933118043928806;
    let rounded = ogeom::fillet::BlendRequest::new()
        .round(rim, r)
        .build(&mut model, &sharp, T)
        .expect("a ball rolls round the whole rim");
    assert!(
        ogeom::algo::check(&model, &rounded.shape, T)
            .unwrap()
            .is_valid()
    );
    let volume = volume_properties(&model, &rounded.shape, chord, T)
        .unwrap()
        .mass;
    let taken = sharp_volume - volume;
    let right = std::f64::consts::FRAC_PI_2;
    let most = corner_section(r, right - tilt) * std::f64::consts::TAU * radius / tilt.cos();
    let least = corner_section(r, right + tilt) * std::f64::consts::TAU * (radius - r);
    assert!(
        taken > least && taken < most,
        "took {taken} of {sharp_volume}, against between {least} and {most}"
    );
}
