//! Rounds along the rim of a drum cut by a slanted plane, and along the
//! foot of a leaning drum, where the round's boolean meets an edge at a
//! shallow angle: a section leaving the rim over a stretch shorter than
//! the reach of that angle, which closes onto the one point where the rim
//! pierces the face across, and a seat running beside a wall's split.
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
                .nearest(model, at, T)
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

/// A drum of radius 2.95 cut by a plane tilted 6.5 degrees, its wall split
/// 0.2018 below the rim, blended at 0.2277 between the wall below the
/// split and the cap. The ball touches the wall between 0.2033 and 0.2547
/// below the rim, so its contact runs just under the split for a stretch.
/// There the round's fitted surface, tangent to the wall along its seat,
/// bulges past the wall by a ten-thousandth and crosses it, a few
/// thousandths off the seat; that crossing is the seat itself, and kept as
/// a section of its own it left the round's pieces unsewn.
///
/// The round takes at most the corner's section at the sharpest angle the
/// faces meet at along the whole rim, and at least the section at the
/// bluntest along a circle the round's width inside the drum's.
#[test]
#[ignore = "heavy"]
fn a_blend_whose_seat_runs_just_under_a_wall_split_takes_its_section() {
    let mut model = Model::new();
    let g = Frame::new(
        Point::new(1.751926634907102, 1.2454364858456337, 1.5119683780145987),
        Direction::new(
            Vector::new(-0.6814302162327517, 0.42720720398699635, 0.5942616134890408),
            T,
        )
        .unwrap(),
        Direction::new(
            Vector::new(
                -0.7318830920338202,
                -0.3977573748562509,
                -0.5532957711228946,
            ),
            T,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    let (radius, tilt, height): (f64, f64, f64) =
        (2.9455303618840034, 0.1139591010454023, 7.447117243627305);
    let n = Vector::new(-0.5940146227319196, 0.4763822599735384, 0.6482334227445845);
    let p = Point::new(-1.7301726280469572, 3.4284595668527755, 4.548637250392998);
    let ux = Vector::new(
        1.8085449192538477e-17,
        0.8058052138280937,
        -0.5921806796641211,
    );
    let size = 23.229238691163317;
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
    let wall_point = Point::new(2.3083341641274533, -0.22813002494508638, 4.050700642843538);
    let wall = face_at(&model, &sharp, wall_point);
    let split = split_by_plane(&mut model, &sharp, &wall, p - n * 0.20176661299539217, n);
    let wall = face_at(&model, &split, wall_point);
    let cap = face_at(&model, &split, p);
    let r = 0.2276562887854328;
    let blended = ogeom::fillet::blend_faces(&mut model, &split, &wall, &cap, r, T)
        .expect("a ball rolls round the whole rim below the split");
    assert!(
        ogeom::algo::check(&model, &blended.shape, T)
            .unwrap()
            .is_valid()
    );
    let volume = volume_properties(&model, &blended.shape, chord, T)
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

/// A drum of radius 2.95 leaning 23.2 degrees, sunk into a block, its wall
/// split 0.356 above the block's top, blended at 0.587 between the wall
/// above the split and the top. The ball's seat on the wall dips below the
/// split for a stretch, never more than five ten-thousandths, and meets it
/// again: the wall between the two is a lens thinner than the band the
/// boolean reads coincidence within, beside the seat, where the round
/// leaves the wall tangentially and holds nothing beyond it.
///
/// The round fills the corner between the wall and the top, whose faces
/// meet across the air at between a right angle less the lean and a right
/// angle plus it. It adds at least the bluntest corner's section round the
/// drum, and at most the sharpest's round the crease's ellipse widened by
/// the round's reach across the top.
#[test]
#[ignore = "heavy"]
fn a_blend_whose_seat_dips_under_a_wall_split_fills_its_section() {
    let mut model = Model::new();
    let g = Frame::new(
        Point::new(1.44122297267967, 0.41681078986268894, -0.6588444133766647),
        Direction::new(
            Vector::new(0.035520983696246865, 0.5831296356021347, 0.8116021733582116),
            T,
        )
        .unwrap(),
        Direction::new(
            Vector::new(
                -0.9993689307344166,
                0.020726418084460543,
                0.02884711209353863,
            ),
            T,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    let (side, base) = (23.706634814988035, 4.026247721892493);
    let (radius, lean) = (2.951105802498006, 0.4053747740872019);
    let (sunk, rise) = (1.5929050149300694, 5.180172125867482);
    let foot = Point::new(-10.905207158747775, -7.061946692500477, 10.215806345905525);
    let axis = Vector::new(-0.3588028057475259, 0.5812000587021584, 0.7303882791723255);
    let e = Vector::new(
        -0.9334133846199675,
        -0.2234124935415033,
        -0.28076023782199744,
    );
    let block = make_box(&mut model, g, (side, side, base), T)
        .unwrap()
        .shape;
    let drum = Frame::new(
        foot - axis * sunk,
        Direction::new(axis, T).unwrap(),
        Direction::new(e, T).unwrap(),
        T,
    )
    .unwrap();
    let drum = make_cylinder(&mut model, drum, radius, sunk + rise, T)
        .unwrap()
        .shape;
    let sharp = ogeom::boolean::fuse(&mut model, &block, &drum, T)
        .unwrap()
        .shape;
    let chord = Deflection::with_chord(2e-4).unwrap();
    let sharp_volume = volume_properties(&model, &sharp, chord, T).unwrap().mass;
    let wall_point = Point::new(-11.245816628284818, -6.478766355313993, 15.258304598104667);
    let top_point = Point::new(0.39965553804777, 1.826577537817431, 3.334698923658247);
    let up = g.z().vector();
    let wall = face_at(&model, &sharp, wall_point);
    let split = split_by_plane(
        &mut model,
        &sharp,
        &wall,
        foot + up * 0.35575563307643426,
        up,
    );
    let wall = face_at(&model, &split, wall_point);
    let top = face_at(&model, &split, top_point);
    let r = 0.5866985210126209;
    let blended = ogeom::fillet::blend_faces(&mut model, &split, &wall, &top, r, T)
        .expect("a ball rolls round the whole foot above the split");
    assert!(
        ogeom::algo::check(&model, &blended.shape, T)
            .unwrap()
            .is_valid()
    );
    let volume = volume_properties(&model, &blended.shape, chord, T)
        .unwrap()
        .mass;
    let added = volume - sharp_volume;
    let right = std::f64::consts::FRAC_PI_2;
    let reach = r / ((right - lean) / 2.0).tan();
    let most =
        corner_section(r, right - lean) * std::f64::consts::TAU * (radius / lean.cos() + reach);
    let least = corner_section(r, right + lean) * std::f64::consts::TAU * radius;
    assert!(
        added > least && added < most,
        "added {added} to {sharp_volume}, against between {least} and {most}"
    );
}

/// A drum of radius 3.54 cut 30 degrees aslant, its rim rounded at 0.317,
/// then blended between its wall and its cap at 1.643. A convex round of
/// the larger ball along the same crease takes everything the smaller
/// took and more, so the blend over the rounded rim is the blend of the
/// sharp drum: the same volume. Over the rounded rim, the wall's top edge
/// is the old round's closed contact, two edges stopping either side of a
/// vertex that holds both ends, and the new round's boundary crosses it
/// within a millimetre of that vertex.
#[test]
#[ignore = "heavy"]
fn a_blend_over_a_smaller_rim_round_is_the_blend_of_the_sharp_rim() {
    let mut model = Model::new();
    let g = Frame::new(
        Point::new(
            1.725_622_558_915_966_4,
            -2.253_295_697_558_13,
            1.698_118_310_522_256,
        ),
        Direction::new(
            Vector::new(
                0.666_478_073_590_951_6,
                -0.506_945_533_719_807,
                0.546_638_091_669_464_9,
            ),
            T,
        )
        .unwrap(),
        Direction::new(
            Vector::new(
                -2.968_885_366_799_571_3e-17,
                0.733_226_063_846_191_7,
                0.679_984_955_198_731_1,
            ),
            T,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    let (radius, height) = (3.538_168_862_377_567_3, 11.275_502_305_516_113);
    let n = Vector::new(
        0.238_916_853_216_742_77,
        -0.490_177_222_444_025_84,
        0.838_239_242_606_828_5,
    );
    let ux = Vector::new(
        -9.248_074_938_414_117e-18,
        0.863_238_607_957_757_9,
        0.504_796_103_125_957_6,
    );
    let p = Point::new(
        6.545_544_711_383_487,
        -5.919_489_837_907_628,
        5.651_366_214_424_485,
    );
    let size = 29.428_177_755_026_383;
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
    let wall_point = Point::new(
        -0.339_675_919_010_319_57,
        -5.044_409_731_097_671,
        2.542_430_780_850_732,
    );
    let (rho, r) = (0.316_869_858_829_337_55, 1.643_036_823_305_950_2);
    let wall = face_at(&model, &sharp, wall_point);
    let cap = face_at(&model, &sharp, p);
    let rim: Vec<Shape> = {
        let of_cap = explore_unique(&model, &cap, ShapeType::Edge).unwrap();
        explore_unique(&model, &wall, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| of_cap.iter().any(|c| c.node() == e.node()))
            .collect()
    };
    let rounded = ogeom::fillet::BlendRequest::new()
        .round(rim, rho)
        .build(&mut model, &sharp, T)
        .unwrap()
        .shape;

    let chord = Deflection::with_chord(2e-4).unwrap();
    let mut blended_volume = |solid: &Shape| {
        let wall = face_at(&model, solid, wall_point);
        let cap = face_at(&model, solid, p);
        let blended = ogeom::fillet::blend_faces(&mut model, solid, &wall, &cap, r, T)
            .unwrap()
            .shape;
        assert!(ogeom::algo::check(&model, &blended, T).unwrap().is_valid());
        volume_properties(&model, &blended, chord, T).unwrap().mass
    };
    let from_sharp = blended_volume(&sharp);
    let from_rounded = blended_volume(&rounded);
    assert!(
        (from_rounded - from_sharp).abs() < 1e-7 * from_sharp,
        "over the rounded rim {from_rounded}, over the sharp {from_sharp}"
    );
}
