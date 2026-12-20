//! Guided lofts that leave their first section, or reach their last,
//! along a condition, measured against closed forms.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{
    make_box, make_cone, make_cylinder, make_edge, make_face, make_polygon, make_prism,
    make_sphere, make_torus, make_wire_welded, volume_properties,
};
use ogeom::boolean::cut;
use ogeom::core::Tolerances;
use ogeom::geom::{
    BSplineCurve, BSplineSurface, CircleCurve, Curve, Curve3d as _, PlaneSurface, Surface as _,
    SurfaceGeometry, Transformable as _, project_on_surface,
};
use ogeom::math::{
    Circle, Direction, Frame, KnotVector, Plane, Point, Transform, Vector, Weighted,
};
use ogeom::mesh::Deflection;
use ogeom::offset::{
    LoftContact, LoftEnd, make_guided_loft_solid_with_contacts,
    make_guided_loft_surface_with_contacts,
};
use ogeom::topo::{Location, Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();
const PI: f64 = core::f64::consts::PI;
const FREE: LoftContact = LoftContact::End(LoftEnd::Free);
const SQUARE: LoftContact = LoftContact::End(LoftEnd::Normal(1.0));

/// A full circle of `radius` about the `z` axis at height `z`.
fn circle(model: &mut Model, radius: f64, z: f64) -> Shape {
    circle_at(model, Point::new(0.0, 0.0, z), radius)
}

/// A full circle of `radius` in a level plane about `centre`.
fn circle_at(model: &mut Model, centre: Point, radius: f64) -> Shape {
    let frame = Frame::new(centre, Direction::Z, Direction::X, T).unwrap();
    let circle = Circle::new(frame, radius, T).unwrap();
    make_edge(model, CircleCurve::new(circle).into(), (0.0, 2.0 * PI), T)
        .unwrap()
        .shape
}

/// A closed square over `[lo, hi]^2` at height `z`.
fn square(model: &mut Model, lo: f64, hi: f64, z: f64) -> Shape {
    let corners = [
        Point::new(lo, lo, z),
        Point::new(hi, lo, z),
        Point::new(hi, hi, z),
        Point::new(lo, hi, z),
    ];
    make_polygon(model, &corners, true, T).unwrap().shape
}

/// The Bezier curve through `points` as its control points, and its edge.
fn bezier(model: &mut Model, points: &[Point]) -> (BSplineCurve, Shape) {
    let degree = points.len() - 1;
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    let curve =
        BSplineCurve::new(KnotVector::new(knots, degree).unwrap(), points.to_vec(), T).unwrap();
    let edge = make_edge(model, Curve::BSpline(curve.clone()), (0.0, 1.0), T)
        .unwrap()
        .shape;
    (curve, edge)
}

/// `profile`'s points turned about the `z` axis by `angle`.
fn turned(profile: &[Point], angle: f64) -> Vec<Point> {
    let (s, c) = angle.sin_cos();
    profile
        .iter()
        .map(|p| Point::new(c * p.x - s * p.y, s * p.x + c * p.y, p.z))
        .collect()
}

/// Four guides, `profile` turned to each quarter about the `z` axis, a
/// little off the section's seam, with their curves.
fn four(model: &mut Model, profile: &[Point]) -> (Vec<BSplineCurve>, Vec<Shape>) {
    (0..4)
        .map(|q| bezier(model, &turned(profile, 0.3 + f64::from(q) * PI / 2.0)))
        .unzip()
}

/// The loft's B-spline walls.
fn walls(model: &Model, shape: &Shape) -> Vec<BSplineSurface> {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter_map(|f| {
            let NodeData::Face(d) = model.node(&f).unwrap().data() else {
                return None;
            };
            match model.geometry().surface(d.surface) {
                Some(SurfaceGeometry::BSpline(s)) => Some(s.clone()),
                _ => None,
            }
        })
        .collect()
}

/// The skin's point and slope across its sections at 97 points along its
/// first (`at_end` false) or last section.
fn slopes(skin: &BSplineSurface, at_end: bool) -> Vec<(Point, Vector)> {
    let ((u0, u1), (v0, v1)) = skin.domain();
    let v = if at_end { v1 } else { v0 };
    (0..=96)
        .map(|i| {
            let u = u0 + (u1 - u0) * f64::from(i) / 96.0;
            (
                skin.point_at(u, v, T).unwrap(),
                skin.d1_at(u, v, T).unwrap().1,
            )
        })
        .collect()
}

/// The largest angle between each slope and `wanted` at its point.
fn worst_turn(read: &[(Point, Vector)], wanted: impl Fn(Point) -> Vector) -> f64 {
    read.iter()
        .map(|(p, d)| {
            let w = wanted(*p);
            d.cross(w).magnitude().atan2(d.dot(w))
        })
        .fold(0.0, f64::max)
}

/// How far the guide's points stray from the nearest of `walls`.
fn guide_off(walls: &[BSplineSurface], guide: &BSplineCurve) -> f64 {
    (0..=48)
        .map(|i| {
            let p = guide.point_at(f64::from(i) / 48.0, T).unwrap();
            walls
                .iter()
                .map(|w| {
                    project_on_surface(&SurfaceGeometry::BSpline(w.clone()), p, 24, T)
                        .unwrap()
                        .distance
                })
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max)
}

#[test]
fn circles_held_square_along_straight_guides_loft_the_cylinder() {
    // Every column leaves each circle straight up, the guides are the
    // cylinder's own rulings, and the skin is the cylinder: its volume
    // pi r^2 h, each point at the radius.
    let mut model = Model::new();
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 1.0, 2.0)];
    let (_, guides) = four(
        &mut model,
        &[Point::new(1.0, 0.0, 0.0), Point::new(1.0, 0.0, 2.0)],
    );
    let solid =
        make_guided_loft_solid_with_contacts(&mut model, &sections, &guides, &SQUARE, &SQUARE, T)
            .unwrap()
            .shape;
    let volume = volume_properties(
        &model,
        &solid,
        Deflection {
            chord: 1e-3,
            ..Deflection::default()
        },
        T,
    )
    .unwrap()
    .mass;
    assert!((volume - 2.0 * PI).abs() <= 1e-9 * 2.0 * PI, "{volume}");
    let skin = &walls(&model, &solid)[0];
    let ((u0, u1), (v0, v1)) = skin.domain();
    for i in 0..=24 {
        for j in 0..=24 {
            let u = u0 + (u1 - u0) * f64::from(i) / 24.0;
            let v = v0 + (v1 - v0) * f64::from(j) / 24.0;
            let p = skin.point_at(u, v, T).unwrap();
            assert!((p.x.hypot(p.y) - 1.0).abs() <= 1e-12, "{p:?}");
        }
    }
}

#[test]
fn bulging_guides_leaving_square_hold_the_skin_square_at_both_ends() {
    // Each guide leaves its circle straight up, bulges out to 1.8 midway
    // and comes back in straight up to the upper circle: the skin follows
    // the bulge and still leaves and reaches every point of each circle
    // straight up.
    let mut model = Model::new();
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 1.0, 2.0)];
    let (curves, guides) = four(
        &mut model,
        &[
            Point::new(1.0, 0.0, 0.0),
            Point::new(1.0, 0.0, 0.5),
            Point::new(1.8, 0.0, 1.0),
            Point::new(1.0, 0.0, 1.5),
            Point::new(1.0, 0.0, 2.0),
        ],
    );
    let sheet =
        make_guided_loft_surface_with_contacts(&mut model, &sections, &guides, &SQUARE, &SQUARE, T)
            .unwrap()
            .shape;
    let skins = walls(&model, &sheet);
    assert_eq!(skins.len(), 1);
    let up = |_| Vector::new(0.0, 0.0, 1.0);
    for at_end in [false, true] {
        let read = slopes(&skins[0], at_end);
        let turn = worst_turn(&read, up);
        assert!(turn <= 1e-9, "the skin leans {turn:.3e} off the normal");
        for (p, _) in &read {
            assert!((p.x.hypot(p.y) - 1.0).abs() <= 1e-9, "{p:?}");
        }
    }
    for guide in &curves {
        let off = guide_off(&skins, guide);
        assert!(off <= 1e-6, "a guide is {off:.3e} off the skin");
    }
    // The guides do bend the skin: midway between the sections it reaches
    // out past the straight cylinder.
    let ((u0, u1), (v0, v1)) = skins[0].domain();
    let middle = skins[0]
        .point_at(f64::midpoint(u0, u1), f64::midpoint(v0, v1), T)
        .unwrap();
    assert!(middle.x.hypot(middle.y) > 1.2, "{middle:?}");
}

/// The disc closing a unit cylinder standing on `z = 0`: its rim is the
/// unit circle there and its material lies above.
fn disc(model: &mut Model) -> Shape {
    let drum = make_cylinder(model, Frame::WORLD, 1.0, 1.0, T)
        .unwrap()
        .shape;
    explore_unique(model, &drum, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                return false;
            };
            let s = model.geometry().surface(d.surface).unwrap();
            matches!(s, SurfaceGeometry::Plane(_))
                && s.point_at(0.0, 0.0, T).unwrap().z.abs() < 1e-12
        })
        .unwrap()
}

/// The side of a unit cylinder standing on `z = 0`, its rims the unit
/// circles at `z = 0` and `z = 1`.
fn side(model: &mut Model) -> Shape {
    let drum = make_cylinder(model, Frame::WORLD, 1.0, 1.0, T)
        .unwrap()
        .shape;
    explore_unique(model, &drum, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                return false;
            };
            matches!(
                model.geometry().surface(d.surface),
                Some(SurfaceGeometry::Cylinder(_))
            )
        })
        .unwrap()
}

/// The one face of `shape` whose surface `pick` accepts.
fn face_where(model: &Model, shape: &Shape, pick: impl Fn(&SurfaceGeometry) -> bool) -> Shape {
    let found: Vec<Shape> = explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                return false;
            };
            pick(model.geometry().surface(d.surface).unwrap())
        })
        .collect();
    assert_eq!(found.len(), 1, "one face picked");
    found.into_iter().next().unwrap()
}

/// The unit sphere's face.
fn ball(model: &mut Model) -> Shape {
    let sphere = make_sphere(model, Frame::WORLD, 1.0, T).unwrap().shape;
    face_where(model, &sphere, |s| matches!(s, SurfaceGeometry::Sphere(_)))
}

/// The face of the torus about the `z` axis of radii 2 and 0.5.
fn ring(model: &mut Model) -> Shape {
    let torus = make_torus(model, Frame::WORLD, 2.0, 0.5, T).unwrap().shape;
    face_where(model, &torus, |s| matches!(s, SurfaceGeometry::Torus(_)))
}

fn tangent(face: &Shape, magnitude: f64) -> LoftContact {
    LoftContact::Tangent {
        face: face.clone(),
        magnitude,
    }
}

#[test]
fn guides_flaring_off_a_disc_hold_the_skin_tangent_to_it_round_its_rim() {
    // Each guide leaves the rim level and outwards along its radius, then
    // turns down and in to the smaller circle below: the skin continues
    // the disc, level and square to the rim at every point of it.
    let mut model = Model::new();
    let disc = disc(&mut model);
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 0.5, -1.0)];
    let (curves, guides) = four(
        &mut model,
        &[
            Point::new(1.0, 0.0, 0.0),
            Point::new(1.6, 0.0, 0.0),
            Point::new(1.1, 0.0, -1.0),
            Point::new(0.5, 0.0, -1.0),
        ],
    );
    let sheet = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &tangent(&disc, 1.0),
        &FREE,
        T,
    )
    .unwrap()
    .shape;
    let skins = walls(&model, &sheet);
    let read = slopes(&skins[0], false);
    let turn = worst_turn(&read, |p| Vector::new(p.x, p.y, 0.0));
    assert!(turn <= 1e-9, "the skin leaves {turn:.3e} off the radius");
    for guide in &curves {
        let off = guide_off(&skins, guide);
        assert!(off <= 1e-6, "a guide is {off:.3e} off the skin");
    }
}

#[test]
fn guides_through_a_boxs_top_corners_hold_its_walls_tangent_and_meeting() {
    // The box's top, z = 1 over [0, 2]^2, to the square over [0.5, 1.5]^2
    // at z = 2, a guide through each corner leaving along the corner's
    // outward diagonal, level, then curling up and in: every wall leaves
    // the rim level, and neighbouring walls leave each corner along the
    // one slope, the guide's.
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 1.0), T)
        .unwrap()
        .shape;
    let top = explore_unique(&model, &block, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                return false;
            };
            let s = model.geometry().surface(d.surface).unwrap();
            matches!(s, SurfaceGeometry::Plane(_))
                && (s.point_at(0.0, 0.0, T).unwrap().z - 1.0).abs() < 1e-12
        })
        .unwrap();
    let sections = [
        square(&mut model, 0.0, 2.0, 1.0),
        square(&mut model, 0.5, 1.5, 2.0),
    ];
    let mut curves = Vec::new();
    let mut guides = Vec::new();
    for (cx, cy) in [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)] {
        let (ox, oy) = (
            if cx > 1.0 { 1.0 } else { -1.0 },
            if cy > 1.0 { 1.0 } else { -1.0 },
        );
        let inner = (cx - ox * 0.5, cy - oy * 0.5);
        let (curve, edge) = bezier(
            &mut model,
            &[
                Point::new(cx, cy, 1.0),
                Point::new(cx + ox * 0.3, cy + oy * 0.3, 1.0),
                Point::new(inner.0 + ox * 0.2, inner.1 + oy * 0.2, 2.0),
                Point::new(inner.0, inner.1, 2.0),
            ],
        );
        curves.push(curve);
        guides.push(edge);
    }
    let sheet = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &tangent(&top, 1.0),
        &FREE,
        T,
    )
    .unwrap()
    .shape;
    let skins = walls(&model, &sheet);
    assert_eq!(skins.len(), 4);
    for skin in &skins {
        let read = slopes(skin, false);
        for (p, d) in &read {
            assert!((p.z - 1.0).abs() <= 1e-12, "{p:?}");
            assert!(
                d.z.abs() <= 1e-9 * d.magnitude(),
                "a wall leaves {p:?} along {d:?}, off the top's plane"
            );
        }
    }
    // At each corner the two walls there leave along one slope.
    let ends: Vec<(Point, Vector)> = skins
        .iter()
        .flat_map(|s| {
            let r = slopes(s, false);
            [r[0], r[r.len() - 1]]
        })
        .collect();
    for (p, d) in &ends {
        let partner = ends.iter().filter(|(q, _)| q.distance(*p) <= 1e-9).count();
        assert_eq!(partner, 2, "two walls meet at {p:?}");
        for (q, e) in &ends {
            if q.distance(*p) <= 1e-9 {
                assert!((*d - *e).magnitude() <= 1e-9 * d.magnitude(), "{d:?} {e:?}");
            }
        }
    }
    for guide in &curves {
        let off = guide_off(&skins, guide);
        assert!(off <= 1e-6, "a guide is {off:.3e} off the skin");
    }
}

#[test]
fn a_guide_leaving_off_the_condition_is_refused_by_name() {
    // The guide dips as it leaves the disc's rim: not along the disc.
    let mut model = Model::new();
    let disc = disc(&mut model);
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 0.5, -1.0)];
    let (_, guides) = four(
        &mut model,
        &[
            Point::new(1.0, 0.0, 0.0),
            Point::new(1.6, 0.0, -0.2),
            Point::new(1.1, 0.0, -1.0),
            Point::new(0.5, 0.0, -1.0),
        ],
    );
    let refused = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &tangent(&disc, 1.0),
        &FREE,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(
        refused.contains("leaves the first section along") && refused.contains("not along the end"),
        "{refused}"
    );
}

#[test]
fn a_guide_leaning_off_a_tangent_end_within_its_hold_strays_by_no_more_than_its_closed_form() {
    // Each guide leaves the rim outwards, as in the flaring loft, but far
    // out and dipping by `lean`, within the microradian a tangent end
    // holds: the skin leaves level and parts from the guide by more than
    // ten confusions. The refusal states what the guide's lean accounts
    // for, the closed form `W |s x d| / |d|` times the slope-carrying
    // function's largest coefficient over the guide's least weight, and
    // that bounds what the skin is proved to stray.
    for lean in [9e-7, 5e-7] {
        let mut model = Model::new();
        let disc = disc(&mut model);
        let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 0.5, -1.0)];
        let (_, guides) = four(
            &mut model,
            &[
                Point::new(1.0, 0.0, 0.0),
                Point::new(7.0, 0.0, -6.0 * lean),
                Point::new(1.1, 0.0, -1.0),
                Point::new(0.5, 0.0, -1.0),
            ],
        );
        let refused = make_guided_loft_surface_with_contacts(
            &mut model,
            &sections,
            &guides,
            &tangent(&disc, 1.0),
            &FREE,
            T,
        )
        .unwrap_err()
        .to_string();
        let number = |after: &str| -> f64 {
            let (_, rest) = refused.split_once(after).expect(&refused);
            rest.split([' ', ';', ','])
                .next()
                .and_then(|x| x.parse().ok())
                .expect(&refused)
        };
        let (strays, bound) = (number("strays at least "), number("accounts for up to "));
        // `strays <= bound` is the soundness the closed form claims. The
        // factor two is a window on how loose it is here, not part of
        // that claim: the skin's own miss is the lean times `h` at its
        // largest, which this guide reaches near the coefficient that
        // bounds it.
        assert!(
            1e-6 < strays && strays <= bound && bound <= 2.0 * strays,
            "lean {lean}: {refused}"
        );
    }
}

#[test]
fn a_magnitude_or_curvature_through_guides_on_a_curved_face_is_refused_by_name() {
    let mut model = Model::new();
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 1.0, 2.0)];
    let (_, guides) = four(
        &mut model,
        &[Point::new(1.0, 0.0, 0.0), Point::new(1.0, 0.0, 2.0)],
    );
    for (contact, wanted) in [
        (
            LoftContact::End(LoftEnd::Normal(2.0)),
            "so the magnitude must be one",
        ),
        (
            LoftContact::End(LoftEnd::Direction(Vector::new(0.0, 0.0, 0.5))),
            "so the magnitude must be one",
        ),
        (
            LoftContact::Curvature {
                face: ball(&mut model),
                magnitude: 1.0,
            },
            "through guides a curvature end is built only on a plane, a cylinder or a cone",
        ),
        (
            LoftContact::Curvature {
                face: ring(&mut model),
                magnitude: 1.0,
            },
            "through guides a curvature end is built only on a plane, a cylinder or a cone",
        ),
    ] {
        let refused = make_guided_loft_surface_with_contacts(
            &mut model, &sections, &guides, &contact, &FREE, T,
        )
        .unwrap_err()
        .to_string();
        assert!(refused.contains(wanted), "{refused}");
    }
}

#[test]
fn guides_leaving_at_speeds_far_apart_are_refused_by_name() {
    // Three guides leave straight up slowly and one fast: the speed blended
    // between them dips below naught on its way round.
    let mut model = Model::new();
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 1.0, 2.0)];
    let mut guides = Vec::new();
    for q in 0..4 {
        let rise = if q == 0 { 1.9 } else { 0.001 };
        let profile = [
            Point::new(1.0, 0.0, 0.0),
            Point::new(1.0, 0.0, rise),
            Point::new(1.0, 0.0, 2.0),
        ];
        guides.push(bezier(&mut model, &turned(&profile, 0.3 + f64::from(q) * PI / 2.0)).1);
    }
    let refused =
        make_guided_loft_surface_with_contacts(&mut model, &sections, &guides, &SQUARE, &FREE, T)
            .unwrap_err()
            .to_string();
    assert!(
        refused.contains("cannot be shown to stay forward"),
        "{refused}"
    );
}

#[test]
fn guides_through_three_circles_hold_the_skin_square_at_both_ends() {
    // Circles of radius 1, 1.3 and 1 at z = 0, 1 and 2, the guides leaving
    // and reaching the outer two straight up and swelling through the
    // middle one: the skin passes through all three and stands square at
    // both ends.
    let mut model = Model::new();
    let sections = [
        circle(&mut model, 1.0, 0.0),
        circle(&mut model, 1.3, 1.0),
        circle(&mut model, 1.0, 2.0),
    ];
    let (curves, guides) = four(
        &mut model,
        &[
            Point::new(1.0, 0.0, 0.0),
            Point::new(1.0, 0.0, 0.5),
            Point::new(1.8, 0.0, 1.0),
            Point::new(1.0, 0.0, 1.5),
            Point::new(1.0, 0.0, 2.0),
        ],
    );
    let sheet =
        make_guided_loft_surface_with_contacts(&mut model, &sections, &guides, &SQUARE, &SQUARE, T)
            .unwrap()
            .shape;
    let skins = walls(&model, &sheet);
    for at_end in [false, true] {
        let turn = worst_turn(&slopes(&skins[0], at_end), |_| Vector::new(0.0, 0.0, 1.0));
        assert!(turn <= 1e-9, "the skin leans {turn:.3e} off the normal");
    }
    // The skin passes through every section exactly by construction, so
    // the middle circle is off it only by the projection that reads it,
    // whose seed is within a hundredth of the confusion (1e-9) of the
    // nearest point: ten times that leaves its Newton polish room.
    let middle: Vec<Point> = (0..48)
        .map(|i| {
            let a = f64::from(i) * PI / 24.0;
            Point::new(1.3 * a.cos(), 1.3 * a.sin(), 1.0)
        })
        .collect();
    let surface = SurfaceGeometry::BSpline(skins[0].clone());
    for p in middle {
        let off = project_on_surface(&surface, p, 24, T).unwrap().distance;
        assert!(off <= 1e-8, "the middle section is {off:.3e} off the skin");
    }
    for guide in &curves {
        let off = guide_off(&skins, guide);
        assert!(off <= 1e-6, "a guide is {off:.3e} off the skin");
    }
}

#[test]
fn a_leaning_direction_along_straight_guides_lofts_the_oblique_cylinder() {
    // Unit circles at z = 0 about the origin and at z = 2 about (1, 0):
    // straight guides between matching points and both ends along
    // (1, 0, 2) / sqrt 5 give the oblique cylinder, (x - z / 2)^2 + y^2 = 1.
    let mut model = Model::new();
    let sections = [
        circle_at(&mut model, Point::new(0.0, 0.0, 0.0), 1.0),
        circle_at(&mut model, Point::new(1.0, 0.0, 2.0), 1.0),
    ];
    let mut guides = Vec::new();
    for q in 0..4 {
        let (s, c) = (0.3 + f64::from(q) * PI / 2.0).sin_cos();
        guides.push(
            bezier(
                &mut model,
                &[Point::new(c, s, 0.0), Point::new(c + 1.0, s, 2.0)],
            )
            .1,
        );
    }
    let lean = Vector::new(1.0, 0.0, 2.0) / 5.0f64.sqrt();
    let along = LoftContact::End(LoftEnd::Direction(lean));
    let sheet =
        make_guided_loft_surface_with_contacts(&mut model, &sections, &guides, &along, &along, T)
            .unwrap()
            .shape;
    let skin = &walls(&model, &sheet)[0];
    for at_end in [false, true] {
        let turn = worst_turn(&slopes(skin, at_end), |_| lean);
        assert!(turn <= 1e-9, "the skin leaves {turn:.3e} off the direction");
    }
    let ((u0, u1), (v0, v1)) = skin.domain();
    for i in 0..=24 {
        for j in 0..=24 {
            let u = u0 + (u1 - u0) * f64::from(i) / 24.0;
            let v = v0 + (v1 - v0) * f64::from(j) / 24.0;
            let p = skin.point_at(u, v, T).unwrap();
            assert!(((p.x - p.z / 2.0).hypot(p.y) - 1.0).abs() <= 1e-12, "{p:?}");
        }
    }
}

#[test]
fn a_guide_leaving_backwards_is_refused_by_name() {
    // The guide first dips below the lower circle, against the normal.
    let mut model = Model::new();
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 1.0, 2.0)];
    let (_, guides) = four(
        &mut model,
        &[
            Point::new(1.0, 0.0, 0.0),
            Point::new(1.0, 0.0, -0.5),
            Point::new(1.0, 0.0, 2.0),
        ],
    );
    let refused =
        make_guided_loft_surface_with_contacts(&mut model, &sections, &guides, &SQUARE, &FREE, T)
            .unwrap_err()
            .to_string();
    assert!(
        refused.contains("leaves the first section backwards"),
        "{refused}"
    );
}

#[test]
fn a_corner_guide_leaving_off_its_mitre_is_refused_by_name() {
    // Level, so in the top's tangent plane, but along one edge's outward
    // direction rather than the corner's diagonal mitre.
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 1.0), T)
        .unwrap()
        .shape;
    let top = level_face(&model, &block, 1.0);
    let sections = [
        square(&mut model, 0.0, 2.0, 1.0),
        square(&mut model, 0.5, 1.5, 2.0),
    ];
    let mut guides = Vec::new();
    for (cx, cy) in [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)] {
        let (ox, oy) = (
            if cx > 1.0 { 1.0 } else { -1.0 },
            if cy > 1.0 { 1.0 } else { -1.0 },
        );
        let inner = (cx - ox * 0.5, cy - oy * 0.5);
        guides.push(
            bezier(
                &mut model,
                &[
                    Point::new(cx, cy, 1.0),
                    Point::new(cx + ox * 0.3, cy, 1.0),
                    Point::new(inner.0 + ox * 0.2, inner.1 + oy * 0.2, 2.0),
                    Point::new(inner.0, inner.1, 2.0),
                ],
            )
            .1,
        );
    }
    let refused = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &tangent(&top, 1.0),
        &FREE,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(
        refused.contains("not along the end condition's"),
        "{refused}"
    );
}

/// The level plane face of `shape` at height `z`, placed.
fn level_face(model: &Model, shape: &Shape, z: f64) -> Shape {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                return false;
            };
            let s = model.geometry().surface(d.surface).unwrap();
            matches!(s, SurfaceGeometry::Plane(_)) && {
                let at = f
                    .transform(model.datums())
                    .unwrap()
                    .apply(s.point_at(0.0, 0.0, T).unwrap());
                (at.z - z).abs() < 1e-12
            }
        })
        .unwrap()
}

#[test]
fn guides_leaning_a_holes_walls_in_over_each_other_are_refused_by_the_fold_proof() {
    // A plate's square hole over [0.5, 1.5]^2, its top at z = 0: tangent
    // to the plate the walls leave the rim inwards. Guides through the
    // hole's corners run level far past its middle before rising to a
    // small square above, so the walls lean in over one another and
    // the proof that each wall runs the way the free skin's does fails.
    let mut model = Model::new();
    let outline = [
        Point::new(-2.0, -2.0, -1.0),
        Point::new(4.0, -2.0, -1.0),
        Point::new(4.0, 4.0, -1.0),
        Point::new(-2.0, 4.0, -1.0),
    ];
    let outer = make_polygon(&mut model, &outline, true, T).unwrap().shape;
    let hole = square(&mut model, 0.5, 1.5, -1.0);
    let plane = Plane::through(Point::new(0.0, 0.0, -1.0), Direction::Z);
    let base = make_face(
        &mut model,
        PlaneSurface::new(plane).into(),
        &[outer, hole],
        T,
    )
    .unwrap()
    .shape;
    let plate = make_prism(&mut model, &base, Vector::new(0.0, 0.0, 1.0), T)
        .unwrap()
        .shape;
    let top = level_face(&model, &plate, 0.0);
    let sections = [
        square(&mut model, 0.5, 1.5, 0.0),
        square(&mut model, 0.9, 1.1, 1.0),
    ];
    let mut guides = Vec::new();
    for (cx, cy) in [(0.5, 0.5), (1.5, 0.5), (1.5, 1.5), (0.5, 1.5)] {
        let (ix, iy) = (
            if cx > 1.0 { -1.0 } else { 1.0 },
            if cy > 1.0 { -1.0 } else { 1.0 },
        );
        guides.push(
            bezier(
                &mut model,
                &[
                    Point::new(cx, cy, 0.0),
                    Point::new(cx + ix * 1.5, cy + iy * 1.5, 0.0),
                    Point::new(1.0 - ix * 0.1, 1.0 - iy * 0.1, 1.0),
                ],
            )
            .1,
        );
    }
    let refused = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &tangent(&top, 1.0),
        &FREE,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(refused.contains("cannot be shown not to fold"), "{refused}");
}

fn curvature(face: &Shape) -> LoftContact {
    LoftContact::Curvature {
        face: face.clone(),
        magnitude: 1.0,
    }
}

/// A flange's guide in the `xz` plane: it leaves the unit circle at
/// `z = 0` outwards along the radius, its first three control points in
/// that plane (so it leaves curving within it, its second derivative
/// `6 (P2 - 2 P1 + P0)` along the radius), and ends on the circle of
/// radius 2 at `z = 1`.
const FLANGE: [Point; 4] = [
    Point::new(1.0, 0.0, 0.0),
    Point::new(1.5, 0.0, 0.0),
    Point::new(2.1, 0.0, 0.0),
    Point::new(2.0, 0.0, 1.0),
];

/// The flange off the disc's rim through [`FLANGE`]'s four guides, its
/// first section held to `start`: the skin and the guides' curves.
fn flange(start: impl Fn(&Shape) -> LoftContact) -> (BSplineSurface, Vec<BSplineCurve>) {
    let mut model = Model::new();
    let disc = disc(&mut model);
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 2.0, 1.0)];
    let (curves, guides) = four(&mut model, &FLANGE);
    let sheet = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &start(&disc),
        &FREE,
        T,
    )
    .unwrap()
    .shape;
    let skins = walls(&model, &sheet);
    assert_eq!(skins.len(), 1);
    (skins[0].clone(), curves)
}

/// At 97 points along the skin's first (`at_end` false) or last section:
/// the point, the first and second derivatives across it and the skin's
/// unit normal.
fn across(skin: &BSplineSurface, at_end: bool) -> Vec<(Point, Vector, Vector, Vector)> {
    let ((u0, u1), (v0, v1)) = skin.domain();
    let v = if at_end { v1 } else { v0 };
    (0..=96)
        .map(|i| {
            let u = u0 + (u1 - u0) * f64::from(i) / 96.0;
            let p = skin.point_at(u, v, T).unwrap();
            let (su, sv) = skin.d1_at(u, v, T).unwrap();
            let (_, _, svv) = skin.d2_at(u, v, T).unwrap();
            let n = su.cross(sv);
            (p, sv, svv, n / n.magnitude())
        })
        .collect()
}

/// The skin's normal curvature across a section, `n . S_vv / |S_v|^2`,
/// at a point read by [`across`].
fn bend((_, sv, svv, n): &(Point, Vector, Vector, Vector)) -> f64 {
    n.dot(*svv) / sv.dot(*sv)
}

/// The skin continues the level plane `z` across its first (`at_end`
/// false) or last section, a circle of radius `radius` there, to second
/// order at every point read round it, most of them between the guides:
/// its normal is the plane's, its slope across is along the radius,
/// outwards where `outwards`, and its normal curvature across is zero.
/// The curvature is in reciprocal length and the flanges here are about
/// one long, so `1e-9` is relative: far above the roundings of the
/// construction, far below the `1e-3` a tangent end leaves.
fn holds_level(skin: &BSplineSurface, at_end: bool, z: f64, radius: f64, outwards: bool) {
    let sign = if outwards { 1.0 } else { -1.0 };
    for read in across(skin, at_end) {
        let (p, sv, _, n) = read;
        assert!(
            (p.z - z).abs() <= 1e-12 && (p.x.hypot(p.y) - radius).abs() <= 1e-9,
            "{p:?}"
        );
        let radial = Vector::new(p.x, p.y, 0.0) * sign;
        assert!(
            sv.dot(radial) > 0.0 && sv.cross(radial).magnitude() <= 1e-9 * sv.magnitude(),
            "the skin leaves {p:?} along {sv:?}, off the radius"
        );
        assert!(
            n.x.hypot(n.y) <= 1e-9,
            "the skin's normal at {p:?} is {n:?}"
        );
        let b = bend(&read);
        assert!(
            b.abs() <= 1e-9,
            "the skin curves {b:.3e} off the plane at {p:?}"
        );
    }
}

/// Four guides through `profile`, rational with `weights`, turned to each
/// quarter about the `z` axis from `seat`, with their curves.
fn quarters(
    model: &mut Model,
    profile: &[Point],
    weights: &[f64],
    seat: f64,
) -> (Vec<BSplineCurve>, Vec<Shape>) {
    let degree = profile.len() - 1;
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    (0..4)
        .map(|q| {
            let control = turned(profile, seat + f64::from(q) * PI / 2.0)
                .into_iter()
                .zip(weights)
                .map(|(p, &w)| Weighted::new(p, w, T).unwrap())
                .collect();
            let curve =
                BSplineCurve::rational(KnotVector::new(knots.clone(), degree).unwrap(), control)
                    .unwrap();
            let edge = make_edge(model, Curve::BSpline(curve.clone()), (0.0, 1.0), T)
                .unwrap()
                .shape;
            (curve, edge)
        })
        .unzip()
}

#[test]
fn guides_curving_level_off_a_disc_hold_the_flange_flat_to_second_order_round_its_rim() {
    // The disc z = 0 is flat, so a skin continuing its curvature across
    // the rim leaves every point of it level, curving level and with
    // normal +-z.
    let (skin, curves) = flange(curvature);
    holds_level(&skin, false, 0.0, 1.0, true);
    let walls = [skin];
    for guide in &curves {
        let off = guide_off(&walls, guide);
        assert!(off <= 1e-6, "a guide is {off:.3e} off the skin");
    }
    // Held only tangent, the same skin curves off the plane between the
    // guides, so the reading above is the curvature end's own.
    let (tangent_only, _) = flange(|d| tangent(d, 1.0));
    let off_plane = across(&tangent_only, false)
        .iter()
        .map(|r| bend(r).abs())
        .fold(0.0, f64::max);
    assert!(off_plane > 1e-3, "{off_plane:.3e}");
}

#[test]
fn rational_guides_curving_level_off_a_disc_hold_the_flange_flat_to_second_order() {
    // The flange's guides with weights that change at the rim, the end's
    // own weight one or not. A rational curve is an affine blend of its
    // control points whose last one's share starts as t^3, so with the
    // first three in z = 0 the guide leaves the disc curving within it
    // whatever the weights: the skin holds the plane to second order, its
    // row read from the guides' homogeneous second derivatives.
    for weights in [[1.0, 2.0, 1.0, 1.0], [2.0, 3.0, 0.5, 1.0]] {
        let mut model = Model::new();
        let disc = disc(&mut model);
        let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 2.0, 1.0)];
        let (curves, guides) = quarters(&mut model, &FLANGE, &weights, 0.3);
        let sheet = make_guided_loft_surface_with_contacts(
            &mut model,
            &sections,
            &guides,
            &curvature(&disc),
            &FREE,
            T,
        )
        .unwrap()
        .shape;
        let skins = walls(&model, &sheet);
        holds_level(&skins[0], false, 0.0, 1.0, true);
        for guide in &curves {
            let off = guide_off(&skins, guide);
            assert!(
                off <= 1e-6,
                "{weights:?}: a guide is {off:.3e} off the skin"
            );
        }
    }
}

#[test]
fn guides_reaching_a_disc_level_hold_the_flange_flat_to_second_order_at_the_last_section() {
    // The flange run backwards: from the circle of radius 2 at z = 1 down
    // to the disc's rim, which the guides reach curving within its plane,
    // and the skin arrives inwards along the radius, curving level.
    let mut model = Model::new();
    let disc = disc(&mut model);
    let sections = [circle(&mut model, 2.0, 1.0), circle(&mut model, 1.0, 0.0)];
    let mut backwards = FLANGE;
    backwards.reverse();
    let (curves, guides) = four(&mut model, &backwards);
    let sheet = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &FREE,
        &curvature(&disc),
        T,
    )
    .unwrap()
    .shape;
    let skins = walls(&model, &sheet);
    holds_level(&skins[0], true, 0.0, 1.0, false);
    for guide in &curves {
        let off = guide_off(&skins, guide);
        assert!(off <= 1e-6, "a guide is {off:.3e} off the skin");
    }
}

/// The disc closing a unit cylinder standing on `z = 0` at `z = 1`: its
/// rim is the unit circle there and its material lies below.
fn lid(model: &mut Model) -> Shape {
    let drum = make_cylinder(model, Frame::WORLD, 1.0, 1.0, T)
        .unwrap()
        .shape;
    level_face(model, &drum, 1.0)
}

#[test]
fn guides_curving_level_at_both_ends_hold_a_ring_flat_to_second_order_on_both_discs() {
    // A ring from the bottom disc's rim out and up and back to the top
    // disc's rim: each quintic guide's first three control points lie in
    // z = 0 and its last three in z = 1, so it curves within each plane at
    // each end. The skin leaves the first outwards and reaches the last
    // inwards, flat to second order on both.
    let mut model = Model::new();
    let (bottom, top) = (disc(&mut model), lid(&mut model));
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 1.0, 1.0)];
    let (curves, guides) = four(
        &mut model,
        &[
            Point::new(1.0, 0.0, 0.0),
            Point::new(1.5, 0.0, 0.0),
            Point::new(2.1, 0.0, 0.0),
            Point::new(2.1, 0.0, 1.0),
            Point::new(1.5, 0.0, 1.0),
            Point::new(1.0, 0.0, 1.0),
        ],
    );
    let sheet = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &curvature(&bottom),
        &curvature(&top),
        T,
    )
    .unwrap()
    .shape;
    let skins = walls(&model, &sheet);
    holds_level(&skins[0], false, 0.0, 1.0, true);
    holds_level(&skins[0], true, 1.0, 1.0, false);
    for guide in &curves {
        let off = guide_off(&skins, guide);
        assert!(off <= 1e-6, "a guide is {off:.3e} off the skin");
    }
}

#[test]
fn a_guide_on_the_sections_seam_curving_level_holds_the_flange_flat_to_second_order() {
    // One guide runs through the closed sections' seam, where it stands
    // at both ends of the Gordon sum's row: the row closes there and the
    // skin holds the plane to second order all round.
    let mut model = Model::new();
    let disc = disc(&mut model);
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 2.0, 1.0)];
    let (curves, guides) = quarters(&mut model, &FLANGE, &[1.0; 4], 0.0);
    let sheet = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &curvature(&disc),
        &FREE,
        T,
    )
    .unwrap()
    .shape;
    let skins = walls(&model, &sheet);
    holds_level(&skins[0], false, 0.0, 1.0, true);
    for guide in &curves {
        let off = guide_off(&skins, guide);
        assert!(off <= 1e-6, "a guide is {off:.3e} off the skin");
    }
}

#[test]
fn guides_through_a_boxs_top_corners_curving_level_hold_every_wall_flat_to_second_order() {
    // The box's top, z = 1 over [0, 2]^2, out to the square over
    // [-0.5, 2.5]^2 at z = 2, a guide through each corner leaving along
    // its outward diagonal with its first three control points in z = 1:
    // each of the four walls leaves the rim level, normal +-z, its normal
    // curvature across zero at every point read along its edge.
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 1.0), T)
        .unwrap()
        .shape;
    let top = level_face(&model, &block, 1.0);
    let sections = [
        square(&mut model, 0.0, 2.0, 1.0),
        square(&mut model, -0.5, 2.5, 2.0),
    ];
    let mut curves = Vec::new();
    let mut guides = Vec::new();
    for (cx, cy) in [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)] {
        let (ox, oy) = (
            if cx > 1.0 { 1.0 } else { -1.0 },
            if cy > 1.0 { 1.0 } else { -1.0 },
        );
        let (curve, edge) = bezier(
            &mut model,
            &[
                Point::new(cx, cy, 1.0),
                Point::new(cx + ox * 0.3, cy + oy * 0.3, 1.0),
                Point::new(cx + ox * 0.7, cy + oy * 0.7, 1.0),
                Point::new(cx + ox * 0.5, cy + oy * 0.5, 2.0),
            ],
        );
        curves.push(curve);
        guides.push(edge);
    }
    let sheet = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &curvature(&top),
        &FREE,
        T,
    )
    .unwrap()
    .shape;
    let skins = walls(&model, &sheet);
    assert_eq!(skins.len(), 4);
    for skin in &skins {
        for read in across(skin, false) {
            let (p, sv, _, n) = read;
            assert!((p.z - 1.0).abs() <= 1e-12, "{p:?}");
            assert!(sv.z.abs() <= 1e-9 * sv.magnitude(), "{p:?}: {sv:?}");
            assert!(n.x.hypot(n.y) <= 1e-9, "a wall's normal at {p:?} is {n:?}");
            let b = bend(&read);
            assert!(
                b.abs() <= 1e-9,
                "a wall curves {b:.3e} off the top at {p:?}"
            );
        }
    }
    for guide in &curves {
        let off = guide_off(&skins, guide);
        assert!(off <= 1e-6, "a guide is {off:.3e} off the skin");
    }
}

#[test]
fn a_guide_curving_just_under_a_confusion_off_the_plane_is_built_and_just_over_refused() {
    // The flange's guides with their third control point lifted by `h`.
    // Each cubic guide runs from section to section over the skin's whole
    // span across, so its second derivative at the rim, `6 (P2 - 2 P1 +
    // P0)`, has `6 h` off the plane, and the function carrying the row is
    // the cubic with Bezier coefficients `(0, 0, 1/6, 0)`: naught at both
    // sections, level at the rim with second derivative one there. The
    // part taken out moves the skin off the guide by `6 h / 6 = h` at
    // most, so lifts of 0.95 and 1.05 confusions are built and refused.
    let attempt = |h: f64| {
        let mut model = Model::new();
        let disc = disc(&mut model);
        let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 2.0, 1.0)];
        let mut lifted = FLANGE;
        lifted[2].z = h;
        let (curves, guides) = four(&mut model, &lifted);
        make_guided_loft_surface_with_contacts(
            &mut model,
            &sections,
            &guides,
            &curvature(&disc),
            &FREE,
            T,
        )
        .map(|built| (walls(&model, &built.shape), curves))
        .map_err(|e| e.to_string())
    };
    let confusion = T.confusion();
    let (skins, curves) = attempt(0.95 * confusion).unwrap();
    for read in across(&skins[0], false) {
        let b = bend(&read);
        assert!(
            b.abs() <= 1e-9,
            "the skin curves {b:.3e} off the plane at {:?}",
            read.0
        );
    }
    for guide in &curves {
        let off = guide_off(&skins, guide);
        assert!(off <= 1e-6, "a guide is {off:.3e} off the skin");
    }
    let refused = attempt(1.05 * confusion).unwrap_err();
    assert!(
        refused.contains("up to 1.1e-7 off the guide, more than a confusion"),
        "{refused}"
    );
}

#[test]
fn a_guide_curving_off_the_plane_of_a_curvature_end_is_refused_by_name() {
    // The guides leave the rim level, but their third control point is
    // lifted: each leaves curving up out of the disc's plane, and the skin,
    // which contains them, cannot curve within it.
    let mut model = Model::new();
    let disc = disc(&mut model);
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 2.0, 1.0)];
    let mut lifted = FLANGE;
    lifted[2].z = 0.3;
    let (_, guides) = four(&mut model, &lifted);
    let refused = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &curvature(&disc),
        &FREE,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(
        refused
            .contains("does not leave the first section curving within the face's tangent plane"),
        "{refused}"
    );
}

/// A sleeve's guide off the top rim of [`side`], the unit circle at
/// `z = 1`, starting in the `xz` plane: its first two control points on
/// the cylinder's ruling through its start, so it leaves along the axis,
/// and its third in the cylinder's tangent plane `x = 1` there but off the
/// ruling, so its second derivative `6 (P2 - 2 P1 + P0) = (0, 0.9, 0.6)`
/// lies in the tangent plane with a part along the circle. It ends on the
/// circle of radius 2 at `z = 3`.
const SLEEVE: [Point; 4] = [
    Point::new(1.0, 0.0, 1.0),
    Point::new(1.0, 0.0, 1.5),
    Point::new(1.0, 0.15, 2.1),
    Point::new(2.0, 0.0, 3.0),
];

/// A funnel's guide off the top rim of [`funnel`], the circle of radius 2
/// at `z = 1`, starting in the `xz` plane: its first two control points on
/// the cone's ruling through its start, so it leaves along the ruling, and
/// its third moved off the ruling along the circle's tangent `y`, so its
/// second derivative lies in the cone's tangent plane there with a part
/// along the circle. It ends on the circle of radius 3 at `z = 3`.
const FUNNEL: [Point; 4] = [
    Point::new(2.0, 0.0, 1.0),
    Point::new(2.3, 0.0, 1.3),
    Point::new(2.7, 0.15, 1.7),
    Point::new(3.0, 0.0, 3.0),
];

/// The side of a cone standing on `z = 0`, widening from radius 1 there
/// to 2 at `z = 1`: its rulings rise at 45 degrees and its apex is at
/// `z = -1`.
fn funnel(model: &mut Model) -> Shape {
    let cone = make_cone(model, Frame::WORLD, 1.0, 2.0, 1.0, T)
        .unwrap()
        .shape;
    face_where(model, &cone, |s| matches!(s, SurfaceGeometry::Cone(_)))
}

/// The side of the cylinder of radius 2 standing on `z = 3`, one high: its
/// lower rim is the circle of radius 2 there and its material lies above.
fn collar(model: &mut Model) -> Shape {
    let frame = Frame::new(Point::new(0.0, 0.0, 3.0), Direction::Z, Direction::X, T).unwrap();
    let drum = make_cylinder(model, frame, 2.0, 1.0, T).unwrap().shape;
    face_where(model, &drum, |s| matches!(s, SurfaceGeometry::Cylinder(_)))
}

/// A closed wire of `count` equal arcs of the circle of `radius` about the
/// `z` axis at height `z`, the first starting on `+x`.
fn arcs(model: &mut Model, radius: f64, z: f64, count: usize) -> Shape {
    let frame = Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
    let circle = Circle::new(frame, radius, T).unwrap();
    #[allow(clippy::cast_precision_loss)]
    let step = 2.0 * PI / count as f64;
    let pieces: Vec<Shape> = (0..count)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let from = step * k as f64;
            make_edge(
                model,
                CircleCurve::new(circle).into(),
                (from, from + step),
                T,
            )
            .unwrap()
            .shape
        })
        .collect();
    make_wire_welded(model, &pieces, 1e-9, T).unwrap().shape
}

/// The guided loft off `face`'s top rim, the circle of `radius` at
/// `z = 1`, to the circle of `far` at `z = 3` through the guides `guides`
/// makes, its first section held to `start`: the skin and the guides'
/// curves, or the refusal.
fn off_rim(
    face: fn(&mut Model) -> Shape,
    radius: f64,
    far: f64,
    guides: impl Fn(&mut Model) -> (Vec<BSplineCurve>, Vec<Shape>),
    start: impl Fn(&Shape) -> LoftContact,
) -> Result<(BSplineSurface, Vec<BSplineCurve>), String> {
    let mut model = Model::new();
    let face = face(&mut model);
    let sections = [
        circle(&mut model, radius, 1.0),
        circle(&mut model, far, 3.0),
    ];
    let (curves, guides) = guides(&mut model);
    let sheet = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &start(&face),
        &FREE,
        T,
    )
    .map_err(|e| e.to_string())?
    .shape;
    let skins = walls(&model, &sheet);
    assert_eq!(skins.len(), 1);
    Ok((skins[0].clone(), curves))
}

/// The skin continues a face of revolution about the `z` axis across its
/// first (`at_end` false) or last section, at height `z`, to first order
/// at every point read round it, most of them between the guides: its
/// normal is `normal(p)`, the face's, and its slope across is along
/// `leaving(p)`, the face's axis or ruling. Returns the largest normal
/// curvature across read, which a curvature end holds at the face's along
/// that direction, zero. The curvature is in reciprocal length and the
/// skins here are about one long, so `1e-9` on it is relative: far above
/// the roundings of the construction, far below the `1e-3` a tangent end
/// leaves.
fn holds_ruled(
    skin: &BSplineSurface,
    at_end: bool,
    z: f64,
    normal: impl Fn(Point) -> Vector,
    leaving: impl Fn(Point) -> Vector,
) -> f64 {
    let mut worst = 0.0_f64;
    for read in across(skin, at_end) {
        let (p, sv, _, n) = read;
        assert!((p.z - z).abs() <= 1e-12, "{p:?}");
        let along = leaving(p);
        assert!(
            sv.dot(along) > 0.0 && sv.cross(along).magnitude() <= 1e-9 * sv.magnitude(),
            "the skin crosses {p:?} along {sv:?}, not {along:?}"
        );
        assert!(
            n.cross(normal(p)).magnitude() <= 1e-9,
            "the skin's normal at {p:?} is {n:?}"
        );
        worst = worst.max(bend(&read).abs());
    }
    worst
}

/// The unit outward normal of a face of revolution about the `z` axis
/// at `p`, its meridian rising at `rise` (`dr/dz`): `(r_hat, -rise)`
/// normalised.
fn revolved_normal(p: Point, rise: f64) -> Vector {
    let r = p.x.hypot(p.y);
    let n = Vector::new(p.x / r, p.y / r, -rise);
    n / n.magnitude()
}

/// The cylinder's normal and its axis upwards, at a point of it.
fn radial(p: Point) -> Vector {
    revolved_normal(p, 0.0)
}

fn up(_: Point) -> Vector {
    Vector::new(0.0, 0.0, 1.0)
}

fn down(_: Point) -> Vector {
    Vector::new(0.0, 0.0, -1.0)
}

/// [`funnel`]'s normal and its ruling outwards, at a point of it.
fn conical(p: Point) -> Vector {
    revolved_normal(p, 1.0)
}

fn ruling(p: Point) -> Vector {
    let r = p.x.hypot(p.y);
    Vector::new(p.x / r, p.y / r, 1.0)
}

/// Every guide within a micrometre of the skin.
fn followed(skins: &[BSplineSurface], curves: &[BSplineCurve]) {
    for guide in curves {
        let off = guide_off(skins, guide);
        assert!(off <= 1e-6, "a guide is {off:.3e} off the skin");
    }
}

#[test]
fn guides_curving_along_a_cylinders_rulings_hold_the_sleeve_to_its_curvature_round_its_rim() {
    // The cylinder does not curve along its axis, so a skin continuing its
    // curvature across the rim leaves every point of it straight up, its
    // normal radial and its normal curvature across zero. The guides curve
    // sideways within the tangent plane, so the row carries a part along
    // the circle.
    let guides = |m: &mut Model| four(m, &SLEEVE);
    let (skin, curves) = off_rim(side, 1.0, 2.0, guides, curvature).unwrap();
    let worst = holds_ruled(&skin, false, 1.0, radial, up);
    assert!(
        worst <= 1e-9,
        "the skin curves {worst:.3e} off the cylinder"
    );
    followed(&[skin], &curves);
    // Held only tangent, the same skin curves off the cylinder's tangent
    // plane between the guides, so the reading above is the curvature
    // end's own.
    let (tangent_only, _) = off_rim(side, 1.0, 2.0, guides, |f| tangent(f, 1.0)).unwrap();
    let loose = holds_ruled(&tangent_only, false, 1.0, radial, up);
    assert!(loose > 1e-3, "{loose:.3e}");
}

#[test]
fn guides_curving_along_a_cones_rulings_hold_the_funnel_to_its_curvature_round_its_rim() {
    // The cone does not curve along its rulings, so a skin continuing its
    // curvature across the rim leaves every point of it along the ruling
    // there, rising at 45 degrees outwards, with the cone's normal and
    // normal curvature across zero.
    let guides = |m: &mut Model| four(m, &FUNNEL);
    let (skin, curves) = off_rim(funnel, 2.0, 3.0, guides, curvature).unwrap();
    let worst = holds_ruled(&skin, false, 1.0, conical, ruling);
    assert!(worst <= 1e-9, "the skin curves {worst:.3e} off the cone");
    followed(&[skin], &curves);
    let (tangent_only, _) = off_rim(funnel, 2.0, 3.0, guides, |f| tangent(f, 1.0)).unwrap();
    let loose = holds_ruled(&tangent_only, false, 1.0, conical, ruling);
    assert!(loose > 1e-3, "{loose:.3e}");
}

#[test]
fn rational_guides_curving_within_a_cylinders_or_cones_tangent_plane_hold_its_curvature() {
    // [`SLEEVE`] and [`FUNNEL`] with weights that change at the rim: a
    // rational curve is an affine blend of its control points whose last
    // one's share starts as t^3, so the guides still leave along the
    // ruling curving within the tangent plane, while their homogeneous
    // second derivatives carry a weight part, which the row's share of the
    // section's own point takes up.
    for weights in [[1.0, 2.0, 1.0, 1.0], [2.0, 3.0, 0.5, 1.0]] {
        let guides = |m: &mut Model| quarters(m, &SLEEVE, &weights, 0.3);
        let (skin, curves) = off_rim(side, 1.0, 2.0, guides, curvature).unwrap();
        let worst = holds_ruled(&skin, false, 1.0, radial, up);
        assert!(worst <= 1e-9, "{weights:?}: the sleeve curves {worst:.3e}");
        followed(&[skin], &curves);
        let guides = |m: &mut Model| quarters(m, &FUNNEL, &weights, 0.3);
        let (skin, curves) = off_rim(funnel, 2.0, 3.0, guides, curvature).unwrap();
        let worst = holds_ruled(&skin, false, 1.0, conical, ruling);
        assert!(worst <= 1e-9, "{weights:?}: the funnel curves {worst:.3e}");
        followed(&[skin], &curves);
    }
}

#[test]
fn placed_circles_hold_curvature_through_rational_guides_at_either_end() {
    // Turn the axis onto x and place the face, sections and guides on it.
    // The sleeve leaves the cylinder; the funnel runs back to the cone.
    let frame = Frame::new(Point::new(16.0, -8.0, 4.0), Direction::X, Direction::Y, T).unwrap();
    // Scaling shortens the support's seam parameter but not the rim's angle.
    for (cone, scale) in [(false, 1.0), (true, 1.0), (false, 0.5), (true, 0.5)] {
        let motion =
            Transform::from_frame(&frame) * Transform::scaling(Point::ORIGIN, scale, T).unwrap();
        let mut model = Model::new();
        let place = Location::of(model.add_datum(motion));
        let (face, profile) = if cone {
            (funnel(&mut model), FUNNEL)
        } else {
            (side(&mut model), SLEEVE)
        };
        let contact = curvature(&face.moved(&place));
        let mut sections =
            [profile[0], profile[3]].map(|p| circle(&mut model, p.x, p.z).moved(&place));
        let (start, end) = if cone {
            sections.reverse();
            (&FREE, &contact)
        } else {
            (&contact, &FREE)
        };
        let (curves, guides) = quarters(&mut model, &profile, &[2.0, 3.0, 0.5, 1.0], 0.3);
        let guides: Vec<_> = guides.iter().map(|g| g.moved(&place)).collect();
        let built =
            make_guided_loft_surface_with_contacts(&mut model, &sections, &guides, start, end, T)
                .unwrap();
        assert!(
            ogeom::algo::check(&model, &built.shape, T)
                .unwrap()
                .is_valid()
        );
        let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
        assert_eq!(faces.len(), 1);
        for input in sections.iter().chain(&guides) {
            assert!(built.history.generated(input).contains(&built.shape));
        }
        for section in &sections {
            assert!(built.history.generated(section).contains(&faces[0]));
        }

        // Read the wall in the sections' frame. Both rims must be on their
        // circles within one confusion; the bend bound is as in holds_ruled.
        let wall = SurfaceGeometry::BSpline(walls(&model, &built.shape).remove(0));
        let SurfaceGeometry::BSpline(skin) =
            wall.transformed(&motion.inverse().unwrap(), T).unwrap()
        else {
            panic!("expected a spline wall");
        };
        for (at_end, rim) in [(cone, profile[0]), (!cone, profile[3])] {
            for (p, _) in slopes(&skin, at_end) {
                assert!((p.x.hypot(p.y) - rim.x).hypot(p.z - rim.z) <= T.confusion());
            }
        }
        let worst = if cone {
            holds_ruled(&skin, true, 1.0, conical, |p| ruling(p) * -1.0)
        } else {
            holds_ruled(&skin, false, 1.0, radial, up)
        };
        assert!(worst <= 1e-9, "normal curvature {worst:.3e}");
        followed(&[skin], &curves);
    }
}

#[test]
fn a_guide_on_the_sections_seam_curving_sideways_holds_the_sleeve_to_its_curvature() {
    // One guide runs through the closed sections' seam, where it stands at
    // both ends of the row, which carries a part along the circle there:
    // the row closes and the skin holds the cylinder's curvature all round.
    let guides = |m: &mut Model| quarters(m, &SLEEVE, &[1.0; 4], 0.0);
    let (skin, curves) = off_rim(side, 1.0, 2.0, guides, curvature).unwrap();
    let worst = holds_ruled(&skin, false, 1.0, radial, up);
    assert!(
        worst <= 1e-9,
        "the skin curves {worst:.3e} off the cylinder"
    );
    followed(&[skin], &curves);
}

#[test]
fn guides_reaching_a_cylinders_rim_along_its_rulings_hold_the_sleeve_to_its_curvature_there() {
    // The sleeve run backwards: from the circle of radius 2 at z = 3 down
    // to the cylinder's top rim, which the guides reach along its rulings,
    // curving within its tangent plane. The skin arrives straight down,
    // its normal radial and its normal curvature across the cylinder's,
    // zero; held only tangent, it is not.
    let build = |end: fn(&Shape) -> LoftContact| {
        let mut model = Model::new();
        let side = side(&mut model);
        let sections = [circle(&mut model, 2.0, 3.0), circle(&mut model, 1.0, 1.0)];
        let mut backwards = SLEEVE;
        backwards.reverse();
        let (curves, guides) = four(&mut model, &backwards);
        let sheet = make_guided_loft_surface_with_contacts(
            &mut model,
            &sections,
            &guides,
            &FREE,
            &end(&side),
            T,
        )
        .unwrap()
        .shape;
        (walls(&model, &sheet), curves)
    };
    let (skins, curves) = build(curvature);
    let worst = holds_ruled(&skins[0], true, 1.0, radial, down);
    assert!(
        worst <= 1e-9,
        "the skin curves {worst:.3e} off the cylinder"
    );
    followed(&skins, &curves);
    let (tangent_only, _) = build(|f| tangent(f, 1.0));
    let loose = holds_ruled(&tangent_only[0], true, 1.0, radial, down);
    assert!(loose > 1e-3, "{loose:.3e}");
}

#[test]
fn guides_reaching_a_cones_rim_along_its_rulings_hold_the_funnel_to_its_curvature_there() {
    // The funnel run backwards: the skin arrives at the cone's top rim
    // down and in along its rulings, with the cone's normal and normal
    // curvature across zero.
    let mut model = Model::new();
    let cone = funnel(&mut model);
    let sections = [circle(&mut model, 3.0, 3.0), circle(&mut model, 2.0, 1.0)];
    let mut backwards = FUNNEL;
    backwards.reverse();
    let (curves, guides) = four(&mut model, &backwards);
    let sheet = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &FREE,
        &curvature(&cone),
        T,
    )
    .unwrap()
    .shape;
    let skins = walls(&model, &sheet);
    let worst = holds_ruled(&skins[0], true, 1.0, conical, |p| ruling(p) * -1.0);
    assert!(worst <= 1e-9, "the skin curves {worst:.3e} off the cone");
    followed(&skins, &curves);
}

#[test]
fn guides_curving_along_the_rulings_at_both_ends_hold_a_sleeve_between_two_cylinders() {
    // From the unit cylinder's top rim at z = 1 to the bottom rim of the
    // cylinder of radius 2 standing on z = 3: each quintic guide's first
    // three control points lie in the lower cylinder's tangent plane at its
    // start and its last three in the upper one's at its end, the first two
    // and the last two on the rulings. The skin leaves the first straight
    // up and reaches the second straight up, holding each cylinder's
    // curvature across.
    let mut model = Model::new();
    let (lower, upper) = (side(&mut model), collar(&mut model));
    let sections = [circle(&mut model, 1.0, 1.0), circle(&mut model, 2.0, 3.0)];
    let (curves, guides) = four(
        &mut model,
        &[
            Point::new(1.0, 0.0, 1.0),
            Point::new(1.0, 0.0, 1.4),
            Point::new(1.0, 0.1, 1.8),
            Point::new(2.0, -0.1, 2.2),
            Point::new(2.0, 0.0, 2.6),
            Point::new(2.0, 0.0, 3.0),
        ],
    );
    let sheet = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &curvature(&lower),
        &curvature(&upper),
        T,
    )
    .unwrap()
    .shape;
    let skins = walls(&model, &sheet);
    let first = holds_ruled(&skins[0], false, 1.0, radial, up);
    let last = holds_ruled(&skins[0], true, 3.0, radial, up);
    assert!(
        first <= 1e-9 && last <= 1e-9,
        "the skin curves {first:.3e} and {last:.3e} off the cylinders"
    );
    followed(&skins, &curves);
}

#[test]
fn a_rim_of_four_arcs_with_guides_through_its_corners_holds_the_cylinders_curvature() {
    // The cylinder's top rim given as four quarter arcs, a guide through
    // each corner: each of the four walls leaves its arc straight up,
    // holding the cylinder's curvature across.
    let mut model = Model::new();
    let side = side(&mut model);
    let sections = [arcs(&mut model, 1.0, 1.0, 4), arcs(&mut model, 2.0, 3.0, 4)];
    let (curves, guides) = quarters(&mut model, &SLEEVE, &[1.0; 4], 0.0);
    let sheet = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &curvature(&side),
        &FREE,
        T,
    )
    .unwrap()
    .shape;
    let skins = walls(&model, &sheet);
    assert_eq!(skins.len(), 4);
    for skin in &skins {
        let worst = holds_ruled(skin, false, 1.0, radial, up);
        assert!(worst <= 1e-9, "a wall curves {worst:.3e} off the cylinder");
    }
    followed(&skins, &curves);
}

#[test]
fn a_guide_curving_off_a_cylinders_tangent_plane_is_refused_by_name() {
    // The guides leave the rim straight up, but their third control point
    // is pushed out along the radius: each curves off the cylinder, and
    // the skin, which contains them, cannot hold its curvature across.
    let mut pushed = SLEEVE;
    pushed[2].x = 1.2;
    let refused = off_rim(side, 1.0, 2.0, |m| four(m, &pushed), curvature).unwrap_err();
    assert!(
        refused
            .contains("does not leave the first section curving within the face's tangent plane"),
        "{refused}"
    );
}

#[test]
fn a_guide_curving_off_a_cones_tangent_plane_is_refused_by_name() {
    // The guides leave the rim along the ruling, but their third control
    // point is pushed out along the cone's normal at the start, `(1, 0,
    // -1)`: each curves off the cone.
    let mut pushed = FUNNEL;
    pushed[2].x += 0.1;
    pushed[2].z -= 0.1;
    let refused = off_rim(funnel, 2.0, 3.0, |m| four(m, &pushed), curvature).unwrap_err();
    assert!(
        refused
            .contains("does not leave the first section curving within the face's tangent plane"),
        "{refused}"
    );
}

#[test]
fn a_curvature_end_through_guides_off_a_cylinders_axis_circles_is_refused_by_name() {
    // The drum's side, cut by a leaning box, is bounded above by an
    // ellipse: no circle about the axis, along which alone the face does
    // not curve across the section.
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 1.0, 2.0, T)
        .unwrap()
        .shape;
    let leaning = Frame::new(
        Point::new(0.0, 0.0, 1.0),
        Direction::new(Vector::new(0.3, 0.0, 1.0), T).unwrap(),
        Direction::Y,
        T,
    )
    .unwrap();
    let corner =
        Point::new(0.0, 0.0, 1.0) - leaning.x().vector() * 3.0 - leaning.y().vector() * 3.0;
    let frame = Frame::new(corner, leaning.z(), leaning.x(), T).unwrap();
    let lid = make_box(&mut model, frame, (6.0, 6.0, 3.0), T)
        .unwrap()
        .shape;
    let cut = cut(&mut model, &drum, &lid, T).unwrap().shape;
    let side = face_where(&model, &cut, |s| matches!(s, SurfaceGeometry::Cylinder(_)));
    let rim: Vec<Shape> = explore_unique(&model, &side, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let data = model.node(e).unwrap().data().as_edge().unwrap();
            let Some(ogeom::topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                return false;
            };
            let at = model
                .geometry()
                .curve(*curve)
                .unwrap()
                .point_at(f64::midpoint(range.0, range.1), T)
                .unwrap();
            e.transform(model.datums()).unwrap().apply(at).z > 0.5
        })
        .collect();
    let count = rim.len();
    let section = make_wire_welded(&mut model, &rim, 1e-6, T).unwrap().shape;
    let sections = [section, arcs(&mut model, 0.6, 3.0, count)];
    let (_, guides) = four(
        &mut model,
        &[Point::new(1.0, 0.0, 1.0), Point::new(0.6, 0.0, 3.0)],
    );
    let refused = make_guided_loft_surface_with_contacts(
        &mut model,
        &sections,
        &guides,
        &curvature(&side),
        &FREE,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(
        refused.contains("is not on one circle about the face's axis"),
        "{refused}"
    );
}
