//! Pieces of surfaces whose charts close both ways (a torus, a circle
//! turned about an axis) and of surfaces closing one way (a drum, a cone, a
//! ball), converted to splines. A converted patch closes without repeating
//! in each direction its surface closes, so a trim re-derived on it ending
//! on either closure must end on the chart edge its face stands beside.
//!
//! Each piece is cut by tools whose results have closed forms: halves cut
//! through a centre of symmetry, which take half the volume and half the
//! curved area whatever the cut's tilt, and pieces cut by tools turned about
//! the axis, which Pappus's theorems measure.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use std::f64::consts::{PI, TAU};

use ogeom::algo::{
    check, make_box, make_cone, make_cylinder, make_face, make_polygon, make_revolution,
    make_sphere, make_torus, surface_properties, to_nurbs, volume_properties,
};
use ogeom::core::Tolerances;
use ogeom::geom::{CircleCurve, Curve2d as _, PlaneSurface, Surface as _, SurfaceGeometry};
use ogeom::math::{Axis, Circle, Direction, Frame, Plane, Point, Transform, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{EdgeRepr, Location, Model, Shape, ShapeType, explore_unique};

use crate::nurbs_chart_period::{held_to, rechartered};

const T: Tolerances = Tolerances::millimetres();

fn z_axis() -> Axis {
    Axis {
        location: Point::ORIGIN,
        direction: Direction::Z,
    }
}

fn unit(x: f64, y: f64, z: f64) -> Direction {
    Direction::new(Vector::new(x, y, z), T).unwrap()
}

/// A cube of side 40 on the side of the plane through `centre` that
/// `normal` points to, one face on the plane.
fn beyond(model: &mut Model, centre: Point, normal: Direction) -> Shape {
    let x = normal.any_perpendicular();
    let y = normal.vector().cross(x.vector());
    let origin = centre - x.vector() * 20.0 - y * 20.0;
    let frame = Frame::new(origin, normal, x, T).unwrap();
    make_box(model, frame, (40.0, 40.0, 40.0), T).unwrap().shape
}

/// The unit normal tilted `tilt` from the plane square to z, toward
/// longitude `toward`.
fn tilted(toward: f64, tilt: f64) -> Direction {
    unit(
        toward.cos() * tilt.cos(),
        toward.sin() * tilt.cos(),
        tilt.sin(),
    )
}

/// The faces of `shape` lying in the plane through `centre` square to
/// `normal`, and the others: a plane's face, or a spline patch's whose
/// control points all lie in that plane.
fn split_by_plane(
    model: &Model,
    shape: &Shape,
    centre: Point,
    normal: Direction,
) -> (Vec<Shape>, Vec<Shape>) {
    let (mut flat, mut curved) = (Vec::new(), Vec::new());
    for face in explore_unique(model, shape, ShapeType::Face).unwrap() {
        let id = model.node(&face).unwrap().data().as_face().unwrap().surface;
        let placement = face.transform(model.datums()).unwrap();
        let on = |p: Point| (placement.apply(p) - centre).dot(normal.vector()).abs() < 1e-9;
        let in_plane = match model.geometry().surface(id).unwrap() {
            SurfaceGeometry::Plane(plane) => {
                let frame = plane.plane().frame();
                on(frame.origin())
                    && on(frame.origin() + frame.x().vector())
                    && on(frame.origin() + frame.y().vector())
            }
            SurfaceGeometry::BSpline(patch) => patch.grid().points().iter().all(|w| on(w.point())),
            _ => false,
        };
        if in_plane {
            flat.push(face)
        } else {
            curved.push(face)
        }
    }
    (flat, curved)
}

fn area_of(model: &Model, faces: &[Shape]) -> f64 {
    faces
        .iter()
        .map(|f| {
            let a = surface_properties(model, f, Deflection::default(), T).unwrap();
            assert_eq!(a.deflection, 0.0, "a face's area was measured off a mesh");
            a.mass
        })
        .sum()
}

/// Every face of `converted` holds, along each of its trims, points of the
/// input's surfaces, which `on` measures the distance to in closed form:
/// the converted patch is the input's surface restated, and each trim
/// lifted through it stands where the input's face does.
fn holds_the_same_points(model: &Model, converted: &Shape, on: &dyn Fn(Point) -> f64, what: &str) {
    for face in explore_unique(model, converted, ShapeType::Face).unwrap() {
        let id = model.node(&face).unwrap().data().as_face().unwrap().surface;
        let surface = model.geometry().surface(id).unwrap();
        let placement = face.transform(model.datums()).unwrap();
        for edge in explore_unique(model, &face, ShapeType::Edge).unwrap() {
            let data = model.node(&edge).unwrap().data().as_edge().unwrap();
            for repr in &data.representations {
                let (pcurves, own) = match repr {
                    EdgeRepr::PCurve {
                        curve,
                        surface: s,
                        range,
                        ..
                    } if *s == id => (vec![*curve], *range),
                    EdgeRepr::Seam {
                        forward,
                        reversed,
                        surface: s,
                        range,
                        ..
                    } if *s == id => (vec![*forward, *reversed], *range),
                    _ => continue,
                };
                for pc in pcurves {
                    let pc = model.geometry().pcurve(pc).unwrap();
                    for k in 0..=8 {
                        let t = own.0 + (own.1 - own.0) * f64::from(k) / 8.0;
                        let q = pc.point_at(t, T).unwrap();
                        let p = placement.apply(surface.point_at(q.x, q.y, T).unwrap());
                        assert!(
                            on(p) <= 1e-9,
                            "{what}: a trim lifts to {p:?}, {} off the input's surfaces",
                            on(p)
                        );
                    }
                }
            }
        }
    }
}

/// How far `p` stands from a torus about z through the origin: from the
/// tube's circle in its own half plane, or, where the tube crosses the
/// axis (a spindle), from its circle in the opposite half plane.
fn off_torus(p: Point, big: f64, small: f64) -> f64 {
    let rho = p.x.hypot(p.y);
    let near = ((rho - big).hypot(p.z) - small).abs();
    near.min(((rho + big).hypot(p.z) - small).abs())
}

/// The area of a whole torus's face: the tube's circle turned about the
/// axis, each point at its distance `|big + small cos v|` from the axis,
/// so `2 pi small` times the integral of that over the circle. Where the
/// tube crosses the axis (a spindle), the distance changes sign at
/// `cos v = -big / small`.
fn torus_face_area(big: f64, small: f64) -> f64 {
    let around = if big >= small {
        TAU * big
    } else {
        let v0 = (-big / small).acos();
        2.0 * (2.0 * big).mul_add(v0, 2.0 * small * v0.sin()) - 2.0 * PI * big
    };
    TAU * small * around
}

/// A torus cut through its centre by a plane tilted from its equator:
/// whatever the tilt, the half kept takes half the volume and half the
/// torus's area, by the half turn about the centre carrying it onto the
/// other half. The cut's trims are fitted curves running round the tube and
/// across both closures of the torus's chart, at every longitude.
#[test]
fn a_torus_cut_through_its_centre_converts_to_half_its_closed_form() {
    // A ring, and a spindle whose tube crosses the axis. The volume a
    // spindle's face bounds counts the part the tube sweeps twice twice,
    // as Pappus's theorem does.
    for (big, small) in [(3.0, 1.0), (1.0, 1.5)] {
        for (toward, tilt) in [(0.0, 0.3), (0.0, 1.2), (PI, 0.3), (2.0, 0.7), (-0.5, 0.2)] {
            for chart in [0.0, 1.0, PI] {
                let what = format!(
                    "torus {big} by {small} cut toward {toward} tilted {tilt}, chart from {chart}"
                );
                let mut model = Model::new();
                let torus = make_torus(&mut model, Frame::WORLD, big, small, T)
                    .unwrap()
                    .shape;
                rechartered(&mut model, &torus, chart);
                let normal = tilted(toward, tilt);
                let side = beyond(&mut model, Point::ORIGIN, normal);
                let half = ogeom::boolean::common(&mut model, &torus, &side, T)
                    .unwrap()
                    .shape;
                halves_to(&mut model, &half, Point::ORIGIN, normal, big, small, &what);
            }
        }
    }
}

/// `half`, a torus about z cut through its centre, converted: valid, every
/// trim in its chart, half the volume and half the curved area, the flat
/// face as the input measures it, and the same points.
fn halves_to(
    model: &mut Model,
    half: &Shape,
    centre: Point,
    normal: Direction,
    big: f64,
    small: f64,
    what: &str,
) {
    let input = check(model, half, T).unwrap();
    assert!(input.is_valid(), "{what}: the input is broken: {input}");
    let (flat, curved) = split_by_plane(model, half, centre, normal);
    let curved_area = 0.5 * torus_face_area(big, small);
    let flat_area = area_of(model, &flat);
    assert!(
        (area_of(model, &curved) - curved_area).abs() <= curved_area * 1e-7,
        "{what}: the input's curved area"
    );
    let converted = to_nurbs(model, half, T)
        .unwrap_or_else(|e| panic!("{what}: {e}"))
        .shape;
    held_to(
        model,
        &converted,
        PI * PI * big * small * small,
        curved_area + flat_area,
        what,
    );
    let (_, curved) = split_by_plane(model, &converted, centre, normal);
    assert!(
        (area_of(model, &curved) - curved_area).abs() <= curved_area * 1e-7,
        "{what}: curved area {} against {curved_area}",
        area_of(model, &curved)
    );
    holds_the_same_points(
        model,
        &converted,
        &|p| off_torus(p, big, small).min((p - centre).dot(normal.vector()).abs()),
        what,
    );
}

/// The cube on one side of a tilted plane through a ring's centre, less
/// the ring: the half of the ring's face inside the cube faces inward, its
/// fitted trims across both closures of its chart.
#[test]
fn a_cube_less_a_torus_half_converts_with_the_torus_face_inward() {
    for (toward, tilt) in [(0.0, 0.3), (2.0, 0.7)] {
        for chart in [0.0, PI] {
            let what =
                format!("cube less a ring toward {toward} tilted {tilt}, chart from {chart}");
            let mut model = Model::new();
            let torus = make_torus(&mut model, Frame::WORLD, 3.0, 1.0, T)
                .unwrap()
                .shape;
            rechartered(&mut model, &torus, chart);
            let normal = tilted(toward, tilt);
            let side = beyond(&mut model, Point::ORIGIN, normal);
            let hollow = ogeom::boolean::cut(&mut model, &side, &torus, T)
                .unwrap()
                .shape;
            assert!(check(&model, &hollow, T).unwrap().is_valid(), "{what}");
            let (flat, _) = split_by_plane(&model, &hollow, Point::ORIGIN, normal);
            // The cube's face on the plane, less the ring's section.
            let flat_area = area_of(&model, &flat);
            let converted = to_nurbs(&mut model, &hollow, T)
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .shape;
            let half_ring = 2.0 * PI * PI * 3.0;
            held_to(
                &model,
                &converted,
                64_000.0 - PI * PI * 3.0,
                5.0 * 1600.0 + flat_area + half_ring,
                &what,
            );
            holds_the_same_points(
                &model,
                &converted,
                &|p| {
                    let q = p - Point::ORIGIN;
                    let frame_x = normal.any_perpendicular().vector();
                    let frame_y = normal.vector().cross(frame_x);
                    let (a, b, c) = (q.dot(frame_x), q.dot(frame_y), q.dot(normal.vector()));
                    [
                        (a + 20.0).abs(),
                        (a - 20.0).abs(),
                        (b + 20.0).abs(),
                        (b - 20.0).abs(),
                        c.abs(),
                        (c - 40.0).abs(),
                    ]
                    .into_iter()
                    .fold(off_torus(p, 3.0, 1.0), f64::min)
                },
                &what,
            );
        }
    }
}

/// The same halves placed by a turn off the axis, a mirror and a scale:
/// each converts to the closed form carried through its placement.
#[test]
fn a_placed_torus_half_converts_where_it_stands() {
    let tilt = unit(0.3, -0.5, 0.8);
    let placements: [(Transform, f64); 4] = [
        (
            Transform::rotation(
                Axis {
                    location: Point::new(1.0, 2.0, -0.5),
                    direction: tilt,
                },
                2.1,
            ),
            1.0,
        ),
        (
            Transform::plane_mirror(Point::new(0.5, 0.0, 0.0), unit(1.0, 0.2, 0.0)),
            1.0,
        ),
        (
            Transform::scaling(Point::new(0.5, -1.0, 0.0), 2.5, T).unwrap(),
            2.5,
        ),
        (
            Transform::scaling(Point::ORIGIN, 0.4, T).unwrap()
                * Transform::plane_mirror(Point::ORIGIN, Direction::Y),
            0.4,
        ),
    ];
    for (placement, scale) in placements {
        let what = format!("torus half under {placement:?}");
        let mut model = Model::new();
        let torus = make_torus(&mut model, Frame::WORLD, 3.0, 1.0, T)
            .unwrap()
            .shape;
        let normal = tilted(0.0, 0.3);
        let side = beyond(&mut model, Point::ORIGIN, normal);
        let half = ogeom::boolean::common(&mut model, &torus, &side, T)
            .unwrap()
            .shape;
        let at = Location::of(model.add_datum(placement));
        let placed = half.moved(&at);
        let input = check(&model, &placed, T).unwrap();
        assert!(input.is_valid(), "{what}: the input is broken: {input}");
        let (flat, _) = split_by_plane(&model, &half, Point::ORIGIN, normal);
        let flat_area = area_of(&model, &flat) * scale * scale;
        let converted = to_nurbs(&mut model, &placed, T)
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .shape;
        let curved_area = 2.0 * PI * PI * 3.0 * scale * scale;
        held_to(
            &model,
            &converted,
            PI * PI * 3.0 * scale.powi(3),
            curved_area + flat_area,
            &what,
        );
        let inverse = placement.inverse().unwrap();
        holds_the_same_points(
            &model,
            &converted,
            &|p| {
                let q = inverse.apply(p);
                (off_torus(q, 3.0, 1.0).min(q.to_vector().dot(normal.vector()).abs())) * scale
            },
            &what,
        );
    }
}

/// The issue's own piece: a box of side 1.2 about a point on the ring's
/// outer equator, on its chart's origin both ways, against the input's
/// exact measure; and beside it the boxes about the inner equator and the
/// top, which cross one closure only.
#[test]
fn a_ring_piece_across_both_chart_origins_converts_as_the_input_measures() {
    for centre in [
        Point::new(4.0, 0.0, 0.0),
        Point::new(2.0, 0.0, 0.0),
        Point::new(3.0, 0.0, 1.0),
    ] {
        for chart in [0.0, 1.0, PI] {
            let what = format!("box about {centre:?}, chart from {chart}");
            let mut model = Model::new();
            let torus = make_torus(&mut model, Frame::WORLD, 3.0, 1.0, T)
                .unwrap()
                .shape;
            rechartered(&mut model, &torus, chart);
            let corner = centre - Vector::new(0.6, 0.6, 0.6);
            let frame = Frame::new(corner, Direction::Z, Direction::X, T).unwrap();
            let cube = make_box(&mut model, frame, (1.2, 1.2, 1.2), T)
                .unwrap()
                .shape;
            let piece = ogeom::boolean::common(&mut model, &torus, &cube, T)
                .unwrap()
                .shape;
            assert!(check(&model, &piece, T).unwrap().is_valid(), "{what}");
            let v = volume_properties(&model, &piece, Deflection::default(), T).unwrap();
            let a = surface_properties(&model, &piece, Deflection::default(), T).unwrap();
            assert_eq!((v.deflection, a.deflection), (0.0, 0.0), "{what}");
            let converted = to_nurbs(&mut model, &piece, T)
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .shape;
            held_to(&model, &converted, v.mass, a.mass, &what);
            holds_the_same_points(
                &model,
                &converted,
                &|p| {
                    let walls = [
                        (p.x - corner.x).abs(),
                        (p.x - corner.x - 1.2).abs(),
                        (p.y - corner.y).abs(),
                        (p.y - corner.y - 1.2).abs(),
                        (p.z - corner.z).abs(),
                        (p.z - corner.z - 1.2).abs(),
                    ];
                    walls.into_iter().fold(off_torus(p, 3.0, 1.0), f64::min)
                },
                &what,
            );
        }
    }
}

/// The section of a torus's tube, the disc of radius `r` about the middle
/// of the tube, inside the band `z0..z1` and outward of the tube's middle
/// (`outer`) or across the whole tube: its area, its first moment outward,
/// and the turn of the tube's circle it holds on the outside and inside.
struct Section {
    area: f64,
    moment: f64,
    /// `(v0, v1)` of the arc on the outside of the tube.
    arc: (f64, f64),
    outer: bool,
    z: (f64, f64),
    r: f64,
}

impl Section {
    fn new(r: f64, z: (f64, f64), outer: bool) -> Self {
        let clamp = |z: f64| z.clamp(-r, r);
        let (z0, z1) = (clamp(z.0), clamp(z.1));
        let s = |z: f64| (r * r - z * z).max(0.0).sqrt();
        let f = |z: f64| 0.5 * (z * s(z) + r * r * (z / r).asin());
        let g = |z: f64| 0.5 * (r * r * z - z * z * z / 3.0);
        let (area, moment) = if outer {
            (f(z1) - f(z0), g(z1) - g(z0))
        } else {
            (2.0 * (f(z1) - f(z0)), 0.0)
        };
        Self {
            area,
            moment,
            arc: ((z0 / r).asin(), (z1 / r).asin()),
            outer,
            z: (z0, z1),
            r,
        }
    }

    /// The volume and the area of the part of a torus of ring radius `big`
    /// over `turn` of longitude whose sections are this one.
    fn piece(&self, big: f64, turn: f64) -> (f64, f64) {
        let r = self.r;
        let (v0, v1) = self.arc;
        let (z0, z1) = self.z;
        let volume = turn * (big * self.area + self.moment);
        let half_chord = |z: f64| (r * r - z * z).max(0.0).sqrt();
        let mut area = turn * r * (big * (v1 - v0) + (z1 - z0));
        if self.outer {
            area += turn * big * (z1 - z0);
        } else {
            area += turn * r * (big * (v1 - v0) - (z1 - z0));
        }
        for z in [z0, z1] {
            let w = half_chord(z);
            area += if self.outer {
                0.5 * turn * ((big + w).powi(2) - big * big)
            } else {
                2.0 * turn * big * w
            };
        }
        if turn < TAU {
            area += 2.0 * self.area;
        }
        (volume, area)
    }
}

/// A solid turned about z from the rectangle `x0..x1` by `z0..z1` of the
/// xz plane, over `turn` from longitude `from`.
fn turned_block(
    model: &mut Model,
    (x0, x1): (f64, f64),
    (z0, z1): (f64, f64),
    from: f64,
    turn: f64,
) -> Shape {
    let corners = [(x0, z0), (x1, z0), (x1, z1), (x0, z1)].map(|(x, z)| Point::new(x, 0.0, z));
    let wire = make_polygon(model, &corners, true, T).unwrap().shape;
    let plane = Frame::new(Point::ORIGIN, -Direction::Y, Direction::X, T).unwrap();
    let face = make_face(
        model,
        PlaneSurface::new(Plane::new(plane)).into(),
        &[wire],
        T,
    )
    .unwrap()
    .shape;
    let block = make_revolution(model, &face, z_axis(), turn, T)
        .unwrap()
        .shape;
    let at = Location::of(model.add_datum(Transform::rotation(z_axis(), from)));
    block.moved(&at)
}

/// A circle of radius `small` about `(big, 0, 0)` in the xz plane, turned
/// whole about z: a torus whose surface is a revolution.
fn turned_ring(model: &mut Model, big: f64, small: f64) -> Shape {
    let plane = Frame::new(Point::new(big, 0.0, 0.0), -Direction::Y, Direction::X, T).unwrap();
    let circle: ogeom::geom::Curve = CircleCurve::new(Circle::new(plane, small, T).unwrap()).into();
    let edge = ogeom::algo::make_edge(model, circle, (0.0, TAU), T)
        .unwrap()
        .shape;
    let wire = ogeom::algo::make_wire(model, &[edge], T).unwrap().shape;
    let disc_plane = Frame::new(Point::ORIGIN, -Direction::Y, Direction::X, T).unwrap();
    let disc = make_face(
        model,
        PlaneSurface::new(Plane::new(disc_plane)).into(),
        &[wire],
        T,
    )
    .unwrap()
    .shape;
    make_revolution(model, &disc, z_axis(), TAU, T)
        .unwrap()
        .shape
}

/// Pieces of a ring R 3 r 1 over a span of longitude and a band of the
/// tube, crossing neither of the chart's origins, one or both, over more
/// than half a turn and all the way round either way, on a torus and on a
/// circle turned about the axis, kept and cut away from the block (the
/// torus's face then faces inward), each against Pappus.
#[test]
fn ring_pieces_across_neither_one_or_both_chart_origins_convert_to_pappus() {
    // (longitude from, turn, band, outer half of the tube only)
    let pieces: [(f64, f64, (f64, f64), bool); 8] = [
        (0.5, 1.0, (0.2, 0.7), true),
        (-0.4, 0.8, (0.2, 0.7), true),
        (0.5, 1.0, (-0.5, 0.6), true),
        (-0.4, 0.8, (-0.5, 0.6), true),
        (-2.0, 4.0, (-0.5, 0.6), true),
        (0.0, TAU, (-0.5, 0.6), true),
        (-0.4, 0.8, (-2.0, 2.0), false),
        (-0.4, 0.8, (-0.5, 0.6), false),
    ];
    for piece in pieces {
        piece_converts_to_pappus((3.0, 1.0), piece, true);
    }
}

/// Outer pieces of a horn torus, whose tube touches the axis, and of a
/// spindle, whose tube crosses it, across both chart origins.
#[test]
fn horn_and_spindle_pieces_across_both_chart_origins_convert_to_pappus() {
    for torus in [(1.0, 1.0), (1.0, 1.5)] {
        for piece in [
            (-0.4, 0.8, (-0.5, 0.6), true),
            (-2.0, 4.0, (-0.5, 0.6), true),
        ] {
            piece_converts_to_pappus(torus, piece, false);
        }
    }
}

/// The piece of the torus `(big, small)` over `turn` of longitude from
/// `from`, its sections the tube's disc inside `band` and outward of the
/// tube's middle (`outer`) or across it, kept and cut away from the block
/// turned about the axis, converted and held to Pappus; on a circle turned
/// about the axis too where `also_revolved`.
fn piece_converts_to_pappus(
    (big, small): (f64, f64),
    (from, turn, band, outer): (f64, f64, (f64, f64), bool),
    also_revolved: bool,
) {
    let section = Section::new(small, band, outer);
    let (volume, area) = section.piece(big, turn);
    let x = (if outer { 0.0 } else { -2.0 } + big, big + 2.0);
    let tool_z = (band.0.max(-1.5), band.1.min(1.5));
    let kinds: &[bool] = if also_revolved {
        &[false, true]
    } else {
        &[false]
    };
    for &revolved in kinds {
        for chart in [0.0, 1.0, PI] {
            if revolved && chart != 0.0 {
                continue;
            }
            let what = format!(
                "torus {big} by {small}, piece from {from} over {turn}, band {band:?}, \
                 outer {outer}, revolved {revolved}, chart from {chart}"
            );
            let mut model = Model::new();
            let ring = if revolved {
                turned_ring(&mut model, big, small)
            } else {
                let ring = make_torus(&mut model, Frame::WORLD, big, small, T)
                    .unwrap()
                    .shape;
                rechartered(&mut model, &ring, chart);
                ring
            };
            let block = turned_block(&mut model, x, tool_z, from, turn.min(TAU));
            let piece = ogeom::boolean::common(&mut model, &ring, &block, T)
                .unwrap()
                .shape;
            assert!(check(&model, &piece, T).unwrap().is_valid(), "{what}");
            let converted = to_nurbs(&mut model, &piece, T)
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .shape;
            held_to(&model, &converted, volume, area, &what);
            // The block less the ring: the ring's face inward.
            let (bx, bz) = (x.1 * x.1 - x.0 * x.0, tool_z.1 - tool_z.0);
            let block_volume = 0.5 * turn * bx * bz;
            let mut block_area = turn * (x.0 + x.1) * bz + turn * bx;
            if turn < TAU {
                block_area += 2.0 * (x.1 - x.0) * bz;
            }
            let torus_part = torus_area_in(&section, big, turn);
            let hollowed = ogeom::boolean::cut(&mut model, &block, &ring, T)
                .unwrap()
                .shape;
            assert!(check(&model, &hollowed, T).unwrap().is_valid(), "{what}");
            let converted = to_nurbs(&mut model, &hollowed, T)
                .unwrap_or_else(|e| panic!("{what}, cut: {e}"))
                .shape;
            held_to(
                &model,
                &converted,
                block_volume - volume,
                block_area - area + 2.0 * torus_part,
                &format!("{what}, cut"),
            );
        }
    }
}

/// The area of a torus's own face inside the block whose sections are
/// `section`, over `turn`.
fn torus_area_in(section: &Section, big: f64, turn: f64) -> f64 {
    let (v0, v1) = section.arc;
    let (z0, z1) = section.z;
    let r = section.r;
    let outer = turn * r * (big * (v1 - v0) + (z1 - z0));
    if section.outer {
        outer
    } else {
        outer + turn * r * (big * (v1 - v0) - (z1 - z0))
    }
}

/// A ring piece across both chart origins with a pocket cut into its face
/// from outside, the pocket's rim a loop across both origins too.
#[test]
fn a_ring_piece_with_a_hole_across_both_chart_origins_converts_to_pappus() {
    let (big, small) = (3.0, 1.0);
    let (turn, band) = (0.8, (-0.5, 0.6));
    let section = Section::new(small, band, true);
    let (volume, area) = section.piece(big, turn);
    // The pocket: outward of 0.6 from the tube's middle, within 0.3 of the
    // equator, over 0.4 of longitude about the chart's origin.
    let (xa, c, d) = (0.6_f64, 0.3_f64, 0.2_f64);
    let s = |z: f64| (small * small - z * z).sqrt();
    let f = |z: f64| 0.5 * (z * s(z) + small * small * (z / small).asin());
    let g = |z: f64| 0.5 * (small * small * z - z * z * z / 3.0);
    let pocket_area = 2.0 * f(c) - 2.0 * c * xa;
    let pocket_moment = 2.0 * g(c) - c * xa * xa;
    let pocket_volume = 2.0 * d * (big * pocket_area + pocket_moment);
    let vc = (c / small).asin();
    let pocket_torus = 2.0 * d * small * (2.0 * big * vc + 2.0 * c);
    let pocket_whole = pocket_torus
        + 2.0 * d * ((big + s(c)).powi(2) - (big + xa).powi(2))
        + 2.0 * d * (big + xa) * 2.0 * c
        + 2.0 * pocket_area;
    for chart in [0.0, 1.0, PI] {
        let what = format!("pocketed piece, chart from {chart}");
        let mut model = Model::new();
        let ring = make_torus(&mut model, Frame::WORLD, big, small, T)
            .unwrap()
            .shape;
        rechartered(&mut model, &ring, chart);
        let block = turned_block(&mut model, (big, big + 2.0), band, -turn / 2.0, turn);
        let piece = ogeom::boolean::common(&mut model, &ring, &block, T)
            .unwrap()
            .shape;
        let pocket = turned_block(&mut model, (big + xa, big + 2.0), (-c, c), -d, 2.0 * d);
        let holed = ogeom::boolean::cut(&mut model, &piece, &pocket, T)
            .unwrap()
            .shape;
        assert!(check(&model, &holed, T).unwrap().is_valid(), "{what}");
        let converted = to_nurbs(&mut model, &holed, T)
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .shape;
        held_to(
            &model,
            &converted,
            volume - pocket_volume,
            area + pocket_whole - 2.0 * pocket_torus,
            &what,
        );
    }
}

/// Halves of a ball, a drum and a ring turned from a circle, cut through
/// their centres by tilted planes, and a wedge of a frustum across its
/// chart's origin: each against its closed form.
#[test]
fn other_closed_surfaces_cut_across_their_chart_origins_convert_to_closed_forms() {
    for (toward, tilt) in [(0.0, 0.4), (PI, 1.0), (2.0, 0.2)] {
        let normal = tilted(toward, tilt);
        // A ball of radius 2.
        let mut model = Model::new();
        let ball = make_sphere(&mut model, Frame::WORLD, 2.0, T).unwrap().shape;
        let side = beyond(&mut model, Point::ORIGIN, normal);
        let half = ogeom::boolean::common(&mut model, &ball, &side, T)
            .unwrap()
            .shape;
        let what = format!("ball toward {toward} tilted {tilt}");
        assert!(check(&model, &half, T).unwrap().is_valid(), "{what}");
        let converted = to_nurbs(&mut model, &half, T)
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .shape;
        held_to(&model, &converted, 16.0 * PI / 3.0, 12.0 * PI, &what);
        holds_the_same_points(
            &model,
            &converted,
            &|p| {
                (p.to_vector().magnitude() - 2.0)
                    .abs()
                    .min(p.to_vector().dot(normal.vector()).abs())
            },
            &what,
        );
        // A drum of radius 1 and height 6 about its middle; the cut stays
        // clear of the ends while tan(tilt) < 3.
        let mut model = Model::new();
        let base = Frame::new(Point::new(0.0, 0.0, -3.0), Direction::Z, Direction::X, T).unwrap();
        let drum = make_cylinder(&mut model, base, 1.0, 6.0, T).unwrap().shape;
        let normal = tilted(toward, PI / 2.0 - tilt);
        let side = beyond(&mut model, Point::ORIGIN, normal);
        let half = ogeom::boolean::common(&mut model, &drum, &side, T)
            .unwrap()
            .shape;
        let what = format!("drum toward {toward} tilted {tilt}");
        assert!(check(&model, &half, T).unwrap().is_valid(), "{what}");
        let converted = to_nurbs(&mut model, &half, T)
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .shape;
        // Half the wall, one end, and the ellipse the cut leaves.
        let ellipse = PI / normal.vector().z.abs();
        held_to(&model, &converted, 3.0 * PI, 6.0 * PI + PI + ellipse, &what);
        // A ring turned from a circle.
        let mut model = Model::new();
        let ring = turned_ring(&mut model, 3.0, 1.0);
        let normal = tilted(toward, tilt);
        let side = beyond(&mut model, Point::ORIGIN, normal);
        let half = ogeom::boolean::common(&mut model, &ring, &side, T)
            .unwrap()
            .shape;
        halves_to(
            &mut model,
            &half,
            Point::ORIGIN,
            normal,
            3.0,
            1.0,
            &format!("turned ring toward {toward} tilted {tilt}"),
        );
    }
    // A frustum r 2 to 1 over height 3, the wedge of it within 0.6 of its
    // chart's origin either way: a share of its volume and of its walls.
    let mut model = Model::new();
    let cone = make_cone(&mut model, Frame::WORLD, 2.0, 1.0, 3.0, T)
        .unwrap()
        .shape;
    let block = turned_block(&mut model, (0.0, 5.0), (-1.0, 4.0), -0.6, 1.2);
    let wedge = ogeom::boolean::common(&mut model, &cone, &block, T)
        .unwrap()
        .shape;
    let share = 1.2 / TAU;
    let slant = 10.0_f64.sqrt();
    // Each side is the trapezoid from the axis out to the wall.
    let area = share * (PI * (3.0 * slant + 5.0)) + 2.0 * 0.5 * (2.0 + 1.0) * 3.0;
    let converted = to_nurbs(&mut model, &wedge, T).unwrap().shape;
    held_to(&model, &converted, share * 7.0 * PI, area, "frustum wedge");
}
