//! Shapes converted to splines with their seams and rims off their
//! surfaces' own chart origins: a converted surface closes without
//! repeating, so every trim must lie inside its one period, and the
//! converted solid must measure, classify, mesh and cut as its closed form
//! says, at every phase round the turn.
//!
//! The faces stand where a reader leaves them: each surface is stated on a
//! frame turned about its axis, so the face's seam stands at chart column
//! `-phase` rather than at the chart's start, and its trims are moved with
//! it to name the same points.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use std::f64::consts::{PI, TAU};

use ogeom::algo::{
    Containment, check, classify_in_solid_exact, general_transformed_shape, make_cone,
    make_cylinder, make_edge, make_edge_between, make_face_with_pcurves, make_shell, make_solid,
    make_sphere, make_torus, surface_properties, to_nurbs, to_nurbs_within, torus_face_seamed_at,
    volume_properties,
};
use ogeom::core::Tolerances;
use ogeom::geom::{
    CircleCurve, Curve, Curve2d as _, CylinderSurface, EllipseCurve, LineCurve, PlanarCurve,
    PlaneSurface, Surface as _, SurfaceGeometry, Transformable as _,
};
use ogeom::math::{
    Axis, Circle, Cylinder, Direction, Ellipse, Frame, GeneralTransform, Plane, Point, Transform,
    Transform2, Vector, Vector2,
};
use ogeom::mesh::Deflection;
use ogeom::topo::{EdgeRepr, Location, Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// Rim phases all round the turn: every eighth, half a turn exactly, and a
/// few ulp either side of it.
fn phases() -> Vec<f64> {
    let mut out: Vec<f64> = (0..8).map(|k| TAU * f64::from(k) / 8.0).collect();
    let mut below = PI;
    let mut above = PI;
    for _ in 0..3 {
        below = below.next_down();
        above = above.next_up();
        out.push(below);
        out.push(above);
    }
    out.push(TAU.next_down());
    out
}

fn frame_at(z: f64, angle: f64) -> Frame {
    let x = Direction::new(Vector::new(angle.cos(), angle.sin(), 0.0), T).unwrap();
    Frame::new(Point::new(0.0, 0.0, z), Direction::Z, x, T).unwrap()
}

fn z_axis() -> Axis {
    Axis {
        location: Point::ORIGIN,
        direction: Direction::Z,
    }
}

/// Every curved face of `solid` restated on its surface turned `turn` about
/// world z: the same points, the chart's origin `turn` further round, and
/// every trim on it moved along its `u` to name the points it named.
pub(crate) fn rechartered(model: &mut Model, solid: &Shape, turn: f64) {
    let rotation = Transform::rotation(z_axis(), turn);
    for face in explore_unique(model, solid, ShapeType::Face).unwrap() {
        let old = model.node(&face).unwrap().data().as_face().unwrap().surface;
        let surface = model.geometry().surface(old).unwrap().clone();
        if matches!(surface, SurfaceGeometry::Plane(_)) {
            continue;
        }
        let turned = surface.clone().transformed(&rotation, T).unwrap();
        // The turned chart runs either way round the axis, as its frame's
        // hand has it.
        let ((u0, u1), (v0, v1)) = surface.domain();
        let (u, v) = (u0 + (u1 - u0) * 0.3, v0 + (v1 - v0) * 0.4);
        let at = surface.point_at(u, v, T).unwrap();
        let back = if turned.point_at(u - turn, v, T).unwrap().distance(at) < 1e-9 {
            -turn
        } else {
            assert!(turned.point_at(u + turn, v, T).unwrap().distance(at) < 1e-9);
            turn
        };
        let shift = Transform2::translation(Vector2::new(back, 0.0));
        let new = model.geometry_mut().add_surface(turned);
        let NodeData::Face(data) = model.node_mut(&face).unwrap().data_mut() else {
            panic!("not a face")
        };
        data.surface = new;
        for edge in explore_unique(model, &face, ShapeType::Edge).unwrap() {
            let held = model
                .node(&edge)
                .unwrap()
                .data()
                .as_edge()
                .unwrap()
                .representations
                .clone();
            let mut moved = Vec::new();
            for repr in held {
                let mut shifted = |id| {
                    let curve = model.geometry().pcurve(id).unwrap().transformed(&shift, T);
                    model.geometry_mut().add_pcurve(curve.unwrap())
                };
                moved.push(match repr {
                    EdgeRepr::PCurve {
                        curve,
                        surface,
                        location,
                        range,
                    } if surface == old => EdgeRepr::PCurve {
                        curve: shifted(curve),
                        surface: new,
                        location,
                        range,
                    },
                    EdgeRepr::Seam {
                        forward,
                        reversed,
                        surface,
                        location,
                        range,
                    } if surface == old => EdgeRepr::Seam {
                        forward: shifted(forward),
                        reversed: shifted(reversed),
                        surface: new,
                        location,
                        range,
                    },
                    other => other,
                });
            }
            let NodeData::Edge(data) = model.node_mut(&edge).unwrap().data_mut() else {
                panic!("not an edge")
            };
            data.representations = moved.into_iter().collect();
        }
    }
}

/// The least and greatest `u` and `v` a trim takes, read off its form: a
/// line's ends, a spline's control hull, a conic's circle or box.
fn reach(curve: &PlanarCurve, range: (f64, f64)) -> ((f64, f64), (f64, f64)) {
    let mut lo = Point::new(f64::INFINITY, f64::INFINITY, 0.0);
    let mut hi = Point::new(f64::NEG_INFINITY, f64::NEG_INFINITY, 0.0);
    let mut hold = |x: f64, y: f64| {
        lo = Point::new(lo.x.min(x), lo.y.min(y), 0.0);
        hi = Point::new(hi.x.max(x), hi.y.max(y), 0.0);
    };
    match curve {
        PlanarCurve::Line(_) => {
            for t in [range.0, range.1] {
                let p = curve.point_at(t, T).unwrap();
                hold(p.x, p.y);
            }
        }
        PlanarCurve::BSpline(b) => {
            for c in b.control_points() {
                assert!(c.weight > 0.0);
                hold(c.scaled.x / c.weight, c.scaled.y / c.weight);
            }
        }
        PlanarCurve::Circle(c) => {
            let (centre, r) = (c.circle().centre(), c.circle().radius());
            hold(centre.x - r, centre.y - r);
            hold(centre.x + r, centre.y + r);
        }
        PlanarCurve::Ellipse(e) => {
            let (centre, r) = (e.ellipse().centre(), e.ellipse().major_radius());
            hold(centre.x - r, centre.y - r);
            hold(centre.x + r, centre.y + r);
        }
        PlanarCurve::Trimmed(t) => {
            let ((a, b), (c, d)) = reach(t.basis(), t.basis().domain());
            hold(a, c);
            hold(b, d);
        }
        other => panic!("a converted trim of an unexpected form: {other:?}"),
    }
    ((lo.x, hi.x), (lo.y, hi.y))
}

/// How far any trim of any face of `shape` reaches outside its surface's
/// chart.
fn furthest_outside(model: &Model, shape: &Shape) -> f64 {
    let mut worst: f64 = 0.0;
    for face in explore_unique(model, shape, ShapeType::Face).unwrap() {
        let id = model.node(&face).unwrap().data().as_face().unwrap().surface;
        let ((u0, u1), (v0, v1)) = model.geometry().surface(id).unwrap().domain();
        for edge in explore_unique(model, &face, ShapeType::Edge).unwrap() {
            let data = model.node(&edge).unwrap().data().as_edge().unwrap();
            for repr in &data.representations {
                let (ids, range) = match repr {
                    EdgeRepr::PCurve {
                        curve,
                        surface,
                        range,
                        ..
                    } if *surface == id => (vec![*curve], *range),
                    EdgeRepr::Seam {
                        forward,
                        reversed,
                        surface,
                        range,
                        ..
                    } if *surface == id => (vec![*forward, *reversed], *range),
                    _ => continue,
                };
                for pc in ids {
                    let ((a, b), (c, d)) = reach(model.geometry().pcurve(pc).unwrap(), range);
                    worst = worst.max(u0 - a).max(b - u1).max(v0 - c).max(d - v1);
                }
            }
        }
    }
    worst
}

/// `shape` converted, valid, with every trim in its chart, measuring
/// `volume` and `area` on its exact surfaces.
fn converts_to(model: &mut Model, shape: &Shape, volume: f64, area: f64, what: &str) -> Shape {
    let original = check(model, shape, T).unwrap();
    assert!(
        original.is_valid(),
        "{what}: the input is broken: {original}"
    );
    let converted = to_nurbs(model, shape, T)
        .unwrap_or_else(|e| panic!("{what}: {e}"))
        .shape;
    held_to(model, &converted, volume, area, what);
    converted
}

pub(crate) fn held_to(model: &Model, converted: &Shape, volume: f64, area: f64, what: &str) {
    let diagnosis = check(model, converted, T).unwrap();
    assert!(diagnosis.is_valid(), "{what}: {diagnosis}");
    let outside = furthest_outside(model, converted);
    assert!(
        outside <= 1e-9,
        "{what}: a trim reaches {outside} outside its chart"
    );
    let v = volume_properties(model, converted, Deflection::default(), T).unwrap();
    assert_eq!(
        v.deflection, 0.0,
        "{what}: the volume was measured off a mesh"
    );
    assert!(
        (v.mass - volume).abs() <= volume * 1e-9,
        "{what}: volume {} against {volume}",
        v.mass
    );
    let a = surface_properties(model, converted, Deflection::default(), T).unwrap();
    assert_eq!(
        a.deflection, 0.0,
        "{what}: the area was measured off a mesh"
    );
    // The area's quadrature settles to a few parts in a billion; a trim
    // in the wrong period moves it by a share of a face.
    assert!(
        (a.mass - area).abs() <= area * 1e-7,
        "{what}: area {} against {area}",
        a.mass
    );
}

/// A drum, a frustum, a ball and a ring, each with its seam a phase round
/// from its chart's origin, convert to their closed forms at every phase.
#[test]
fn seams_off_the_chart_origin_convert_to_the_closed_form_at_every_phase() {
    let slant = 10.0_f64.sqrt();
    #[allow(clippy::type_complexity, reason = "test table")]
    let kinds: [(&str, fn(&mut Model) -> Shape, f64, f64); 4] = [
        (
            "drum",
            |m| make_cylinder(m, Frame::WORLD, 2.0, 3.0, T).unwrap().shape,
            12.0 * PI,
            20.0 * PI,
        ),
        (
            "frustum",
            |m| make_cone(m, Frame::WORLD, 2.0, 1.0, 3.0, T).unwrap().shape,
            7.0 * PI,
            PI * (3.0 * slant + 5.0),
        ),
        (
            "ball",
            |m| make_sphere(m, Frame::WORLD, 2.0, T).unwrap().shape,
            32.0 * PI / 3.0,
            16.0 * PI,
        ),
        (
            "ring",
            |m| make_torus(m, Frame::WORLD, 3.0, 1.0, T).unwrap().shape,
            6.0 * PI * PI,
            12.0 * PI * PI,
        ),
    ];
    for (name, make, volume, area) in kinds {
        for phase in phases() {
            let mut model = Model::new();
            let solid = make(&mut model);
            rechartered(&mut model, &solid, phase);
            converts_to(
                &mut model,
                &solid,
                volume,
                area,
                &format!("{name} at {phase}"),
            );
        }
    }
}

/// A ring whose seam round the axis is the parallel at tube angle `v0`, so
/// its chart's second direction closes away from its seam, converts to the
/// closed form at every tube angle, with its seam along the axis off the
/// origin too.
#[test]
fn a_ring_seamed_round_the_tube_off_its_chart_origin_converts_in_either_direction() {
    for v0 in phases() {
        for turn in [0.0, PI] {
            let mut model = Model::new();
            let face = torus_face_seamed_at(&mut model, Frame::WORLD, 3.0, 1.0, v0, T).unwrap();
            let shell = make_shell(&mut model, &[face]).unwrap().shape;
            let solid = make_solid(&mut model, &[shell]).unwrap().shape;
            rechartered(&mut model, &solid, turn);
            converts_to(
                &mut model,
                &solid,
                6.0 * PI * PI,
                12.0 * PI * PI,
                &format!("ring at tube angle {v0}, turned {turn}"),
            );
        }
    }
}

/// An ellipse turned about the axis, its edge starting `start` round the
/// ellipse and its seam along the axis `turn` round: a surface of
/// revolution closed both ways, converted to its closed form.
#[test]
fn a_turned_ellipse_converts_with_its_seams_anywhere_round_either_way() {
    let (centre, a, b) = (4.0, 1.5, 1.0);
    let perimeter =
        ogeom::math::integrate(|t: f64| (a * t.sin()).hypot(b * t.cos()), 0.0, TAU, 1e-14).unwrap();
    // Pappus: the section's area and its rim's length carried round the
    // circle their centroid draws.
    let volume = TAU * centre * PI * a * b;
    let area = TAU * centre * perimeter;
    for start in [0.0, PI / 3.0, PI, PI.next_up(), 1.75 * PI] {
        for turn in [0.0, PI, 0.25 * PI] {
            let mut model = Model::new();
            let plane =
                Frame::new(Point::new(centre, 0.0, 0.0), Direction::Y, Direction::X, T).unwrap();
            let ellipse = EllipseCurve::new(Ellipse::new(plane, a, b, T).unwrap());
            let rim = make_edge(&mut model, ellipse.into(), (start, start + TAU), T)
                .unwrap()
                .shape;
            let section = make_face_with_pcurves(
                &mut model,
                PlaneSurface::new(Plane::new(plane)).into(),
                &[vec![rim]],
                T,
            )
            .unwrap()
            .shape;
            let solid = ogeom::algo::sweep::make_revolution(&mut model, &section, z_axis(), TAU, T)
                .unwrap()
                .shape;
            rechartered(&mut model, &solid, turn);
            converts_to(
                &mut model,
                &solid,
                volume,
                area,
                &format!("ellipse from {start}, turned {turn}"),
            );
        }
    }
}

fn rim(model: &mut Model, z: f64, phase: f64, pieces: usize) -> Vec<Shape> {
    let circle: Curve = CircleCurve::new(Circle::new(frame_at(z, phase), 2.0, T).unwrap()).into();
    if pieces == 1 {
        return vec![make_edge(model, circle, (0.0, TAU), T).unwrap().shape];
    }
    let point = |k: usize| {
        #[allow(clippy::cast_precision_loss, reason = "a few pieces")]
        let angle = phase + TAU * k as f64 / pieces as f64;
        Point::new(2.0 * angle.cos(), 2.0 * angle.sin(), z)
    };
    let corners: Vec<Shape> = (0..pieces)
        .map(|k| ogeom::algo::make_vertex(model, point(k)).shape)
        .collect();
    (0..pieces)
        .map(|k| {
            #[allow(clippy::cast_precision_loss, reason = "a few pieces")]
            let range = (
                TAU * k as f64 / pieces as f64,
                TAU * (k + 1) as f64 / pieces as f64,
            );
            make_edge_between(
                model,
                circle.clone(),
                range,
                &corners[k],
                &corners[(k + 1) % pieces],
                T,
            )
            .unwrap()
            .shape
        })
        .collect()
}

fn first_vertex(model: &Model, edge: &Shape) -> Shape {
    model.children_of(edge).unwrap()[0].clone()
}

/// A drum of radius 2 and height 3 on a cylinder stated about world x,
/// its wall seamed at `phase` and each rim in the given number of edges.
fn seamed_drum(model: &mut Model, phase: f64, pieces: (usize, usize)) -> Shape {
    let low = rim(model, 0.0, phase, pieces.0);
    let high = rim(model, 3.0, phase, pieces.1);
    let (va, vb) = (first_vertex(model, &low[0]), first_vertex(model, &high[0]));
    let at = |z: f64| Point::new(2.0 * phase.cos(), 2.0 * phase.sin(), z);
    let line = LineCurve::segment(at(0.0), at(3.0), T).unwrap();
    let seam = make_edge_between(model, line.into(), (0.0, 3.0), &va, &vb, T)
        .unwrap()
        .shape;
    let cylinder = Cylinder::new(Frame::WORLD, 2.0, T).unwrap();
    let wall_surface = CylinderSurface::new(cylinder, (0.0, 3.0)).unwrap();
    let mut ring = low.clone();
    ring.push(seam.clone());
    ring.extend(high.iter().rev().map(Shape::reversed));
    ring.push(seam.reversed());
    let wall = make_face_with_pcurves(model, wall_surface.into(), &[ring], T)
        .unwrap()
        .shape;
    let disc = |model: &mut Model, z: f64, edges: &[Shape]| {
        let plane = PlaneSurface::new(Plane::new(frame_at(z, 0.0)));
        make_face_with_pcurves(model, plane.into(), &[edges.to_vec()], T)
            .unwrap()
            .shape
    };
    let bottom = disc(model, 0.0, &low).reversed();
    let top = disc(model, 3.0, &high);
    let shell = make_shell(model, &[wall, bottom, top]).unwrap().shape;
    make_solid(model, &[shell]).unwrap().shape
}

/// A drum's wall seamed at any phase, its rims each one edge or split into
/// several, converts to its closed form.
#[test]
fn a_wall_seamed_anywhere_converts_whole_with_its_rims_in_one_edge_or_several() {
    for phase in phases() {
        for pieces in [(1, 1), (3, 2), (2, 4)] {
            let mut model = Model::new();
            let drum = seamed_drum(&mut model, phase, pieces);
            converts_to(
                &mut model,
                &drum,
                12.0 * PI,
                20.0 * PI,
                &format!("drum seamed at {phase}, rims in {pieces:?}"),
            );
        }
    }
}

/// A drum whose wall has no seam edge, its two rims each starting where
/// they like, has no chart of a closed spline to stand in: the conversion
/// says so instead of handing back a wall wound wrong.
#[test]
fn a_wall_with_no_seam_is_refused_by_name_at_every_phase() {
    for phase in phases() {
        for (low_at, high_at) in [(0.0, phase), (phase, 0.0), (phase, phase)] {
            let mut model = Model::new();
            let low = rim(&mut model, 0.0, low_at, 1).remove(0);
            let high = rim(&mut model, 3.0, high_at, 1).remove(0);
            let wall_surface =
                CylinderSurface::new(Cylinder::new(Frame::WORLD, 2.0, T).unwrap(), (0.0, 3.0))
                    .unwrap();
            let wall = make_face_with_pcurves(
                &mut model,
                wall_surface.into(),
                &[vec![low.clone()], vec![high.reversed()]],
                T,
            )
            .unwrap()
            .shape;
            let disc = |model: &mut Model, z: f64, edge: &Shape| {
                let plane = PlaneSurface::new(Plane::new(frame_at(z, 0.0)));
                make_face_with_pcurves(model, plane.into(), &[vec![edge.clone()]], T)
                    .unwrap()
                    .shape
            };
            let bottom = disc(&mut model, 0.0, &low).reversed();
            let top = disc(&mut model, 3.0, &high);
            let shell = make_shell(&mut model, &[wall, bottom, top]).unwrap().shape;
            let drum = make_solid(&mut model, &[shell]).unwrap().shape;
            let refused = to_nurbs(&mut model, &drum, T).map(|b| b.shape);
            let Err(e) = refused else {
                panic!("rims at {low_at} and {high_at}: a seamless wall was converted");
            };
            assert!(e.to_string().contains("no seam edge"), "{e}");
        }
    }
}

/// A tube: an outer wall seamed at one phase, a bore seamed at another and
/// facing in (a reversed face), and two annular ends.
fn tube(model: &mut Model, outer_at: f64, inner_at: f64) -> Shape {
    let wall = |model: &mut Model, radius: f64, phase: f64| {
        let at = |z: f64| Point::new(radius * phase.cos(), radius * phase.sin(), z);
        let circle = |z: f64| -> Curve {
            CircleCurve::new(Circle::new(frame_at(z, phase), radius, T).unwrap()).into()
        };
        let low = make_edge(model, circle(0.0), (0.0, TAU), T).unwrap().shape;
        let high = make_edge(model, circle(3.0), (0.0, TAU), T).unwrap().shape;
        let (va, vb) = (first_vertex(model, &low), first_vertex(model, &high));
        let line = LineCurve::segment(at(0.0), at(3.0), T).unwrap();
        let seam = make_edge_between(model, line.into(), (0.0, 3.0), &va, &vb, T)
            .unwrap()
            .shape;
        let surface =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, radius, T).unwrap(), (0.0, 3.0))
                .unwrap();
        let face = make_face_with_pcurves(
            model,
            surface.into(),
            &[vec![
                low.clone(),
                seam.clone(),
                high.reversed(),
                seam.reversed(),
            ]],
            T,
        )
        .unwrap()
        .shape;
        (face, low, high)
    };
    let (outer, outer_low, outer_high) = wall(model, 2.0, outer_at);
    let (inner, inner_low, inner_high) = wall(model, 1.0, inner_at);
    let end = |model: &mut Model, z: f64, out: &Shape, bore: &Shape| {
        let plane = PlaneSurface::new(Plane::new(frame_at(z, 0.0)));
        make_face_with_pcurves(
            model,
            plane.into(),
            &[vec![out.clone()], vec![bore.reversed()]],
            T,
        )
        .unwrap()
        .shape
    };
    let bottom = end(model, 0.0, &outer_low, &inner_low).reversed();
    let top = end(model, 3.0, &outer_high, &inner_high);
    let shell = make_shell(model, &[outer, inner.reversed(), bottom, top])
        .unwrap()
        .shape;
    make_solid(model, &[shell]).unwrap().shape
}

/// A bore is a reversed face: seamed off its chart's origin, it converts
/// facing in as it did, and the tube keeps its closed form.
#[test]
fn a_reversed_bore_seamed_anywhere_converts_facing_in() {
    let volume = PI * (4.0 - 1.0) * 3.0;
    let area = TAU * 2.0 * 3.0 + TAU * 3.0 + 2.0 * PI * 3.0;
    for phase in phases() {
        for outer_at in [0.0, phase] {
            let mut model = Model::new();
            let solid = tube(&mut model, outer_at, phase);
            converts_to(
                &mut model,
                &solid,
                volume,
                area,
                &format!("tube seamed at {outer_at} outside, {phase} in its bore"),
            );
        }
    }
}

/// A sector of a drum of radius 2 and height 3, `2 * half` wide about the
/// direction at `middle`, on a cylinder whose chart starts at world x.
fn sector(model: &mut Model, middle: f64, half: f64) -> Shape {
    let (from, to) = (middle - half, middle + half);
    let rim_at = |z: f64, angle: f64| Point::new(2.0 * angle.cos(), 2.0 * angle.sin(), z);
    let vertex = |model: &mut Model, p: Point| ogeom::algo::make_vertex(model, p).shape;
    let (o0, o1) = (
        vertex(model, Point::ORIGIN),
        vertex(model, Point::new(0.0, 0.0, 3.0)),
    );
    let (a0, b0) = (
        vertex(model, rim_at(0.0, from)),
        vertex(model, rim_at(0.0, to)),
    );
    let (a1, b1) = (
        vertex(model, rim_at(3.0, from)),
        vertex(model, rim_at(3.0, to)),
    );
    let line = |model: &mut Model, p: &Shape, q: &Shape| {
        let at = |s: &Shape| model.node(s).unwrap().data().as_vertex().unwrap().point;
        let (pa, pb) = (at(p), at(q));
        let curve = LineCurve::segment(pa, pb, T).unwrap();
        make_edge_between(model, curve.into(), (0.0, pa.distance(pb)), p, q, T)
            .unwrap()
            .shape
    };
    let arc = |model: &mut Model, z: f64, p: &Shape, q: &Shape| {
        let circle = CircleCurve::new(Circle::new(frame_at(z, from), 2.0, T).unwrap());
        make_edge_between(model, circle.into(), (0.0, 2.0 * half), p, q, T)
            .unwrap()
            .shape
    };
    let (arc0, arc1) = (arc(model, 0.0, &a0, &b0), arc(model, 3.0, &a1, &b1));
    let (oa0, ob0) = (line(model, &o0, &a0), line(model, &o0, &b0));
    let (oa1, ob1) = (line(model, &o1, &a1), line(model, &o1, &b1));
    let (la, lb, axis) = (
        line(model, &a0, &a1),
        line(model, &b0, &b1),
        line(model, &o0, &o1),
    );
    let plane_through = |origin: Point, normal: Vector, x: Vector| -> SurfaceGeometry {
        let frame = Frame::new(
            origin,
            Direction::new(normal, T).unwrap(),
            Direction::new(x, T).unwrap(),
            T,
        )
        .unwrap();
        PlaneSurface::new(Plane::new(frame)).into()
    };
    let wall_surface =
        CylinderSurface::new(Cylinder::new(Frame::WORLD, 2.0, T).unwrap(), (0.0, 3.0)).unwrap();
    let face = |model: &mut Model, surface: SurfaceGeometry, ring: Vec<Shape>| {
        make_face_with_pcurves(model, surface, &[ring], T)
            .unwrap()
            .shape
    };
    let wall = face(
        model,
        wall_surface.into(),
        vec![arc0.clone(), lb.clone(), arc1.reversed(), la.reversed()],
    );
    let bottom = face(
        model,
        plane_through(
            Point::ORIGIN,
            Vector::new(0.0, 0.0, 1.0),
            Vector::new(1.0, 0.0, 0.0),
        ),
        vec![oa0.clone(), arc0, ob0.reversed()],
    )
    .reversed();
    let top = face(
        model,
        plane_through(
            Point::new(0.0, 0.0, 3.0),
            Vector::new(0.0, 0.0, 1.0),
            Vector::new(1.0, 0.0, 0.0),
        ),
        vec![oa1.clone(), arc1, ob1.reversed()],
    );
    let side_a = face(
        model,
        plane_through(
            Point::ORIGIN,
            Vector::new(from.sin(), -from.cos(), 0.0),
            Vector::new(from.cos(), from.sin(), 0.0),
        ),
        vec![oa0, la, oa1.reversed(), axis.reversed()],
    );
    let side_b = face(
        model,
        plane_through(
            Point::ORIGIN,
            Vector::new(-to.sin(), to.cos(), 0.0),
            Vector::new(to.cos(), to.sin(), 0.0),
        ),
        vec![axis, ob1, lb.reversed(), ob0.reversed()],
    );
    let shell = make_shell(model, &[wall, bottom, top, side_a, side_b])
        .unwrap()
        .shape;
    make_solid(model, &[shell]).unwrap().shape
}

/// A wall that is part of a turn, crossing its chart's origin or standing
/// anywhere else round, converts to its closed form.
#[test]
fn a_part_of_a_wall_crossing_its_chart_origin_converts_inside_the_chart() {
    let half = PI / 3.0;
    let volume = half * 4.0 * 3.0;
    let area = 2.0 * half * 2.0 * 3.0 + 2.0 * half * 4.0 + 2.0 * 2.0 * 3.0;
    let mut middles = phases();
    middles.extend([-0.1, half, -half, TAU - half + 1e-3]);
    for middle in middles {
        let mut model = Model::new();
        let solid = sector(&mut model, middle, half);
        converts_to(
            &mut model,
            &solid,
            volume,
            area,
            &format!("sector about {middle}"),
        );
    }
}

/// A drum seamed half a turn round, placed by a mirror, a scale or both,
/// converts to its closed form carried through the placement.
#[test]
fn a_placed_drum_seamed_half_a_turn_round_converts_where_it_stands() {
    let placements: [(Transform, f64); 4] = [
        (
            Transform::plane_mirror(Point::new(1.0, 0.0, 0.0), Direction::X),
            1.0,
        ),
        (Transform::point_mirror(Point::new(2.0, -1.0, 0.5)), 1.0),
        (
            Transform::scaling(Point::new(0.5, 0.0, 0.0), 2.5, T).unwrap(),
            2.5,
        ),
        (
            Transform::scaling(Point::ORIGIN, 0.4, T).unwrap()
                * Transform::plane_mirror(Point::ORIGIN, Direction::Y),
            0.4,
        ),
    ];
    for phase in [PI, PI.next_up(), 0.75 * TAU] {
        for (placement, scale) in &placements {
            let mut model = Model::new();
            let drum = make_cylinder(&mut model, Frame::WORLD, 2.0, 3.0, T)
                .unwrap()
                .shape;
            rechartered(&mut model, &drum, phase);
            let at = Location::of(model.add_datum(*placement));
            let placed = drum.moved(&at);
            converts_to(
                &mut model,
                &placed,
                12.0 * PI * scale.powi(3),
                20.0 * PI * scale.powi(2),
                &format!("drum seamed at {phase} under {placement:?}"),
            );
        }
    }
}

/// The other conversions that restate a periodic surface as a spline:
/// fitted where no exact form exists, and an affine map on top.
#[test]
fn the_fitting_and_affine_conversions_take_the_face_s_period_too() {
    for phase in [PI, PI.next_down(), 0.25 * TAU] {
        let mut model = Model::new();
        let drum = make_cylinder(&mut model, Frame::WORLD, 2.0, 3.0, T)
            .unwrap()
            .shape;
        rechartered(&mut model, &drum, phase);
        let fitted = to_nurbs_within(&mut model, &drum, 1e-6, T).unwrap().shape;
        held_to(
            &model,
            &fitted,
            12.0 * PI,
            20.0 * PI,
            &format!("fitted at {phase}"),
        );
        let stretch = GeneralTransform::scaling_xyz(1.0, 1.0, 2.0);
        let stretched = general_transformed_shape(&mut model, &drum, &stretch, T)
            .unwrap()
            .shape;
        held_to(
            &model,
            &stretched,
            24.0 * PI,
            PI * (24.0 + 8.0),
            &format!("stretched at {phase}"),
        );
    }
}

/// Classification, meshing and a boolean read a converted drum seamed half
/// a turn round as the drum it is.
#[test]
fn a_converted_drum_seamed_half_a_turn_round_classifies_meshes_and_cuts_as_a_drum() {
    for phase in [PI, PI.next_up(), PI.next_down(), 0.0] {
        let mut model = Model::new();
        let drum = make_cylinder(&mut model, Frame::WORLD, 2.0, 3.0, T)
            .unwrap()
            .shape;
        rechartered(&mut model, &drum, phase);
        let converted = converts_to(&mut model, &drum, 12.0 * PI, 20.0 * PI, "drum");
        // About the seam's column and opposite it, inside and out.
        let seam = -phase;
        for (angle, radius, want) in [
            (seam, 1.9, Containment::In),
            (seam, 2.1, Containment::Out),
            (seam + PI, 1.9, Containment::In),
            (seam + PI, 2.1, Containment::Out),
            (seam + 0.01, 1.99, Containment::In),
            (seam - 0.01, 2.01, Containment::Out),
        ] {
            let p = Point::new(radius * angle.cos(), radius * angle.sin(), 1.5);
            let found = classify_in_solid_exact(&model, &converted, p, T).unwrap();
            assert_eq!(found, want, "at {phase}: {p:?}");
        }
        let chord = 1e-2;
        let mesh = ogeom::mesh::triangulate(
            &model,
            &converted,
            Deflection::with_chord(chord).unwrap(),
            T,
        )
        .unwrap();
        assert!(mesh.is_closed(), "at {phase}: the mesh is open");
        let apex = mesh.positions[0];
        let enclosed: f64 = mesh
            .triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
                (a - apex).dot((b - apex).cross(c - apex)) / 6.0
            })
            .sum();
        // Every triangle stands within the chord of the surface.
        assert!(
            (enclosed - 12.0 * PI).abs() <= chord * 20.0 * PI,
            "at {phase}: the mesh encloses {enclosed}"
        );
        let half = ogeom::algo::make_box(
            &mut model,
            Frame::new(Point::new(-5.0, -5.0, -1.0), Direction::Z, Direction::X, T).unwrap(),
            (5.0, 10.0, 5.0),
            T,
        )
        .unwrap()
        .shape;
        let cut = ogeom::boolean::cut(&mut model, &converted, &half, T)
            .unwrap()
            .shape;
        let diagnosis = check(&model, &cut, T).unwrap();
        assert!(diagnosis.is_valid(), "at {phase}: {diagnosis}");
        let v = volume_properties(&model, &cut, Deflection::default(), T).unwrap();
        assert!(
            (v.mass - 6.0 * PI).abs() <= 6.0 * PI * 1e-9,
            "at {phase}: the cut keeps {} (deflection {})",
            v.mass,
            v.deflection
        );
    }
}

/// Each of `edges`' trims on `face`'s surface restated `by` along `u`: the
/// same points, named a whole number of turns over.
fn restated_by(model: &mut Model, face: &Shape, edges: &[Shape], by: f64) {
    let on = model.node(face).unwrap().data().as_face().unwrap().surface;
    let shift = Transform2::translation(Vector2::new(by, 0.0));
    for edge in edges {
        let held = model
            .node(edge)
            .unwrap()
            .data()
            .as_edge()
            .unwrap()
            .representations
            .clone();
        let mut moved = Vec::new();
        for repr in held {
            moved.push(match repr {
                EdgeRepr::PCurve {
                    curve,
                    surface,
                    location,
                    range,
                } if surface == on => {
                    let curve = model
                        .geometry()
                        .pcurve(curve)
                        .unwrap()
                        .transformed(&shift, T);
                    EdgeRepr::PCurve {
                        curve: model.geometry_mut().add_pcurve(curve.unwrap()),
                        surface,
                        location,
                        range,
                    }
                }
                other => other,
            });
        }
        let NodeData::Edge(data) = model.node_mut(edge).unwrap().data_mut() else {
            panic!("not an edge")
        };
        data.representations = moved.into_iter().collect();
    }
}

/// Where `edge`'s trim on `face`'s surface starts.
fn trim_start(model: &Model, face: &Shape, edge: &Shape) -> ogeom::math::Point2 {
    let on = model.node(face).unwrap().data().as_face().unwrap().surface;
    let data = model.node(edge).unwrap().data().as_edge().unwrap();
    let Some(EdgeRepr::PCurve { curve, range, .. }) = data.pcurve_for(on, edge.location()) else {
        panic!("no trim on the face")
    };
    model
        .geometry()
        .pcurve(*curve)
        .unwrap()
        .point_at(range.0, T)
        .unwrap()
}

/// The face of `solid` on a surface other than a plane, and its straight
/// edges.
fn curved_face_and_rulings(model: &Model, solid: &Shape) -> (Shape, Vec<Shape>) {
    let face = explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let id = model.node(f).unwrap().data().as_face().unwrap().surface;
            !matches!(
                model.geometry().surface(id),
                Some(SurfaceGeometry::Plane(_))
            )
        })
        .unwrap();
    let rulings = explore_unique(model, &face, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let data = model.node(e).unwrap().data().as_edge().unwrap();
            data.representations.iter().any(|r| {
                matches!(r, EdgeRepr::Curve3d { curve, .. }
                    if matches!(model.geometry().curve(*curve), Some(Curve::Line(_))))
            })
        })
        .collect();
    (face, rulings)
}

/// A part of a wall with one ruling's trim stated a turn round from the
/// arcs it meets, as an exchange file may state it, converts as the part
/// it is: its trims are read as one run, not as reaching all the way round.
#[test]
fn a_part_of_a_wall_with_a_trim_stated_a_turn_over_converts_inside_the_chart() {
    for (middle, half) in [
        (1.5 * PI, PI / 2.0),
        (PI, PI / 3.0),
        (-0.1, PI / 3.0),
        (0.0, 0.75 * PI),
    ] {
        let volume = half * 4.0 * 3.0;
        let area = 2.0 * half * 2.0 * 3.0 + 2.0 * half * 4.0 + 2.0 * 2.0 * 3.0;
        for which in 0..2 {
            let mut model = Model::new();
            let solid = sector(&mut model, middle, half);
            let (wall, rulings) = curved_face_and_rulings(&model, &solid);
            assert_eq!(rulings.len(), 2);
            let ruling = rulings[which].clone();
            let u = trim_start(&model, &wall, &ruling).x;
            restated_by(
                &mut model,
                &wall,
                &[ruling],
                if u > PI { -TAU } else { TAU },
            );
            converts_to(
                &mut model,
                &solid,
                volume,
                area,
                &format!("sector about {middle}, ruling {which} a turn over"),
            );
        }
    }
}

/// A part of a drum's wall, a quarter round to three quarters, with a
/// window cut in it: the window's trims stated where the wall's are, or a
/// turn over, convert to a face with its window inside the chart.
#[test]
fn a_window_stated_a_turn_from_its_wall_converts_inside_the_chart() {
    let at = |a: f64, z: f64| Point::new(2.0 * a.cos(), 2.0 * a.sin(), z);
    for by in [0.0, TAU, -TAU] {
        let mut model = Model::new();
        let vertex =
            |model: &mut Model, a: f64, z: f64| ogeom::algo::make_vertex(model, at(a, z)).shape;
        let arc = |model: &mut Model, z: f64, (from, to): (f64, f64), p: &Shape, q: &Shape| {
            let circle = CircleCurve::new(Circle::new(frame_at(z, from), 2.0, T).unwrap());
            make_edge_between(model, circle.into(), (0.0, to - from), p, q, T)
                .unwrap()
                .shape
        };
        let ruling = |model: &mut Model, a: f64, (z0, z1): (f64, f64), p: &Shape, q: &Shape| {
            let line = LineCurve::segment(at(a, z0), at(a, z1), T).unwrap();
            make_edge_between(model, line.into(), (0.0, (z1 - z0).abs()), p, q, T)
                .unwrap()
                .shape
        };
        let (u0, u1) = (0.5 * PI, 1.5 * PI);
        let (w0, w1) = (0.8 * PI, 1.2 * PI);
        let corners: Vec<Shape> = [(u0, 0.0), (u1, 0.0), (u1, 3.0), (u0, 3.0)]
            .iter()
            .map(|&(a, z)| vertex(&mut model, a, z))
            .collect();
        let outline = vec![
            arc(&mut model, 0.0, (u0, u1), &corners[0], &corners[1]),
            ruling(&mut model, u1, (0.0, 3.0), &corners[1], &corners[2]),
            arc(&mut model, 3.0, (u0, u1), &corners[3], &corners[2]).reversed(),
            ruling(&mut model, u0, (3.0, 0.0), &corners[3], &corners[0]),
        ];
        let holes: Vec<Shape> = [(w0, 1.0), (w0, 2.0), (w1, 2.0), (w1, 1.0)]
            .iter()
            .map(|&(a, z)| vertex(&mut model, a, z))
            .collect();
        let window = vec![
            ruling(&mut model, w0, (1.0, 2.0), &holes[0], &holes[1]),
            arc(&mut model, 2.0, (w0, w1), &holes[1], &holes[2]),
            ruling(&mut model, w1, (2.0, 1.0), &holes[2], &holes[3]),
            arc(&mut model, 1.0, (w0, w1), &holes[0], &holes[3]).reversed(),
        ];
        let surface =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 2.0, T).unwrap(), (0.0, 3.0)).unwrap();
        let face =
            make_face_with_pcurves(&mut model, surface.into(), &[outline, window.clone()], T)
                .unwrap()
                .shape;
        restated_by(&mut model, &face, &window, by);
        let original = check(&model, &face, T).unwrap();
        assert!(
            original.is_valid(),
            "window {by} over: the input is broken: {original}"
        );
        let converted = to_nurbs(&mut model, &face, T)
            .unwrap_or_else(|e| panic!("window {by} over: {e}"))
            .shape;
        let diagnosis = check(&model, &converted, T).unwrap();
        assert!(diagnosis.is_valid(), "window {by} over: {diagnosis}");
        let outside = furthest_outside(&model, &converted);
        assert!(
            outside <= 1e-9,
            "window {by} over: a trim reaches {outside} outside"
        );
        let a = surface_properties(&model, &converted, Deflection::default(), T).unwrap();
        assert_eq!(a.deflection, 0.0, "window {by} over: measured off a mesh");
        let want = 2.0 * (PI * 3.0 - 0.4 * PI);
        assert!(
            (a.mass - want).abs() <= want * 1e-7,
            "window {by} over: area {} against {want}",
            a.mass
        );
    }
}

/// A published part whose half cones state one ruling at the chart's start
/// rather than a turn on, where the arc it meets ends: it converts to the
/// solid it is, measured on its exact surfaces as the part is.
#[test]
fn a_part_with_rulings_stated_a_turn_from_their_arcs_converts_whole() {
    let path = format!(
        "{}/../../tests/corpus/nist_ctc_01_asme1_ap242-e1.stp",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).unwrap();
    let import = ogeom::io::read_step(&text, T).unwrap();
    let mut model = import.document.model().clone();
    let part = import.solids[0].clone();
    let exact = |model: &Model, shape: &Shape| {
        let v = volume_properties(model, shape, Deflection::default(), T).unwrap();
        let a = surface_properties(model, shape, Deflection::default(), T).unwrap();
        assert_eq!(
            (v.deflection, a.deflection),
            (0.0, 0.0),
            "measured off a mesh"
        );
        (v.mass, a.mass)
    };
    let (volume, area) = exact(&model, &part);
    let converted = to_nurbs(&mut model, &part, T).unwrap().shape;
    let diagnosis = check(&model, &converted, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let (v, a) = exact(&model, &converted);
    assert!(
        (v - volume).abs() <= volume * 1e-9,
        "volume {v} against {volume}"
    );
    assert!((a - area).abs() <= area * 1e-7, "area {a} against {area}");
}

/// Half an ellipse closed by its chord on the axis, turned a quarter, a
/// half or a whole turn about that axis: part of a spheroid, its poles at
/// the ends of the rows the profile's face uses, wherever round the
/// ellipse the half is stated. And the same half off the axis, a whole
/// turn: Pappus.
#[test]
fn a_half_ellipse_turned_converts_over_the_rows_its_face_uses() {
    let (a, b): (f64, f64) = (1.5, 1.0);
    let e = (1.0 - (b * b) / (a * a)).sqrt();
    // An oblate spheroid's surface, its equator `a` and its poles `b` out.
    let spheroid = TAU * a * a * (1.0 + (1.0 - e * e) / e * e.atanh());
    let outer = |centre: f64| {
        ogeom::math::integrate(
            |t: f64| (centre + a * t.cos()) * (a * t.sin()).hypot(b * t.cos()),
            -PI / 2.0,
            PI / 2.0,
            1e-14,
        )
        .unwrap()
    };
    let cases = [
        (0.0, -PI / 2.0, PI / 2.0),
        (0.0, -PI / 2.0, PI),
        (0.0, -PI / 2.0, TAU),
        (0.0, 1.5 * PI, PI),
        (0.0, 1.5 * PI, TAU),
        (4.0, -PI / 2.0, TAU),
    ];
    for (centre, from, angle) in cases {
        let (volume, area) = if centre == 0.0 {
            let caps = if angle < TAU { PI * a * b } else { 0.0 };
            (angle * 2.0 / 3.0 * a * a * b, spheroid * angle / TAU + caps)
        } else {
            let centroid = centre + 4.0 * a / (3.0 * PI);
            (
                TAU * centroid * PI * a * b / 2.0,
                TAU * outer(centre) + TAU * centre * 2.0 * b,
            )
        };
        // Only a whole turn can be restated a quarter round its axis.
        let turns: &[f64] = if angle == TAU {
            &[0.0, PI / 2.0]
        } else {
            &[0.0]
        };
        for &turn in turns {
            let mut model = Model::new();
            let plane =
                Frame::new(Point::new(centre, 0.0, 0.0), Direction::Y, Direction::X, T).unwrap();
            let ellipse: Curve = EllipseCurve::new(Ellipse::new(plane, a, b, T).unwrap()).into();
            let arc = make_edge(&mut model, ellipse, (from, from + PI), T)
                .unwrap()
                .shape;
            let ends = model.children_of(&arc).unwrap();
            let point = |v: &Shape| model.node(v).unwrap().data().as_vertex().unwrap().point;
            let (p0, p1) = (point(&ends[0]), point(&ends[1]));
            let chord = make_edge_between(
                &mut model,
                LineCurve::segment(p1, p0, T).unwrap().into(),
                (0.0, p0.distance(p1)),
                &ends[1],
                &ends[0],
                T,
            )
            .unwrap()
            .shape;
            let section = make_face_with_pcurves(
                &mut model,
                PlaneSurface::new(Plane::new(plane)).into(),
                &[vec![arc, chord]],
                T,
            )
            .unwrap()
            .shape;
            let solid =
                ogeom::algo::sweep::make_revolution(&mut model, &section, z_axis(), angle, T)
                    .unwrap()
                    .shape;
            rechartered(&mut model, &solid, turn);
            converts_to(
                &mut model,
                &solid,
                volume,
                area,
                &format!("half ellipse at {centre} from {from}, turned {angle} and {turn}"),
            );
        }
    }
}

/// A drum whose seam's trims are stated as splines straying from their
/// column by less than the seam edge's tolerance carries in space, bent in
/// the middle or slanted to one end: the seam is the column, to that
/// tolerance, and the drum converts whole. A seam edge given a wide
/// tolerance (1e-3) may bend that much further: a quadratic bulging 4e-4
/// round the drum of radius 2, its control point twice as far out. Strayed
/// further, it is refused by name.
#[test]
fn a_seam_stated_off_its_column_within_its_tolerance_converts_whole() {
    use ogeom::geom::BSpline2d;
    use ogeom::math::{KnotVector, Point2};
    for phase in [0.0, PI] {
        for (stray, holds, widened) in [
            (1e-9, true, None),
            (1e-8, true, None),
            (3e-8, true, None),
            (8e-4, true, Some(1e-3)),
            (1e-5, false, None),
        ] {
            for bent in [true, false] {
                if widened.is_some() && !bent {
                    continue;
                }
                let mut model = Model::new();
                let drum = make_cylinder(&mut model, Frame::WORLD, 2.0, 3.0, T)
                    .unwrap()
                    .shape;
                rechartered(&mut model, &drum, phase);
                for edge in explore_unique(&model, &drum, ShapeType::Edge).unwrap() {
                    let held = model
                        .node(&edge)
                        .unwrap()
                        .data()
                        .as_edge()
                        .unwrap()
                        .representations
                        .clone();
                    let mut moved = Vec::new();
                    for repr in held {
                        moved.push(match repr {
                            EdgeRepr::Seam {
                                forward,
                                reversed,
                                surface,
                                location,
                                range,
                            } => {
                                let mut strayed = |id| {
                                    let side = model.geometry().pcurve(id).unwrap().clone();
                                    let p = side.point_at(range.0, T).unwrap();
                                    let q = side.point_at(range.1, T).unwrap();
                                    let curve: PlanarCurve = if bent {
                                        let middle = Point2::new(
                                            f64::midpoint(p.x, q.x) + stray,
                                            f64::midpoint(p.y, q.y),
                                        );
                                        let knots = vec![
                                            range.0, range.0, range.0, range.1, range.1, range.1,
                                        ];
                                        BSpline2d::new(
                                            KnotVector::new(knots, 2).unwrap(),
                                            vec![p, middle, q],
                                            T,
                                        )
                                        .unwrap()
                                        .into()
                                    } else {
                                        let knots = vec![range.0, range.0, range.1, range.1];
                                        let q = Point2::new(q.x + stray, q.y);
                                        BSpline2d::new(
                                            KnotVector::new(knots, 1).unwrap(),
                                            vec![p, q],
                                            T,
                                        )
                                        .unwrap()
                                        .into()
                                    };
                                    model.geometry_mut().add_pcurve(curve)
                                };
                                let (forward, reversed) = (strayed(forward), strayed(reversed));
                                EdgeRepr::Seam {
                                    forward,
                                    reversed,
                                    surface,
                                    location,
                                    range,
                                }
                            }
                            other => other,
                        });
                    }
                    let seam = moved.iter().any(|r| matches!(r, EdgeRepr::Seam { .. }));
                    let NodeData::Edge(data) = model.node_mut(&edge).unwrap().data_mut() else {
                        panic!("not an edge")
                    };
                    data.representations = moved.into_iter().collect();
                    if let (true, Some(wide)) = (seam, widened) {
                        let wide = ogeom::core::Tolerance::new(wide).unwrap();
                        data.widen(wide);
                        for vertex in model.children_of(&edge).unwrap() {
                            if let NodeData::Vertex(v) = model.node_mut(&vertex).unwrap().data_mut()
                            {
                                v.widen(wide);
                            }
                        }
                    }
                }
                let what = format!("seam {stray} off at {phase}, bent {bent}");
                if holds {
                    converts_to(&mut model, &drum, 12.0 * PI, 20.0 * PI, &what);
                } else {
                    let Err(e) = to_nurbs(&mut model, &drum, T) else {
                        panic!("{what}: a seam off its column was converted");
                    };
                    assert!(
                        e.to_string().contains("does not run along one column"),
                        "{what}: {e}"
                    );
                }
            }
        }
    }
}

/// A straight trim on `surface` from `from` along `dir` for `len`.
fn chart_line(from: (f64, f64), dir: (f64, f64), len: f64) -> PlanarCurve {
    let d = ogeom::math::Direction2::new(Vector2::new(dir.0, dir.1), T).unwrap();
    ogeom::geom::Line2d::over(
        ogeom::math::Axis2::new(ogeom::math::Point2::new(from.0, from.1), d),
        0.0,
        len,
    )
    .unwrap()
    .into()
}

/// A face bounded by four iso trims on `surface`: two runs of `run` from
/// `start` (along `u`, or along `v` where `run_in_v`), at the two fixed
/// coordinates `sides`, joined by lines across. The runs' ends at `start`
/// share vertices with their ends at `start + run` where `closed`.
#[allow(clippy::too_many_arguments)]
fn four_sided(
    model: &mut Model,
    surface: SurfaceGeometry,
    run_in_v: bool,
    start: f64,
    run: f64,
    sides: (f64, f64),
    closed: bool,
    curve_along: &dyn Fn(f64, f64) -> Curve,
    curve_across: &dyn Fn(f64, f64) -> Curve,
) -> Shape {
    let at = |r: f64, s: f64| {
        let (u, v) = if run_in_v { (s, r) } else { (r, s) };
        surface.point_at(u, v, T).unwrap()
    };
    let uv = |r: f64, s: f64| if run_in_v { (s, r) } else { (r, s) };
    let sid = model.geometry_mut().add_surface(surface.clone());
    let vertex =
        |model: &mut Model, r: f64, s: f64| ogeom::algo::make_vertex(model, at(r, s)).shape;
    let (a0, a1) = (vertex(model, start, sides.0), vertex(model, start, sides.1));
    let (b0, b1) = if closed {
        (a0.clone(), a1.clone())
    } else {
        (
            vertex(model, start + run, sides.0),
            vertex(model, start + run, sides.1),
        )
    };
    let width = sides.1 - sides.0;
    let low = make_edge_between(model, curve_along(sides.0, run), (0.0, run), &a0, &b0, T)
        .unwrap()
        .shape;
    let high = make_edge_between(model, curve_along(sides.1, run), (0.0, run), &a1, &b1, T)
        .unwrap()
        .shape;
    let end = make_edge_between(
        model,
        curve_across(start + run, width),
        (0.0, width),
        &b0,
        &b1,
        T,
    )
    .unwrap()
    .shape;
    let begin = make_edge_between(model, curve_across(start, width), (0.0, width), &a0, &a1, T)
        .unwrap()
        .shape;
    let along = if run_in_v { (0.0, 1.0) } else { (1.0, 0.0) };
    let across = if run_in_v { (1.0, 0.0) } else { (0.0, 1.0) };
    for (edge, from, dir, len) in [
        (&low, uv(start, sides.0), along, run),
        (&high, uv(start, sides.1), along, run),
        (&end, uv(start + run, sides.0), across, width),
        (&begin, uv(start, sides.0), across, width),
    ] {
        let trim = chart_line(from, dir, len);
        ogeom::algo::attach_pcurve(model, edge, trim, sid, Location::identity(), (0.0, len))
            .unwrap();
    }
    // Anticlockwise in the chart however the runs go.
    let ring = if run_in_v {
        vec![begin, high, end.reversed(), low.reversed()]
    } else {
        vec![low, end, high.reversed(), begin.reversed()]
    };
    let wire = ogeom::algo::make_wire(model, &ring, T).unwrap().shape;
    ogeom::algo::make_face_on(model, sid, &[wire], T)
        .unwrap()
        .shape
}

/// A cylinder wall r 2 h 3 from `phase` round to `TAU - gap` on, its runs
/// along `u`; and its area.
fn wall_short_of_a_turn(model: &mut Model, phase: f64, gap: f64) -> (Shape, f64) {
    let cylinder = Cylinder::new(Frame::WORLD, 2.0, T).unwrap();
    let surface = CylinderSurface::new(cylinder, (0.0, 3.0)).unwrap().into();
    let rim = move |z: f64, _run: f64| -> Curve {
        CircleCurve::new(Circle::new(frame_at(z, phase), 2.0, T).unwrap()).into()
    };
    let ruling = |u: f64, _width: f64| -> Curve {
        let base = Point::new(2.0 * u.cos(), 2.0 * u.sin(), 0.0);
        LineCurve::segment(base, base + Vector::new(0.0, 0.0, 3.0), T)
            .unwrap()
            .into()
    };
    let run = TAU - gap;
    let face = four_sided(
        model,
        surface,
        false,
        phase,
        run,
        (0.0, 3.0),
        gap == 0.0,
        &rim,
        &ruling,
    );
    (face, 6.0 * run)
}

/// A band of a torus R 3 r 1 from `u` 0.2 to 1.4, round its tube from
/// `phase` to `TAU - gap` on, its runs along `v`; and its area.
fn tube_short_of_a_turn(model: &mut Model, phase: f64, gap: f64) -> (Shape, f64) {
    tube_round(model, 3.0, phase, gap)
}

/// [`tube_short_of_a_turn`] on a torus of ring radius `big`.
fn tube_round(model: &mut Model, big: f64, phase: f64, gap: f64) -> (Shape, f64) {
    let small = 1.0;
    let torus = ogeom::math::Torus::new(Frame::WORLD, big, small, T).unwrap();
    let surface = ogeom::geom::TorusSurface::new(torus).into();
    // The tube's circle at `u`, starting at `phase` round it.
    let tube = move |u: f64, _run: f64| -> Curve {
        let radial = Vector::new(u.cos(), u.sin(), 0.0);
        let x = radial * phase.cos() + Vector::new(0.0, 0.0, 1.0) * phase.sin();
        let frame = Frame::new(
            Point::new(big * u.cos(), big * u.sin(), 0.0),
            Direction::new(Vector::new(u.sin(), -u.cos(), 0.0), T).unwrap(),
            Direction::new(x, T).unwrap(),
            T,
        )
        .unwrap();
        CircleCurve::new(Circle::new(frame, small, T).unwrap()).into()
    };
    // The row at `v`, from `u` 0.2.
    let row = |v: f64, _width: f64| -> Curve {
        let radius = small.mul_add(v.cos(), big);
        CircleCurve::new(Circle::new(frame_at(small * v.sin(), 0.2), radius, T).unwrap()).into()
    };
    let run = TAU - gap;
    let face = four_sided(
        model,
        surface,
        true,
        phase,
        run,
        (0.2, 1.4),
        gap == 0.0,
        &tube,
        &row,
    );
    let (v0, v1) = (phase, phase + run);
    (
        face,
        small * 1.2 * small.mul_add(v1.sin() - v0.sin(), big * run),
    )
}

/// Builds a face a gap short of a whole turn from a phase, with its area.
type ShortOfATurn = fn(&mut Model, f64, f64) -> (Shape, f64);

/// A face round a whole turn of its surface but for a gap, with no seam
/// edge: a wall round a cylinder (`u`), a band round a torus's tube (`v`).
/// A gap the model states, however narrow, is kept, at every phase; two
/// edges that coincide, or stand within the parametric tolerance, close
/// the face on itself, and it converts whole.
#[test]
fn a_face_a_gap_short_of_a_whole_turn_keeps_its_gap_and_closes_only_on_itself() {
    let builders: [(&str, ShortOfATurn); 2] = [
        ("wall", wall_short_of_a_turn),
        ("tube", tube_short_of_a_turn),
    ];
    for (kind, build) in builders {
        for phase in [0.0, 1.0, PI, -PI / 2.0, 0.3] {
            for (gap, kept) in [
                (0.0, false),
                (TAU * 1e-12, false),
                (5e-10, false),
                (1.5e-9, true),
                (3e-9, true),
                (TAU * 1e-7, true),
                (TAU * 1e-6, true),
                (TAU * 2e-6, true),
                (TAU * 1e-3, true),
            ] {
                let mut model = Model::new();
                let (face, area) = build(&mut model, phase, gap);
                let whole = build(&mut Model::new(), phase, 0.0).1;
                let what = format!("a {kind} from {phase} with a gap of {gap}");
                let original = check(&model, &face, T).unwrap();
                assert!(
                    original.is_valid(),
                    "{what}: the input is broken: {original}"
                );
                let converted = to_nurbs(&mut model, &face, T)
                    .unwrap_or_else(|e| panic!("{what}: {e}"))
                    .shape;
                let diagnosis = check(&model, &converted, T).unwrap();
                assert!(diagnosis.is_valid(), "{what}: {diagnosis}");
                let outside = furthest_outside(&model, &converted);
                assert!(outside <= 1e-9, "{what}: a trim reaches {outside} outside");
                let a = surface_properties(&model, &converted, Deflection::default(), T).unwrap();
                assert_eq!(a.deflection, 0.0, "{what}: measured off a mesh");
                // The gap's own share of the area, against the quadrature's
                // few parts in 1e13.
                let want = if kept { area } else { whole };
                let slack = (0.1 * (whole - area)).max(whole * 1e-12);
                assert!(
                    (a.mass - want).abs() <= slack,
                    "{what}: area {} against {want} (the whole turn {whole})",
                    a.mass
                );
            }
        }
    }
}

/// A band round the whole tube of a torus that touches its own axis: the
/// middle of each tube circle stands on the axis, where every column of the
/// chart meets, and each circle keeps its own column.
#[test]
fn a_tube_touching_its_torus_s_axis_keeps_its_columns() {
    let mut model = Model::new();
    let (face, area) = tube_round(&mut model, 1.0, 0.0, 0.0);
    let converted = to_nurbs(&mut model, &face, T).unwrap().shape;
    let outside = furthest_outside(&model, &converted);
    assert!(outside <= 1e-9, "a trim reaches {outside} outside");
    let a = surface_properties(&model, &converted, Deflection::default(), T).unwrap();
    assert_eq!(a.deflection, 0.0, "measured off a mesh");
    assert!(
        (a.mass - area).abs() <= area * 1e-11,
        "area {} against {area}",
        a.mass
    );
}

/// The edges among `edges` and their vertices, stated to `tolerance`.
fn widened(model: &mut Model, edges: &[Shape], tolerance: f64) {
    let wide = ogeom::core::Tolerance::new(tolerance).unwrap();
    for edge in edges {
        for vertex in model.children_of(edge).unwrap() {
            if let NodeData::Vertex(v) = model.node_mut(&vertex).unwrap().data_mut() {
                v.widen(wide);
            }
        }
        let NodeData::Edge(data) = model.node_mut(edge).unwrap().data_mut() else {
            panic!("not an edge")
        };
        data.widen(wide);
    }
}

/// A drum whose rims' trims are stated a hair off the wall's seam, short of
/// it or past it, within the rims' tolerance: each converted trim stays
/// inside the chart, on the side its edge runs.
#[test]
fn rims_stated_a_hair_past_the_seam_convert_inside_the_chart() {
    for phase in [0.0, 1.0, PI, 5.0] {
        for pieces in [(1, 1), (3, 2)] {
            for off in [-3e-6, -1e-6, -1e-7, 1e-7, 1e-6, 3e-6] {
                let mut model = Model::new();
                let drum = seamed_drum(&mut model, phase, pieces);
                let (wall, rulings) = curved_face_and_rulings(&model, &drum);
                let rims: Vec<Shape> = explore_unique(&model, &wall, ShapeType::Edge)
                    .unwrap()
                    .into_iter()
                    .filter(|e| rulings.iter().all(|r| r.node() != e.node()))
                    .collect();
                assert_eq!(rims.len(), pieces.0 + pieces.1);
                restated_by(&mut model, &wall, &rims, off);
                widened(&mut model, &rims, 1e-5);
                let what = format!("rims in {pieces:?} stated {off} off a seam at {phase}");
                let original = check(&model, &drum, T).unwrap();
                assert!(original.is_valid(), "{what}: {original}");
                let converted = to_nurbs(&mut model, &drum, T)
                    .unwrap_or_else(|e| panic!("{what}: {e}"))
                    .shape;
                let diagnosis = check(&model, &converted, T).unwrap();
                assert!(diagnosis.is_valid(), "{what}: {diagnosis}");
                let outside = furthest_outside(&model, &converted);
                assert!(
                    outside <= 1e-9,
                    "{what}: a trim reaches {outside} outside its chart"
                );
                let v = volume_properties(&model, &converted, Deflection::default(), T).unwrap();
                assert_eq!(v.deflection, 0.0, "{what}: measured off a mesh");
                assert!(
                    (v.mass - 12.0 * PI).abs() <= 1e-5 * 20.0 * PI,
                    "{what}: volume {}",
                    v.mass
                );
            }
        }
    }
}

/// A sector of a cone to its apex, `span` round, whose curved face meets
/// the apex with no edge there: its two rulings meet at the apex, and the
/// wire's way round the apex is read off the face's side, not taken as a
/// turn. Spans either side of half a turn, and half a turn exactly.
#[test]
fn a_cone_sector_meeting_its_apex_with_no_edge_converts_either_side_of_half_a_turn() {
    for span in [0.4 * TAU, 0.5 * TAU, 0.6 * TAU, 0.9 * TAU] {
        for phase in [0.0, 1.0, PI, 1.5 * PI] {
            let mut model = Model::new();
            let cone = Frame::WORLD;
            let surface: SurfaceGeometry = ogeom::geom::ConeSurface::new(
                ogeom::math::Cone::new(cone, 2.0, -(2.0_f64 / 3.0).atan(), T).unwrap(),
                (0.0, 3.0),
            )
            .unwrap()
            .into();
            let (from, to) = (phase, phase + span);
            let rim_at = |angle: f64| Point::new(2.0 * angle.cos(), 2.0 * angle.sin(), 0.0);
            let vertex = |model: &mut Model, p: Point| ogeom::algo::make_vertex(model, p).shape;
            let o = vertex(&mut model, Point::ORIGIN);
            let apex = vertex(&mut model, Point::new(0.0, 0.0, 3.0));
            let (a, b) = (
                vertex(&mut model, rim_at(from)),
                vertex(&mut model, rim_at(to)),
            );
            let line = |model: &mut Model, p: &Shape, q: &Shape| {
                let at = |s: &Shape| model.node(s).unwrap().data().as_vertex().unwrap().point;
                let (pa, pb) = (at(p), at(q));
                let curve = LineCurve::segment(pa, pb, T).unwrap();
                make_edge_between(model, curve.into(), (0.0, pa.distance(pb)), p, q, T)
                    .unwrap()
                    .shape
            };
            let circle = CircleCurve::new(Circle::new(frame_at(0.0, from), 2.0, T).unwrap());
            let arc = make_edge_between(&mut model, circle.into(), (0.0, span), &a, &b, T)
                .unwrap()
                .shape;
            let (ra, rb) = (line(&mut model, &a, &apex), line(&mut model, &b, &apex));
            let (oa, ob, axis) = (
                line(&mut model, &o, &a),
                line(&mut model, &o, &b),
                line(&mut model, &o, &apex),
            );
            let plane_through = |normal: Vector, x: Vector| -> SurfaceGeometry {
                let frame = Frame::new(
                    Point::ORIGIN,
                    Direction::new(normal, T).unwrap(),
                    Direction::new(x, T).unwrap(),
                    T,
                )
                .unwrap();
                PlaneSurface::new(Plane::new(frame)).into()
            };
            let face = |model: &mut Model, surface: SurfaceGeometry, ring: Vec<Shape>| {
                make_face_with_pcurves(model, surface, &[ring], T)
                    .unwrap()
                    .shape
            };
            let curved = face(
                &mut model,
                surface,
                vec![arc.clone(), rb.clone(), ra.reversed()],
            );
            let bottom = face(
                &mut model,
                plane_through(Vector::new(0.0, 0.0, 1.0), Vector::new(1.0, 0.0, 0.0)),
                vec![oa.clone(), arc, ob.reversed()],
            )
            .reversed();
            let side_a = face(
                &mut model,
                plane_through(
                    Vector::new(from.sin(), -from.cos(), 0.0),
                    Vector::new(from.cos(), from.sin(), 0.0),
                ),
                vec![oa, ra, axis.reversed()],
            );
            let side_b = face(
                &mut model,
                plane_through(
                    Vector::new(-to.sin(), to.cos(), 0.0),
                    Vector::new(to.cos(), to.sin(), 0.0),
                ),
                vec![axis, rb.reversed(), ob.reversed()],
            );
            let shell = make_shell(&mut model, &[curved, bottom, side_a, side_b])
                .unwrap()
                .shape;
            let solid = make_solid(&mut model, &[shell]).unwrap().shape;
            // A third of the base sector's area times the height; the
            // slant surface unrolls to a sector of radius sqrt(13).
            let volume = 2.0 * span;
            let area = 13.0_f64.sqrt() * span + 2.0 * span + 2.0 * 3.0;
            converts_to(
                &mut model,
                &solid,
                volume,
                area,
                &format!("cone sector {span} round from {phase}"),
            );
        }
    }
}

/// A wedge of a ball of radius 2, `span` round from `from`, whose curved
/// face runs from pole to pole along two meridians with no edge at either
/// pole. Its meridians' trims run from pole to pole, where every column
/// meets, and each stays on its own column of the converted chart.
#[test]
fn a_ball_wedge_meeting_its_poles_with_no_edge_converts_inside_the_chart() {
    let r = 2.0;
    for from in [PI, -0.3, 0.0, 1.0] {
        for span in [0.6 * TAU, 0.9 * TAU] {
            let mut model = Model::new();
            let to = from + span;
            let vertex = |model: &mut Model, p: Point| ogeom::algo::make_vertex(model, p).shape;
            let (south, north) = (
                vertex(&mut model, Point::new(0.0, 0.0, -r)),
                vertex(&mut model, Point::new(0.0, 0.0, r)),
            );
            let meridian = |model: &mut Model, a: f64| {
                let frame = Frame::new(
                    Point::ORIGIN,
                    Direction::new(Vector::new(a.sin(), -a.cos(), 0.0), T).unwrap(),
                    Direction::new(Vector::new(a.cos(), a.sin(), 0.0), T).unwrap(),
                    T,
                )
                .unwrap();
                let circle = CircleCurve::new(Circle::new(frame, r, T).unwrap());
                make_edge_between(
                    model,
                    circle.into(),
                    (-PI / 2.0, PI / 2.0),
                    &south,
                    &north,
                    T,
                )
                .unwrap()
                .shape
            };
            let (ma, mb) = (meridian(&mut model, from), meridian(&mut model, to));
            let axis =
                LineCurve::segment(Point::new(0.0, 0.0, -r), Point::new(0.0, 0.0, r), T).unwrap();
            let axis =
                make_edge_between(&mut model, axis.into(), (0.0, 2.0 * r), &south, &north, T)
                    .unwrap()
                    .shape;
            let plane_through = |normal: Vector, x: Vector| -> SurfaceGeometry {
                let frame = Frame::new(
                    Point::ORIGIN,
                    Direction::new(normal, T).unwrap(),
                    Direction::new(x, T).unwrap(),
                    T,
                )
                .unwrap();
                PlaneSurface::new(Plane::new(frame)).into()
            };
            let face = |model: &mut Model, surface: SurfaceGeometry, ring: Vec<Shape>| {
                make_face_with_pcurves(model, surface, &[ring], T)
                    .unwrap()
                    .shape
            };
            let ball = ogeom::geom::SphereSurface::new(
                ogeom::math::Sphere::new(Frame::WORLD, r, T).unwrap(),
            );
            let curved = face(&mut model, ball.into(), vec![mb.clone(), ma.reversed()]);
            let side_a = face(
                &mut model,
                plane_through(
                    Vector::new(from.sin(), -from.cos(), 0.0),
                    Vector::new(from.cos(), from.sin(), 0.0),
                ),
                vec![ma, axis.reversed()],
            );
            let side_b = face(
                &mut model,
                plane_through(
                    Vector::new(-to.sin(), to.cos(), 0.0),
                    Vector::new(to.cos(), to.sin(), 0.0),
                ),
                vec![mb.reversed(), axis],
            );
            let shell = make_shell(&mut model, &[curved, side_a, side_b])
                .unwrap()
                .shape;
            let solid = make_solid(&mut model, &[shell]).unwrap().shape;
            let what = format!("ball wedge {span} round from {from}");
            let converted = to_nurbs(&mut model, &solid, T)
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .shape;
            // Two thirds of r cubed per radian; the curved face is 2 r^2 per
            // radian, and the two sides are half discs.
            held_to(
                &model,
                &converted,
                2.0 / 3.0 * r.powi(3) * span,
                2.0 * r * r * span + PI * r * r,
                &what,
            );
        }
    }
}
