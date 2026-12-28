//! Booleans with faces on offset surfaces. An offset spelled as an analytic
//! surface is split as that surface is; an offset of a free-form surface,
//! or one whose basis's normal turns over inside its window, is split on
//! the general path, its crossings settled with first derivatives where it
//! has no second. Each answer is checked against its closed form: a face's
//! area, a solid's volume.

#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::{OgeomResult, Tolerance, Tolerances};
use ogeom_geom::{
    BSpline2d, BSplineSurface, CircleCurve, ConeSurface, Curve, CurveOnSurface, CylinderSurface,
    ExtrusionSurface, LineCurve, OffsetSurface, PlanarCurve, PlaneSurface, RevolutionSurface,
    SphereSurface, Surface as _, SurfaceGeometry, TorusSurface, TrimmedSurface,
};
use ogeom_math::{
    Axis, Circle, Cone, ControlGrid, Cylinder, Direction, Frame, KnotVector, Plane, Point, Point2,
    Sphere, Torus, Vector, Weighted,
};
use ogeom_mesh::Deflection;
use ogeom_topo::{
    EdgeData, EdgeRepr, Filter, Location, Model, NodeData, Shape, ShapeType, VertexData,
    explore_unique,
};

const T: Tolerances = Tolerances::millimetres();
const QUARTER: f64 = core::f64::consts::FRAC_PI_2;
const PI: f64 = core::f64::consts::PI;

fn offset(basis: SurfaceGeometry, d: f64) -> SurfaceGeometry {
    SurfaceGeometry::Offset(Box::new(OffsetSurface::new(basis, d).unwrap()))
}

/// The chord from `a` to `b` in a chart, over `[0, 1]`.
fn chord(a: Point2, b: Point2) -> PlanarCurve {
    let knots = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap();
    BSpline2d::new(knots, vec![a, b], T).unwrap().into()
}

/// The face on `surface` bounded by the chart rectangle `u` by `v`, walked
/// anticlockwise in the chart, each side its chart chord drawn on the
/// surface.
fn chart_rectangle(
    model: &mut Model,
    surface: &SurfaceGeometry,
    u: (f64, f64),
    v: (f64, f64),
) -> Shape {
    let corners = [
        Point2::new(u.0, v.0),
        Point2::new(u.1, v.0),
        Point2::new(u.1, v.1),
        Point2::new(u.0, v.1),
    ];
    let id = model.geometry_mut().add_surface(surface.clone());
    let vertices: Vec<Shape> = corners
        .iter()
        .map(|c| model.add_vertex(VertexData::new(surface.point_at(c.x, c.y, T).unwrap())))
        .collect();
    let mut edges = Vec::new();
    for i in 0..4 {
        let pcurve = chord(corners[i], corners[(i + 1) % 4]);
        let curve = Curve::OnSurface(Box::new(CurveOnSurface::new(
            pcurve.clone(),
            surface.clone(),
        )));
        let mut data = EdgeData::new();
        data.tolerance = Tolerance::new(T.confusion()).unwrap();
        let curve = model.geometry_mut().add_curve(curve);
        let pcurve = model.geometry_mut().add_pcurve(pcurve);
        data.representations.push(EdgeRepr::Curve3d {
            curve,
            location: Location::identity(),
            range: (0.0, 1.0),
        });
        data.representations.push(EdgeRepr::PCurve {
            curve: pcurve,
            surface: id,
            location: Location::identity(),
            range: (0.0, 1.0),
        });
        let ends = [vertices[i].clone(), vertices[(i + 1) % 4].clone()];
        edges.push(model.add_edge(data, &ends).unwrap());
    }
    let wire = ogeom_algo::make_wire(model, &edges, T).unwrap().shape;
    ogeom_algo::make_face_on(model, id, &[wire], T)
        .unwrap()
        .shape
}

/// The box 50 x 50 x 100 with its corner at (0, 0, -50), its `x` at angle
/// `turn` about `z`: it holds the angles `turn` to `turn` plus a quarter
/// turn about `z`, within 50 of the axis and of the plane `z = 0`.
fn turned_box(model: &mut Model, turn: f64) -> Shape {
    let x = Direction::new(Vector::new(turn.cos(), turn.sin(), 0.0), T).unwrap();
    let frame = Frame::new(Point::new(0.0, 0.0, -50.0), Direction::Z, x, T).unwrap();
    ogeom_algo::make_box(model, frame, (50.0, 50.0, 100.0), T)
        .unwrap()
        .shape
}

/// The box's volume.
const BOX: f64 = 50.0 * 50.0 * 100.0;

fn area(model: &Model, shape: &Shape) -> f64 {
    ogeom_algo::surface_properties(model, shape, Deflection::with_chord(1e-5).unwrap(), T)
        .unwrap()
        .mass
}

/// The volume `shape` encloses, read where it must be by a mesh to `chord`.
fn volume(model: &Model, shape: &Shape, chord: f64) -> f64 {
    ogeom_algo::volume_properties(model, shape, Deflection::with_chord(chord).unwrap(), T)
        .unwrap()
        .mass
}

fn faces(model: &Model, shape: &Shape) -> usize {
    explore_unique(model, shape, ShapeType::Face).unwrap().len()
}

/// The world frame with its `y` turned over: left-handed, so a drum about
/// it faces its axis, and its angle runs clockwise about `z`.
fn mirrored() -> Frame {
    Frame::from_axes(
        Point::ORIGIN,
        Direction::X,
        Direction::new(-Vector::Y, T).unwrap(),
        Direction::Z,
        T,
    )
    .unwrap()
}

fn drum_about(frame: Frame, radius: f64) -> SurfaceGeometry {
    CylinderSurface::new(Cylinder::new(frame, radius, T).unwrap(), (-50.0, 50.0))
        .unwrap()
        .into()
}

fn drum(radius: f64) -> SurfaceGeometry {
    drum_about(Frame::WORLD, radius)
}

/// A circle of `radius` about the world `z` axis in the plane `z = 0`.
fn round(radius: f64) -> Curve {
    CircleCurve::new(Circle::new(Frame::WORLD, radius, T).unwrap()).into()
}

/// A quarter of a drum of `radius` about the world `z` axis from height 0
/// to 3, as a rational patch: the quadratic arc in `u` from angle 0 to a
/// quarter turn, a line in `v`.
fn quarter_drum(radius: f64) -> SurfaceGeometry {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let arc = [(1.0, 0.0, 1.0), (1.0, 1.0, half), (0.0, 1.0, 1.0)];
    let mut poles = Vec::new();
    for (x, y, w) in arc {
        for z in [0.0, 3.0] {
            poles.push(Weighted::new(Point::new(x * radius, y * radius, z), w, T).unwrap());
        }
    }
    let grid = ControlGrid::new(poles, 3, 2).unwrap();
    let u = KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap();
    let v = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap();
    BSplineSurface::rational(u, v, grid).unwrap().into()
}

/// A face on an offset surface and the split a box makes of it: the face's
/// chart rectangle, the box's turn, and the closed-form areas of the parts
/// inside and outside.
struct Split {
    name: &'static str,
    surface: SurfaceGeometry,
    u: (f64, f64),
    v: (f64, f64),
    turn: f64,
    inside: f64,
    outside: f64,
}

/// The faces and area `common` keeps of the face of `split` in both
/// orders, and `cut` keeps of it.
fn split_face(split: &Split) -> OgeomResult<[(usize, f64); 3]> {
    let mut found = [(0, 0.0); 3];
    for (k, slot) in found.iter_mut().enumerate() {
        let mut model = Model::new();
        let face = chart_rectangle(&mut model, &split.surface, split.u, split.v);
        let tool = turned_box(&mut model, split.turn);
        let built = match k {
            0 => ogeom_bool::common(&mut model, &face, &tool, T)?,
            1 => ogeom_bool::common(&mut model, &tool, &face, T)?,
            _ => ogeom_bool::cut(&mut model, &face, &tool, T)?,
        };
        *slot = (faces(&model, &built.shape), area(&model, &built.shape));
    }
    Ok(found)
}

fn assert_split(split: &Split, within: f64) {
    let found = split_face(split).unwrap_or_else(|e| panic!("{}: {e}", split.name));
    for (k, (count, area)) in found.into_iter().enumerate() {
        let want = if k < 2 { split.inside } else { split.outside };
        assert_eq!(count, 1, "{} ({k}): {count} faces", split.name);
        assert!(
            (area - want).abs() <= within * want,
            "{} ({k}): area {area}, the closed form {want}",
            split.name
        );
    }
}

/// The chart rectangle `[0.5, 1.5] x [-0.3, 0.3]` on a drum of radius 6
/// about the world `z`, and the box from angle 0.75: the issue's split.
fn drum_split(name: &'static str, surface: SurfaceGeometry) -> Split {
    Split {
        name,
        surface,
        u: (0.5, 1.5),
        v: (-0.3, 0.3),
        turn: 0.75,
        inside: 6.0 * 0.75 * 0.6,
        outside: 6.0 * 0.25 * 0.6,
    }
}

#[test]
fn a_face_on_an_offset_of_an_analytic_surface_is_split_as_that_surface() {
    let (sin, cos) = (0.3f64.sin(), 0.3f64.cos());
    // A ball of radius 3 over latitudes -0.3 to 0.3: R^2 du (sin v1 - sin v0).
    let ball = |du: f64| 9.0 * du * 2.0 * sin;
    // A ring of radii 5 and 1.5 over the tube angles -0.3 to 0.3:
    // r du (R dv + r (sin v1 - sin v0)).
    let ring = |du: f64| 1.5 * du * 5.0f64.mul_add(0.6, 1.5 * 2.0 * sin);
    // The cone of reference radius 2 and half-angle 0.3 grown by 0.5
    // stands at radius 2 + 0.5 cos 0.3 at chart height 0: its radius at
    // chart height v is that plus v tan 0.3, and its area over the chart
    // heights 0 to 1 is du / cos 0.3 times that radius integrated.
    let cone = |du: f64| du / cos * (0.5f64.mul_add(cos, 2.0) + 0.5 * 0.3f64.tan());
    let splits = [
        Split {
            // The plane z = 1, cut at x = 0 by the box turned by nothing.
            name: "plane",
            surface: offset(
                PlaneSurface::over(Plane::new(Frame::WORLD), (-10.0, 10.0), (-10.0, 10.0))
                    .unwrap()
                    .into(),
                1.0,
            ),
            u: (-1.5, 2.5),
            v: (0.5, 2.5),
            turn: 0.0,
            inside: 2.5 * 2.0,
            outside: 1.5 * 2.0,
        },
        drum_split("drum", offset(drum(5.0), 1.0)),
        drum_split("drum shrunk", offset(drum(7.0), -1.0)),
        drum_split(
            "an offset of an offset drum",
            offset(offset(drum(4.0), 1.0), 1.0),
        ),
        Split {
            name: "drum facing its axis",
            surface: offset(drum_about(mirrored(), 7.0), 1.0),
            u: (0.5, 1.5),
            v: (-0.3, 0.3),
            // Chart angle u stands at -u: the box from -0.75 back a quarter
            // turn holds u from 0.75 to 1.5.
            turn: -0.75 - QUARTER,
            inside: 6.0 * 0.75 * 0.6,
            outside: 6.0 * 0.25 * 0.6,
        },
        Split {
            name: "ball",
            surface: offset(
                SphereSurface::new(Sphere::new(Frame::WORLD, 2.0, T).unwrap()).into(),
                1.0,
            ),
            u: (0.5, 1.5),
            v: (-0.3, 0.3),
            turn: 0.75,
            inside: ball(0.75),
            outside: ball(0.25),
        },
        Split {
            name: "ring",
            surface: offset(
                TorusSurface::new(Torus::new(Frame::WORLD, 5.0, 1.0, T).unwrap()).into(),
                0.5,
            ),
            u: (0.5, 1.5),
            v: (-0.3, 0.3),
            turn: 0.75,
            inside: ring(0.75),
            outside: ring(0.25),
        },
        Split {
            name: "cone",
            surface: offset(
                ConeSurface::new(Cone::new(Frame::WORLD, 2.0, 0.3, T).unwrap(), (-5.0, 5.0))
                    .unwrap()
                    .into(),
                0.5,
            ),
            u: (0.5, 1.5),
            v: (0.0, 1.0),
            turn: 0.75,
            inside: cone(0.75),
            outside: cone(0.25),
        },
    ];
    for split in &splits {
        assert_split(split, 1e-9);
    }
}

#[test]
fn a_face_on_an_offset_of_a_free_form_surface_is_split_on_the_general_path() {
    let line = |x: f64| -> Curve {
        LineCurve::over(
            Axis::new(Point::new(x, 0.0, 0.0), Direction::Z),
            -50.0,
            50.0,
        )
        .unwrap()
        .into()
    };
    let z = Axis::new(Point::ORIGIN, Direction::Z);
    let splits = [
        Split {
            // A quarter drum spelled as a rational patch over [0, 1]^2: the
            // box from 0.75 holds its angles from 0.75 to a quarter turn, at
            // the heights 0.6 to 2.4 the chart's 0.2 to 0.8 stand at.
            name: "rational patch",
            surface: offset(quarter_drum(5.0), 1.0),
            u: (0.0, 1.0),
            v: (0.2, 0.8),
            turn: 0.75,
            inside: 6.0 * (QUARTER - 0.75) * 1.8,
            outside: 6.0 * 0.75 * 1.8,
        },
        drum_split(
            "revolved line",
            offset(
                RevolutionSurface::over(line(5.0), z, (0.0, 2.0 * PI))
                    .unwrap()
                    .into(),
                1.0,
            ),
        ),
        drum_split(
            "extruded circle",
            offset(
                ExtrusionSurface::over(round(5.0), Direction::Z, (-50.0, 50.0))
                    .unwrap()
                    .into(),
                1.0,
            ),
        ),
        // Spelled: the trim of the larger drum.
        drum_split(
            "offset of a trimmed drum",
            offset(
                TrimmedSurface::new(drum(5.0), (0.0, 3.0), (-50.0, 50.0), T)
                    .unwrap()
                    .into(),
                1.0,
            ),
        ),
        drum_split(
            "trimmed offset drum",
            TrimmedSurface::new(offset(drum(5.0), 1.0), (0.0, 3.0), (-50.0, 50.0), T)
                .unwrap()
                .into(),
        ),
        Split {
            // A radius through zero: the drum of radius 5 offset inward by
            // 7 is the drum of radius 2, its chart a half turn round.
            name: "drum turned inside out",
            surface: offset(drum(5.0), -7.0),
            u: (0.5, 1.5),
            v: (-0.3, 0.3),
            turn: 0.75 + PI,
            inside: 2.0 * 0.75 * 0.6,
            outside: 2.0 * 0.25 * 0.6,
        },
    ];
    for split in &splits {
        assert_split(split, 1e-5);
    }
}

#[test]
fn a_face_on_an_offset_of_an_offset_patch_is_split_with_first_derivatives() {
    // The offset by 1 of the offset by 1 of a rational quarter drum of
    // radius 4 is the quarter drum of radius 6, which the box from 0.75
    // splits as it does the rational patch above. No second derivative
    // carries the polish to the crossings of the face's edges with the
    // box's: they are settled with first derivatives.
    let split = Split {
        name: "offset of an offset patch",
        surface: offset(offset(quarter_drum(4.0), 1.0), 1.0),
        u: (0.0, 1.0),
        v: (0.2, 0.8),
        turn: 0.75,
        inside: 6.0 * (QUARTER - 0.75) * 1.8,
        outside: 6.0 * 0.75 * 1.8,
    };
    assert_split(&split, 1e-5);
}

/// Each face of `solid` whose surface `spell` spells as an offset put on
/// that offset, which must be the same surface chart for chart: every trim
/// means on it what it meant. How many were.
fn spelled_as_offsets(
    model: &mut Model,
    solid: &Shape,
    spell: fn(&SurfaceGeometry) -> Option<SurfaceGeometry>,
) -> usize {
    let mut spelled = 0;
    for face in ogeom_topo::explore(model, solid, Filter::OfType(ShapeType::Face)).unwrap() {
        let Some(NodeData::Face(data)) = model.node(&face).map(|n| n.data()) else {
            unreachable!()
        };
        let id = data.surface;
        let stored = model.geometry().surface(id).unwrap().clone();
        let Some(offset) = spell(&stored) else {
            continue;
        };
        // The premise: the two are one surface.
        let ((u0, u1), (v0, v1)) = stored.domain();
        let (u0, u1) = (u0.max(-1e3), u1.min(1e3));
        let (v0, v1) = (v0.max(-1e3), v1.min(1e3));
        for i in 1..4 {
            for j in 1..4 {
                let u = u0 + (u1 - u0) * f64::from(i) / 4.0;
                let v = v0 + (v1 - v0) * f64::from(j) / 4.0;
                let gap = offset
                    .point_at(u, v, T)
                    .unwrap()
                    .distance(stored.point_at(u, v, T).unwrap());
                assert!(gap < 1e-9, "the offset stands {gap} off at ({u}, {v})");
            }
        }
        *model.geometry_mut().surface_mut(id).unwrap() = offset;
        spelled += 1;
    }
    spelled
}

/// An elementary surface as the offset by 1 of the one a unit inside it
/// along its own normal.
fn as_offset(surface: &SurfaceGeometry) -> Option<SurfaceGeometry> {
    let ((u0, u1), (v0, v1)) = surface.domain();
    Some(offset(
        match surface {
            SurfaceGeometry::Plane(p) => {
                let f = p.plane().frame();
                let n = f.x().vector().cross(f.y().vector());
                PlaneSurface::over(
                    Plane::new(f.with_origin(f.origin() - n)),
                    (u0, u1),
                    (v0, v1),
                )
                .unwrap()
                .into()
            }
            SurfaceGeometry::Cylinder(c) => {
                let c = c.cylinder();
                CylinderSurface::new(
                    Cylinder::new(c.frame(), c.radius() - 1.0, T).unwrap(),
                    (v0, v1),
                )
                .unwrap()
                .into()
            }
            SurfaceGeometry::Cone(c) => {
                // In by 1 along the normal: in from the axis by cos a, and
                // up it by sin a.
                let c = c.cone();
                let (f, a) = (c.frame(), c.half_angle());
                let raised = f.with_origin(f.origin() + f.z().vector() * a.sin());
                ConeSurface::new(
                    Cone::new(raised, c.reference_radius() - a.cos(), a, T).unwrap(),
                    (v0, v1),
                )
                .unwrap()
                .into()
            }
            SurfaceGeometry::Sphere(s) => {
                let s = s.sphere();
                SphereSurface::new(Sphere::new(s.frame(), s.radius() - 1.0, T).unwrap()).into()
            }
            SurfaceGeometry::Torus(t) => {
                let t = t.torus();
                TorusSurface::new(
                    Torus::new(t.frame(), t.major_radius(), t.minor_radius() - 1.0, T).unwrap(),
                )
                .into()
            }
            _ => return None,
        },
        1.0,
    ))
}

/// A drum's wall as the offset by 1 of the circle a unit inside it,
/// extruded: a surface with no analytic spelling.
fn as_extruded_offset(surface: &SurfaceGeometry) -> Option<SurfaceGeometry> {
    let SurfaceGeometry::Cylinder(c) = surface else {
        return None;
    };
    let ((_, _), height) = surface.domain();
    let cylinder = c.cylinder();
    let circle =
        CircleCurve::new(Circle::new(cylinder.frame(), cylinder.radius() - 1.0, T).unwrap());
    Some(offset(
        ExtrusionSurface::over(circle.into(), cylinder.frame().z(), height)
            .unwrap()
            .into(),
        1.0,
    ))
}

/// A solid round the world `z` with faces on offset surfaces, a box
/// holding a quarter turn of it, and the closed-form volumes of the solid
/// and of that quarter.
struct Crossed {
    name: &'static str,
    solid: fn(&mut Model) -> Shape,
    spell: fn(&SurfaceGeometry) -> Option<SurfaceGeometry>,
    whole: f64,
    /// The chord a face with no integrable chart is meshed to, and the
    /// share of the volume the reading may miss by.
    chord: f64,
    within: f64,
}

fn assert_crossed(crossed: &Crossed) {
    let shared = crossed.whole / 4.0;
    let cases: [(&str, bool, f64); 6] = [
        ("common", false, shared),
        ("common", true, shared),
        ("cut", false, crossed.whole - shared),
        ("cut", true, BOX - shared),
        ("fuse", false, BOX + crossed.whole - shared),
        ("fuse", true, BOX + crossed.whole - shared),
    ];
    for (op, swapped, want) in cases {
        let mut model = Model::new();
        let solid = (crossed.solid)(&mut model);
        assert!(
            spelled_as_offsets(&mut model, &solid, crossed.spell) > 0,
            "the premise: a face on an offset"
        );
        let tool = turned_box(&mut model, 0.75);
        let (a, b) = if swapped {
            (&tool, &solid)
        } else {
            (&solid, &tool)
        };
        let built = match op {
            "common" => ogeom_bool::common(&mut model, a, b, T),
            "cut" => ogeom_bool::cut(&mut model, a, b, T),
            _ => ogeom_bool::fuse(&mut model, a, b, T),
        }
        .unwrap_or_else(|e| panic!("{} {op} swapped {swapped}: {e}", crossed.name));
        let check = ogeom_algo::check(&model, &built.shape, T).unwrap();
        assert!(
            check.is_valid(),
            "{} {op} swapped {swapped}: {check}",
            crossed.name
        );
        let got = volume(&model, &built.shape, crossed.chord);
        assert!(
            (got - want).abs() <= crossed.within * want,
            "{} {op} swapped {swapped}: volume {got}, the closed form {want}",
            crossed.name
        );
    }
}

#[test]
fn a_solid_with_faces_on_offsets_is_cut_as_the_solid_they_equal() {
    let drum = |m: &mut Model| {
        ogeom_algo::make_cylinder(m, Frame::WORLD, 6.0, 2.0, T)
            .unwrap()
            .shape
    };
    let cases = [
        Crossed {
            name: "drum",
            solid: drum,
            spell: as_offset,
            whole: PI * 36.0 * 2.0,
            chord: 1e-5,
            within: 1e-9,
        },
        Crossed {
            name: "ball",
            solid: |m| {
                ogeom_algo::make_sphere(m, Frame::WORLD, 3.0, T)
                    .unwrap()
                    .shape
            },
            spell: as_offset,
            whole: 4.0 / 3.0 * PI * 27.0,
            chord: 1e-5,
            within: 1e-9,
        },
        Crossed {
            name: "ring",
            solid: |m| {
                ogeom_algo::make_torus(m, Frame::WORLD, 5.0, 1.5, T)
                    .unwrap()
                    .shape
            },
            spell: as_offset,
            whole: 2.0 * PI * PI * 5.0 * 2.25,
            chord: 1e-5,
            within: 1e-9,
        },
        Crossed {
            name: "frustum",
            solid: |m| {
                ogeom_algo::make_cone(m, Frame::WORLD, 4.0, 2.0, 3.0, T)
                    .unwrap()
                    .shape
            },
            spell: as_offset,
            whole: PI * (16.0 + 8.0 + 4.0),
            chord: 1e-5,
            within: 1e-9,
        },
        Crossed {
            name: "drum on an extruded circle's offset",
            solid: drum,
            spell: as_extruded_offset,
            whole: PI * 36.0 * 2.0,
            chord: 1e-3,
            within: 1e-4,
        },
    ];
    for crossed in &cases {
        assert_crossed(crossed);
    }
}

/// A half space is resolved into the solid its closed surface bounds, on
/// the side its material is: for an offset, the surface the offset equals,
/// and for a drum facing its axis, on the frame it stands on.
#[test]
fn a_half_space_bounded_by_an_offset_or_a_drum_facing_its_axis_keeps_its_side() {
    // The box 20 x 20 x 2 round the world `z` from height 0: it holds every
    // drum and cone here across its height.
    let block = |model: &mut Model| {
        ogeom_algo::make_box(
            model,
            Frame::WORLD.with_origin(Point::new(-10.0, -10.0, 0.0)),
            (20.0, 20.0, 2.0),
            T,
        )
        .unwrap()
        .shape
    };
    let held = 20.0 * 20.0 * 2.0;
    let (sin, tan) = (0.3f64.sin(), 0.3f64.tan());
    // The cone of radius 2 and half-angle 0.3 grown by 0.5 stands at
    // radius 2 + 0.5 cos 0.3 at height -0.5 sin 0.3: pi r^2 integrated
    // from height 0 to 2.
    let at_zero = 0.5f64.mul_add(0.3f64.cos(), 2.0) + 0.5 * sin * tan;
    let cone = PI * (at_zero * at_zero * 2.0 + at_zero * tan * 4.0 + tan * tan * 8.0 / 3.0);
    let cases = [
        // A drum facing its axis, as it is and as the offset by 1 towards
        // its axis of the drum of radius 7.
        (
            "drum facing its axis",
            drum_about(mirrored(), 6.0),
            PI * 36.0 * 2.0,
        ),
        (
            "offset drum facing its axis",
            offset(drum_about(mirrored(), 7.0), 1.0),
            PI * 36.0 * 2.0,
        ),
        (
            "cone",
            offset(
                ConeSurface::new(Cone::new(Frame::WORLD, 2.0, 0.3, T).unwrap(), (-5.0, 5.0))
                    .unwrap()
                    .into(),
                0.5,
            ),
            cone,
        ),
    ];
    for (name, surface, inside) in cases {
        for (material, kept) in [
            (Point::new(0.0, 0.0, 1.0), inside),
            (Point::new(9.0, 9.0, 1.0), held - inside),
        ] {
            for swapped in [false, true] {
                let mut model = Model::new();
                let face = ogeom_algo::make_natural_face(&mut model, surface.clone())
                    .unwrap()
                    .shape;
                let half = ogeom_algo::make_half_space(&mut model, &face, material, T)
                    .unwrap()
                    .shape;
                let tool = block(&mut model);
                let (a, b) = if swapped {
                    (&half, &tool)
                } else {
                    (&tool, &half)
                };
                let common = ogeom_bool::common(&mut model, a, b, T)
                    .unwrap_or_else(|e| panic!("{name} common: {e}"))
                    .shape;
                let cut = ogeom_bool::cut(&mut model, &tool, &half, T)
                    .unwrap_or_else(|e| panic!("{name} cut: {e}"))
                    .shape;
                for (op, shape, want) in [("common", common, kept), ("cut", cut, held - kept)] {
                    let got = volume(&model, &shape, 1e-5);
                    assert!(
                        (got - want).abs() <= 1e-9 * want,
                        "{name} {op} swapped {swapped} with material at {material:?}: volume {got}, the closed form {want}"
                    );
                }
            }
        }
    }
}

/// The cone of reference radius 2 and half-angle 0.3 about the world `z`,
/// over the chart heights `window`.
fn cone_over(window: (f64, f64)) -> SurfaceGeometry {
    ConeSurface::new(Cone::new(Frame::WORLD, 2.0, 0.3, T).unwrap(), window)
        .unwrap()
        .into()
}

/// `∫ (a + b z)² dz` from `z0` to `z1`.
fn squared_linear(a: f64, b: f64, (z0, z1): (f64, f64)) -> f64 {
    let cube = |z: f64| b.mul_add(z, a).powi(3) / (3.0 * b);
    cube(z1) - cube(z0)
}

#[test]
fn a_face_where_its_basis_s_normal_turns_over_is_split_as_the_offset_it_is() {
    let (cos, tan) = (0.3f64.cos(), 0.3f64.tan());
    // Past the cone's apex its radius `2 + v tan 0.3` runs negative: the
    // offset by 0.5 there stands `|r| + 0.5 cos 0.3` from the axis, half a
    // turn round from the chart's angle, over a slant `dv / cos 0.3`.
    let far = |dv: (f64, f64)| {
        let integral = 0.5f64.mul_add(
            cos * (dv.1 - dv.0),
            -(2.0 * (dv.1 - dv.0) + tan * (dv.1 * dv.1 - dv.0 * dv.0) / 2.0),
        );
        integral / cos
    };
    // On the near nappe it stands `r + 0.5 cos 0.3` from the axis.
    let near = |dv: (f64, f64)| {
        0.5f64.mul_add(
            cos * (dv.1 - dv.0),
            2.0 * (dv.1 - dv.0) + tan * (dv.1 * dv.1 - dv.0 * dv.0) / 2.0,
        ) / cos
    };
    // A ring of radii `R` and `r + d` over the tube's angles `v`:
    // `(r + d) du (R dv + (r + d) (sin v1 - sin v0))`.
    let band = |major: f64, minor: f64, v: (f64, f64)| {
        minor * major.mul_add(v.1 - v.0, minor * (v.1.sin() - v.0.sin()))
    };
    let profile = Frame::new(
        Point::new(1.0, 0.0, 0.0),
        Direction::new(-Vector::Y, T).unwrap(),
        Direction::X,
        T,
    )
    .unwrap();
    let crossing_axis: SurfaceGeometry = RevolutionSurface::over(
        CircleCurve::new(Circle::new(profile, 2.0, T).unwrap()).into(),
        Axis::new(Point::ORIGIN, Direction::Z),
        (0.0, 2.0 * PI),
    )
    .unwrap()
    .into();
    let cases = [
        // Spelled: a window wholly past the apex is the far nappe's cone,
        // split as that cone is.
        (
            Split {
                name: "cone past its apex",
                surface: offset(cone_over((-20.0, -10.0)), 0.5),
                u: (0.5, 1.5),
                v: (-15.0, -12.0),
                turn: 0.75 + PI,
                inside: 0.75 * far((-15.0, -12.0)),
                outside: 0.25 * far((-15.0, -12.0)),
            },
            1e-9,
        ),
        (
            Split {
                name: "cone past its apex, offset twice",
                surface: offset(offset(cone_over((-20.0, -10.0)), 0.25), 0.25),
                u: (0.5, 1.5),
                v: (-15.0, -12.0),
                turn: 0.75 + PI,
                inside: 0.75 * far((-15.0, -12.0)),
                outside: 0.25 * far((-15.0, -12.0)),
            },
            1e-9,
        ),
        // The surface's window turns over where the face's does not: the
        // offset over the face's own heights is the nappe's grown cone, the
        // window a file gives a cone included.
        (
            Split {
                name: "near nappe of a cone past its apex",
                surface: offset(cone_over((-20.0, 5.0)), 0.5),
                u: (0.5, 1.5),
                v: (0.0, 1.0),
                turn: 0.75,
                inside: 0.75 * near((0.0, 1.0)),
                outside: 0.25 * near((0.0, 1.0)),
            },
            1e-9,
        ),
        (
            Split {
                name: "near nappe of a cone over both",
                surface: offset(cone_over((-1e5, 1e5)), 0.5),
                u: (0.5, 1.5),
                v: (0.0, 1.0),
                turn: 0.75,
                inside: 0.75 * near((0.0, 1.0)),
                outside: 0.25 * near((0.0, 1.0)),
            },
            1e-9,
        ),
        (
            Split {
                name: "far nappe of a cone over both",
                surface: offset(cone_over((-1e5, 1e5)), 0.5),
                u: (0.5, 1.5),
                v: (-15.0, -12.0),
                turn: 0.75 + PI,
                inside: 0.75 * far((-15.0, -12.0)),
                outside: 0.25 * far((-15.0, -12.0)),
            },
            1e-9,
        ),
        // No spelling: the basis's normal turns over inside its window,
        // and the face splits on the general path.
        (
            Split {
                name: "spindle ring's outer band",
                surface: offset(
                    TorusSurface::new(Torus::new(Frame::WORLD, 1.0, 2.0, T).unwrap()).into(),
                    0.3,
                ),
                u: (0.5, 1.5),
                v: (-0.3, 0.3),
                turn: 0.75,
                inside: 0.75 * band(1.0, 2.3, (-0.3, 0.3)),
                outside: 0.25 * band(1.0, 2.3, (-0.3, 0.3)),
            },
            1e-5,
        ),
        (
            Split {
                name: "outer band of a circle crossing the axis, revolved",
                surface: offset(crossing_axis, 0.3),
                u: (0.5, 1.5),
                v: (0.1, 0.5),
                turn: 0.75,
                inside: 0.75 * band(1.0, 2.3, (0.1, 0.5)),
                outside: 0.25 * band(1.0, 2.3, (0.1, 0.5)),
            },
            1e-5,
        ),
    ];
    for (split, within) in &cases {
        assert_split(split, *within);
    }
}

#[test]
fn a_half_space_bounded_by_a_cone_past_its_apex_keeps_the_far_nappe_s_side() {
    // The far nappe of the cone of radius 2 and half-angle 0.3, heights
    // -20 to -10, and its offset by 0.5: across the slab from height -14
    // to -12 the far nappe stands `-(2 + z tan 0.3)` from the axis, and
    // its offset, raised by `0.5 sin 0.3`, that plus `0.5 cos 0.3`.
    let (sin, cos, tan) = (0.3f64.sin(), 0.3f64.cos(), 0.3f64.tan());
    let heights = (-14.0, -12.0);
    let slab = |model: &mut Model| {
        ogeom_algo::make_box(
            model,
            Frame::WORLD.with_origin(Point::new(-10.0, -10.0, heights.0)),
            (20.0, 20.0, 2.0),
            T,
        )
        .unwrap()
        .shape
    };
    let held = 20.0 * 20.0 * 2.0;
    let grown = 0.5f64.mul_add(sin * tan, 0.5f64.mul_add(cos, -2.0));
    let cases = [
        (
            "far nappe",
            cone_over((-20.0, -10.0)),
            PI * squared_linear(-2.0, -tan, heights),
        ),
        (
            "far nappe's offset",
            offset(cone_over((-20.0, -10.0)), 0.5),
            PI * squared_linear(grown, -tan, heights),
        ),
    ];
    for (name, surface, inside) in cases {
        for (material, kept) in [
            (Point::new(0.0, 0.0, -13.0), inside),
            (Point::new(9.0, 9.0, -13.0), held - inside),
        ] {
            let mut model = Model::new();
            let face = ogeom_algo::make_natural_face(&mut model, surface.clone())
                .unwrap()
                .shape;
            let half = ogeom_algo::make_half_space(&mut model, &face, material, T)
                .unwrap()
                .shape;
            let tool = slab(&mut model);
            let common = ogeom_bool::common(&mut model, &tool, &half, T)
                .unwrap_or_else(|e| panic!("{name} common: {e}"))
                .shape;
            let cut = ogeom_bool::cut(&mut model, &tool, &half, T)
                .unwrap_or_else(|e| panic!("{name} cut: {e}"))
                .shape;
            for (op, shape, want) in [("common", common, kept), ("cut", cut, held - kept)] {
                let got = volume(&model, &shape, 1e-5);
                assert!(
                    (got - want).abs() <= 1e-9 * want,
                    "{name} {op} with material at {material:?}: volume {got}, the closed form {want}"
                );
            }
        }
    }
}

#[test]
fn a_placed_solid_with_a_wall_on_an_offset_is_cut_as_the_solid_it_equals_and_says_so() {
    // A frustum of radii 4 and 2 and height 3 with its wall put on the
    // offset by 1 of the cone a unit inside it: the caps' edges keep their
    // images on the wall's stored surface. Placed by a turn and a move,
    // and by a mirror, with the box placed alike, the quarter the box
    // holds is cut off as from the frustum itself, and the history traces
    // the wall to the pieces of it left, each on the cone it equals.
    let whole = PI * (16.0 + 8.0 + 4.0);
    let wall = PI * (4.0 + 2.0) * 13.0f64.sqrt();
    let turn = ogeom_math::Transform::rotation(
        Axis::new(
            Point::new(0.3, -0.2, 0.4),
            Direction::new(Vector::new(0.2, 1.0, 0.3), T).unwrap(),
        ),
        1.1,
    ) * ogeom_math::Transform::translation(Vector::new(2.0, -1.0, 3.0));
    let mirror = ogeom_math::Transform::plane_mirror(
        Point::new(0.3, -0.2, 0.4),
        Direction::new(Vector::new(1.0, 1.0, 0.5), T).unwrap(),
    );
    for (placement_name, placement) in [("turned and moved", turn), ("mirrored", mirror)] {
        for (op, kept, wall_kept) in [
            ("common", whole / 4.0, wall / 4.0),
            ("cut", whole * 0.75, wall * 0.75),
        ] {
            let name = format!("{placement_name} {op}");
            let mut model = Model::new();
            let solid = ogeom_algo::make_cone(&mut model, Frame::WORLD, 4.0, 2.0, 3.0, T)
                .unwrap()
                .shape;
            assert_eq!(spelled_as_offsets(&mut model, &solid, as_offset_wall), 1);
            let tool = turned_box(&mut model, 0.75);
            let solid = model.placed(&solid, placement);
            let tool = model.placed(&tool, placement);
            let side = explore_unique(&model, &solid, ShapeType::Face)
                .unwrap()
                .into_iter()
                .find(|f| {
                    let Some(NodeData::Face(data)) = model.node(f).map(|n| n.data()) else {
                        return false;
                    };
                    matches!(
                        model.geometry().surface(data.surface),
                        Some(SurfaceGeometry::Offset(_))
                    )
                })
                .unwrap();
            let built = match op {
                "common" => ogeom_bool::common(&mut model, &solid, &tool, T),
                _ => ogeom_bool::cut(&mut model, &solid, &tool, T),
            }
            .unwrap_or_else(|e| panic!("{name}: {e}"));
            let check = ogeom_algo::check(&model, &built.shape, T).unwrap();
            assert!(check.is_valid(), "{name}: {check}");
            let got = volume(&model, &built.shape, 1e-5);
            assert!(
                (got - kept).abs() <= 1e-9 * kept,
                "{name}: volume {got}, the closed form {kept}"
            );
            // Every piece the history names for the wall is a face of the
            // result on the cone the wall equals, its apex at height 6 and
            // its half-angle that of a rise of 2 in 3, and together they
            // are the wall's share.
            let result = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
            let traced = built.history.trace(&side);
            assert!(!traced.is_empty(), "{name}: the wall traced to nothing");
            let mut area_traced = 0.0;
            for piece in traced {
                assert!(
                    result.iter().any(|f| f.is_same(piece)),
                    "{name}: a traced piece not in the result"
                );
                let Some(NodeData::Face(data)) = model.node(piece).map(|n| n.data()) else {
                    panic!("{name}: a traced piece holds no face")
                };
                let Some(SurfaceGeometry::Cone(c)) = model.geometry().surface(data.surface) else {
                    panic!("{name}: a piece of the wall on no cone")
                };
                let cone = c.cone();
                let apex = placement.apply(Point::new(0.0, 0.0, 6.0));
                assert!(
                    cone.apex().distance(apex) < 1e-9
                        && (cone.half_angle().abs() - (2.0f64 / 3.0).atan()).abs() < 1e-12,
                    "{name}: a piece of the wall on {cone:?}"
                );
                area_traced += area(&model, piece);
            }
            assert!(
                (area_traced - wall_kept).abs() <= 1e-9 * wall_kept,
                "{name}: the wall's pieces' area {area_traced}, the closed form {wall_kept}"
            );
            // And every face of the result is the image of one face given.
            let given: Vec<Shape> = explore_unique(&model, &solid, ShapeType::Face)
                .unwrap()
                .into_iter()
                .chain(explore_unique(&model, &tool, ShapeType::Face).unwrap())
                .collect();
            for face in &result {
                let sources = given
                    .iter()
                    .filter(|g| built.history.trace(g).iter().any(|f| f.is_same(face)))
                    .count();
                assert_eq!(
                    sources, 1,
                    "{name}: a result face from {sources} faces given"
                );
            }
        }
    }
}

/// [`as_offset`] for a cone's wall alone.
fn as_offset_wall(surface: &SurfaceGeometry) -> Option<SurfaceGeometry> {
    match surface {
        SurfaceGeometry::Cone(_) => as_offset(surface),
        _ => None,
    }
}

#[test]
fn a_face_on_an_offset_of_a_trimmed_cone_ending_at_its_apex_is_split_as_the_grown_cone() {
    // The cone of radius 2 and half-angle 0.3, its window passing its apex,
    // trimmed to the heights from the apex up to 1 and offset by 0.5: the
    // trim of the grown near nappe, its chart's row at the apex the circle
    // of radius 0.5 cos 0.3 the apex grows into. A face from the apex's row
    // up to height 1 is split by the box from 0.75 as the grown cone's is.
    let (cos, tan) = (0.3f64.cos(), 0.3f64.tan());
    let apex = -2.0 / tan;
    let trimmed: SurfaceGeometry =
        TrimmedSurface::new(cone_over((-20.0, 5.0)), (0.0, 2.0 * PI), (apex, 1.0), T)
            .unwrap()
            .into();
    // Over heights `apex .. 1` the grown radius `r + 0.5 cos 0.3` with
    // `r = tan 0.3 (v - apex)` integrates to `tan (1 - apex)² / 2 + 0.5
    // cos (1 - apex)`, over the slant `dv / cos 0.3`.
    let rise: f64 = 1.0 - apex;
    let per_turn = 0.5f64.mul_add(cos * rise, tan * rise * rise / 2.0) / cos;
    assert_split(
        &Split {
            name: "trimmed cone at its apex",
            surface: offset(trimmed, 0.5),
            u: (0.5, 1.5),
            v: (apex, 1.0),
            turn: 0.75,
            inside: 0.75 * per_turn,
            outside: 0.25 * per_turn,
        },
        1e-5,
    );
}

#[test]
fn a_half_space_bounded_by_a_tilted_cone_s_face_reads_its_nappe_off_its_edges() {
    // A tilted cone of base radius 2 and height 3, pointed or ending at
    // radius 0.1, its wall's window widened past the apex as a file's cone
    // comes. Across the slab from height 0.5 to 2.5 in the cone's frame the
    // wall stands `r0 + z tan` from its axis, so the part inside it holds
    // `pi * integral of r^2`. A world box about the tilted pointed wall
    // reaches below its apex, and the nappe was read off that box.
    let tilted = Frame::new(
        Point::new(0.3, -0.2, 0.4),
        Direction::new(Vector::new(0.5, 0.2, 1.0), T).unwrap(),
        Direction::new(Vector::new(1.0, 0.0, -0.5), T).unwrap(),
        T,
    )
    .unwrap();
    let heights = (0.5, 2.5);
    for top in [0.0, 0.1] {
        let mut model = Model::new();
        let solid = ogeom_algo::make_cone(&mut model, tilted, 2.0, top, 3.0, T)
            .unwrap()
            .shape;
        let (face, id, cone) = explore_unique(&model, &solid, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find_map(|f| {
                let id = model.node(&f)?.data().as_face()?.surface;
                match model.geometry().surface(id)? {
                    SurfaceGeometry::Cone(c) => Some((f, id, c.cone())),
                    _ => None,
                }
            })
            .unwrap();
        *model.geometry_mut().surface_mut(id).unwrap() =
            ConeSurface::new(cone, (-1e5, 1e5)).unwrap().into();
        let frame = cone.frame();
        let slope = cone.half_angle().tan();
        let inside = PI * squared_linear(cone.reference_radius(), slope, heights);
        let corner = frame.to_world(Point::new(-5.0, -5.0, heights.0));
        let slab = Frame::from_axes(corner, frame.x(), frame.y(), frame.z(), T).unwrap();
        let held = 10.0 * 10.0 * (heights.1 - heights.0);
        let mid = 0.5 * (heights.0 + heights.1);
        for (material, kept) in [
            (frame.to_world(Point::new(0.0, 0.0, mid)), inside),
            (frame.to_world(Point::new(4.5, 4.5, mid)), held - inside),
        ] {
            let mut model = model.clone();
            let half = ogeom_algo::make_half_space(&mut model, &face, material, T)
                .unwrap()
                .shape;
            let tool = ogeom_algo::make_box(&mut model, slab, (10.0, 10.0, 2.0), T)
                .unwrap()
                .shape;
            let common = ogeom_bool::common(&mut model, &tool, &half, T)
                .unwrap_or_else(|e| panic!("top {top} common: {e}"))
                .shape;
            let got = volume(&model, &common, 1e-5);
            assert!(
                (got - kept).abs() <= 1e-9 * kept,
                "top {top}, material at {material:?}: volume {got}, the closed form {kept}"
            );
        }
    }
    // A face across the apex still reaches both nappes.
    let mut model = Model::new();
    let face = ogeom_algo::make_natural_face(&mut model, cone_over((-10.0, 5.0)))
        .unwrap()
        .shape;
    let half = ogeom_algo::make_half_space(&mut model, &face, Point::new(0.0, 0.0, 1.0), T)
        .unwrap()
        .shape;
    let slab = ogeom_algo::make_box(
        &mut model,
        Frame::WORLD.with_origin(Point::new(-5.0, -5.0, 0.0)),
        (10.0, 10.0, 2.0),
        T,
    )
    .unwrap()
    .shape;
    let refused = ogeom_bool::common(&mut model, &slab, &half, T).unwrap_err();
    assert!(
        refused.to_string().contains("reaches both nappes"),
        "a face across the apex: {refused}"
    );
}
