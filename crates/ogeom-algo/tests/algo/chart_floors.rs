//! Faces the chart integral takes in closed form where rounding alone
//! stands in the way of its usual agreement: curved trims past a closed
//! chart's seam, a face a hair across on a large ball, and faces far from
//! the origin. Each measures its closed form at the default deflection,
//! reporting zero.
#![allow(clippy::unwrap_used, reason = "test code")]

use core::f64::consts::{PI, TAU};

use ogeom_algo::{MassProperties, surface_properties, volume_properties};
use ogeom_core::{Tolerance, Tolerances};
use ogeom_geom::{
    BSpline2d, BSplineCurve, Curve, Curve2d as _, CurveOnSurface, CylinderSurface,
    ExtrusionSurface, PlanarCurve, SphereSurface, Surface as _, SurfaceGeometry,
};
use ogeom_math::{
    Axis, Cylinder, Direction, Frame, KnotVector, Point, Point2, Sphere, Transform, Transform2,
    Vector, Vector2,
};
use ogeom_mesh::Deflection;
use ogeom_topo::{EdgeData, EdgeRepr, Location, Model, Orientation, Shape, ShapeType, VertexData};

const T: Tolerances = Tolerances::millimetres();

/// The chart spline through `poles` on `knots` of `degree`.
fn spline(knots: &[f64], degree: usize, poles: &[(f64, f64)]) -> PlanarCurve {
    BSpline2d::new(
        KnotVector::new(knots.to_vec(), degree).unwrap(),
        poles.iter().map(|&(u, v)| Point2::new(u, v)).collect(),
        T,
    )
    .unwrap()
    .into()
}

/// The chart line from `a` to `b` over `[0, 1]`.
fn line(a: (f64, f64), b: (f64, f64)) -> PlanarCurve {
    spline(&[0.0, 0.0, 1.0, 1.0], 1, &[a, b])
}

/// The face of `surface` bounded by `loops`, each a closed run of chart
/// pieces end to end, the first the outer one; each piece an edge whose
/// curve is the piece on the surface.
fn face(m: &mut Model, surface: &SurfaceGeometry, loops: &[Vec<PlanarCurve>]) -> Shape {
    let id = m.geometry_mut().add_surface(surface.clone());
    let mut wires = Vec::new();
    for pieces in loops {
        let vertices: Vec<Shape> = pieces
            .iter()
            .map(|c| {
                let p = c.point_at(c.domain().0, T).unwrap();
                m.add_vertex(VertexData::new(surface.point_at(p.x, p.y, T).unwrap()))
            })
            .collect();
        let mut edges = Vec::new();
        for (k, chart) in pieces.iter().enumerate() {
            let range = chart.domain();
            let curve = Curve::OnSurface(Box::new(CurveOnSurface::new(
                chart.clone(),
                surface.clone(),
            )));
            let mut data = EdgeData::new();
            data.tolerance = Tolerance::new(1e-7).unwrap();
            let curve = m.geometry_mut().add_curve(curve);
            let pcurve = m.geometry_mut().add_pcurve(chart.clone());
            data.representations.push(EdgeRepr::Curve3d {
                curve,
                location: Location::identity(),
                range,
            });
            data.representations.push(EdgeRepr::PCurve {
                curve: pcurve,
                surface: id,
                location: Location::identity(),
                range,
            });
            let ends = [
                vertices[k].clone(),
                vertices[(k + 1) % pieces.len()].clone(),
            ];
            edges.push(m.add_edge(data, &ends).unwrap());
        }
        wires.push(ogeom_algo::make_wire(m, &edges, T).unwrap().shape);
    }
    ogeom_algo::make_face_on(m, id, &wires, T).unwrap().shape
}

/// Checks `got` is exact, of `want` to a share `within`.
fn holds(case: &str, got: &MassProperties, want: f64, within: f64) {
    assert!(
        got.deflection == 0.0 && (got.mass - want).abs() <= within * want,
        "{case}: {} against {want}, at a deflection of {}",
        got.mass,
        got.deflection
    );
}

/// The chart square `[u0, u0 + 0.6] x [-0.3, 0.3]` walked anticlockwise,
/// its left side one quadratic spline bulging out to `u0 - depth` over
/// `|v| < 0.15`, a parabolic arc between double knots: a lobe of chart
/// area `2/3 * 0.3 * depth`.
fn square_with_lobe(u0: f64, depth: f64) -> Vec<PlanarCurve> {
    let u1 = u0 + 0.6;
    vec![
        line((u0, -0.3), (u1, -0.3)),
        line((u1, -0.3), (u1, 0.3)),
        line((u1, 0.3), (u0, 0.3)),
        spline(
            &[0.0, 0.0, 0.0, 0.3, 0.3, 0.6, 0.6, 1.0, 1.0, 1.0],
            2,
            &[
                (u0, 0.3),
                (u0, 0.225),
                (u0, 0.15),
                (u0 - 2.0 * depth, 0.0),
                (u0, -0.15),
                (u0, -0.225),
                (u0, -0.3),
            ],
        ),
    ]
}

/// Each piece moved by `by` along the chart's `u`.
fn moved(pieces: Vec<PlanarCurve>, by: f64) -> Vec<PlanarCurve> {
    let shift = Transform2::translation(Vector2::new(by, 0.0));
    pieces
        .into_iter()
        .map(|c| c.transformed(&shift, T).unwrap())
        .collect()
}

#[test]
fn curved_trims_past_a_cylinders_seam_have_their_closed_areas() {
    // A drum of radius 5 about `z`, whose chart closes at `u = 0`: each
    // face of it has five times its chart area.
    let drum = |origin: Point| -> SurfaceGeometry {
        let frame = Frame::new(origin, Direction::Z, Direction::X, T).unwrap();
        CylinderSurface::new(Cylinder::new(frame, 5.0, T).unwrap(), (-10.0, 10.0))
            .unwrap()
            .into()
    };
    let lobe = |depth: f64| 0.2 * depth;
    // A lens round `(0, 0)`, two parabolic arcs across `u = 0`, walked
    // clockwise: a hole of chart area `0.12`.
    let ends = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let lens = vec![
        spline(&ends, 2, &[(-0.3, 0.0), (0.0, 0.3), (0.3, 0.0)]),
        spline(&ends, 2, &[(0.3, 0.0), (0.0, -0.3), (-0.3, 0.0)]),
    ];
    let square = vec![
        line((-1.0, -1.0), (1.0, -1.0)),
        line((1.0, -1.0), (1.0, 1.0)),
        line((1.0, 1.0), (-1.0, 1.0)),
        line((-1.0, 1.0), (-1.0, -1.0)),
    ];
    let far = Point::new(1e5, 1e5, -1e5);
    let cases: Vec<(&str, Point, Vec<Vec<PlanarCurve>>, f64)> = vec![
        (
            "a lobe out past the seam to u = -0.3",
            Point::ORIGIN,
            vec![square_with_lobe(0.2, 0.5)],
            0.36 + lobe(0.5),
        ),
        (
            "a lobe out past the seam to u = -2",
            Point::ORIGIN,
            vec![square_with_lobe(0.2, 2.2)],
            0.36 + lobe(2.2),
        ),
        (
            "a square across the seam, its lobe past it too",
            Point::ORIGIN,
            vec![square_with_lobe(-0.3, 0.5)],
            0.36 + lobe(0.5),
        ),
        (
            "a lobe past the seam stated two turns down",
            Point::ORIGIN,
            vec![moved(square_with_lobe(0.2, 0.5), -2.0 * TAU)],
            0.36 + lobe(0.5),
        ),
        (
            "a curved hole across the seam",
            Point::ORIGIN,
            vec![square.clone(), lens.clone()],
            4.0 - 0.12,
        ),
        (
            "a lobe past the seam far from the origin",
            far,
            vec![square_with_lobe(0.2, 0.5)],
            0.36 + lobe(0.5),
        ),
        (
            "a curved hole across the seam far from the origin",
            far,
            vec![square, lens],
            4.0 - 0.12,
        ),
    ];
    for (case, origin, loops, chart_area) in cases {
        let mut m = Model::new();
        let f = face(&mut m, &drum(origin), &loops);
        assert!(ogeom_algo::check(&m, &f, T).unwrap().is_valid(), "{case}");
        let got = surface_properties(&m, &f, Deflection::default(), T).unwrap();
        holds(case, &got, 5.0 * chart_area, 1e-12);
        // Even about the drum's `v = 0`.
        assert!(
            (got.centre.z - origin.z).abs() <= 1e-12 * (1.0 + origin.z.abs()),
            "{case}: centre {:?}",
            got.centre
        );
    }
}

/// The arc length of the quadratic Bezier on `p0`, `p1`, `p2` from its
/// share `s1` to `s2`: its speed is `2 |b + a s|`, `a = p0 - 2 p1 + p2`,
/// `b = p1 - p0`, which is `2 |a| sqrt(x^2 + k^2)` in `x = s + a.b / |a|^2`
/// and integrates through `asinh`.
fn bezier_arc(p0: Vector, p1: Vector, p2: Vector, (s1, s2): (f64, f64)) -> f64 {
    let (a, b) = (p0 - p1 * 2.0 + p2, p1 - p0);
    let aa = a.dot(a);
    // Poles on a line, to rounding: the chord, the span running one way.
    if a.cross(b).magnitude() <= 1e-15 * b.dot(b) {
        return (b * (2.0 * (s2 - s1)) + a * (s2 * s2 - s1 * s1)).magnitude();
    }
    let shift = a.dot(b) / aa;
    let k = (b.dot(b) / aa - shift * shift).max(0.0).sqrt();
    let g = |x: f64| x * (x * x + k * k).sqrt() + k * k * (x / k).asinh();
    aa.sqrt() * (g(s2 + shift) - g(s1 + shift))
}

/// The side face of a prism over a quadratic lobe `1e-3` deep, the lobe
/// over `1e-4` of its edge's parameter, with the notch a box over
/// `|v| < 0.1` leaves in its lower half: the extrusion of the left side,
/// `(0.2, 0.3)` down to `(0.2, -0.3)`, of the plane `z = 0` through
/// `origin`, two high. Its area, from the arc lengths of the curve's
/// spans as its poles stand, rounded where `origin` is far out.
fn notched_side(m: &mut Model, origin: Point) -> (Shape, f64) {
    let (a, b) = (0.51, 0.5101);
    let poles = [
        (0.2, 0.3),
        (0.2, 0.225),
        (0.2, 0.15),
        (0.198, 0.0),
        (0.2, -0.15),
        (0.2, -0.225),
        (0.2, -0.3),
    ];
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, a, a, b, b, 1.0, 1.0, 1.0], 2).unwrap();
    let lifted: Vec<Point> = poles
        .iter()
        .map(|&(u, v)| origin + Vector::new(u, v, 0.0))
        .collect();
    let curve: Curve = BSplineCurve::new(knots, lifted.clone(), T).unwrap().into();
    let side: SurfaceGeometry = ExtrusionSurface::new(curve, Direction::Z, 2.0)
        .unwrap()
        .into();
    // Along the arc, at its share `s`, `v = 0.15 (1 - 2 s)`: the box's
    // sides `v = 0.1` and `-0.1` cross it at `s = 1/6` and `5/6`.
    let (t1, t2) = (a + (b - a) / 6.0, a + (b - a) * 5.0 / 6.0);
    let ring = vec![
        line((0.0, 0.0), (t1, 0.0)),
        line((t1, 0.0), (t1, 1.0)),
        line((t1, 1.0), (t2, 1.0)),
        line((t2, 1.0), (t2, 0.0)),
        line((t2, 0.0), (1.0, 0.0)),
        line((1.0, 0.0), (1.0, 2.0)),
        line((1.0, 2.0), (0.0, 2.0)),
        line((0.0, 2.0), (0.0, 0.0)),
    ];
    let f = face(m, &side, &[ring]);
    // Each span between the double knots is the Bezier on three poles,
    // read against `origin`, which a pole near it is moved from exactly.
    let q: Vec<Vector> = lifted.iter().map(|p| *p - origin).collect();
    let span = |k: usize, s: (f64, f64)| bezier_arc(q[k], q[k + 1], q[k + 2], s);
    let edge = span(0, (0.0, 1.0)) + span(2, (0.0, 1.0)) + span(4, (0.0, 1.0));
    let notch = span(2, ((t1 - a) / (b - a), (t2 - a) / (b - a)));
    (f, 2.0 * edge - notch)
}

#[test]
fn a_notched_side_face_over_a_shallow_lobe_has_its_closed_area_far_from_the_origin() {
    for origin in [
        Point::ORIGIN,
        Point::new(1e3, 0.0, 0.0),
        Point::new(1e5, 1e5, -1e5),
    ] {
        let mut m = Model::new();
        let (f, area) = notched_side(&mut m, origin);
        let case = format!("the notched side at {origin:?}");
        assert!(ogeom_algo::check(&m, &f, T).unwrap().is_valid(), "{case}");
        let got = surface_properties(&m, &f, Deflection::default(), T).unwrap();
        holds(&case, &got, area, 1e-12);
    }
}

/// The cap of height `h` of a ball of radius `p`.
fn cap(h: f64, p: f64) -> f64 {
    PI * h * h * (3.0 * p - h) / 3.0
}

/// A drum of radius `rho` along `x`, `h` long, whose near end is the cap
/// of a ball of radius `big` through that end's rim: a hair high, spanning
/// `rho / big` of the ball's chart about its parameter `pi`. Its volume.
fn capped_drum(m: &mut Model, rho: f64, big: f64, h: f64) -> (Shape, f64) {
    let x = rho * rho / (big * big);
    let k = big * x / (1.0 + (1.0 - x).sqrt());
    let x0 = 1e-3;
    let drum = ogeom_algo::make_cylinder(
        m,
        Frame::about(Point::new(x0, 0.0, 0.0), Direction::X),
        rho,
        h,
        T,
    )
    .unwrap()
    .shape;
    // The ball's centre stands `big - k` past the rim's plane.
    let at = Frame::new(
        Point::new(x0 - k + big, 0.0, 0.0),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let ball: SurfaceGeometry = SphereSurface::new(Sphere::new(at, big, T).unwrap()).into();
    let mut faces = Vec::new();
    let mut end = None;
    for face in ogeom_topo::explore_unique(m, &drum, ShapeType::Face).unwrap() {
        let id = m.node(&face).unwrap().data().as_face().unwrap().surface;
        let near = match m.geometry().surface(id).unwrap() {
            SurfaceGeometry::Plane(plane) => plane.plane().frame().origin().x < x0 + 0.5 * h,
            _ => false,
        };
        if !near {
            faces.push(face);
            continue;
        }
        // The near end's rim, walked so the cap keeps the material on its
        // left.
        let wire = m.ordered_children_of(&face).unwrap()[0].clone();
        let mut edges = m.ordered_children_of(&wire).unwrap();
        if face.orientation() == Orientation::Reversed {
            edges = edges.into_iter().rev().map(|e| e.reversed()).collect();
        }
        end = Some(
            ogeom_algo::make_face_with_pcurves(m, ball.clone(), &[edges], T)
                .unwrap()
                .shape,
        );
    }
    faces.push(end.unwrap());
    let shell = ogeom_algo::make_shell(m, &faces).unwrap().shape;
    let solid = ogeom_algo::make_solid(m, &[shell]).unwrap().shape;
    (solid, PI * rho * rho * h + cap(k, big))
}

#[test]
fn a_drum_capped_by_a_hair_of_a_large_ball_has_its_closed_volume() {
    // The cap spans `rho / big` of its ball's chart about the parameter
    // `pi`, where at a radius of a thousand its points stand to
    // `eps pi big`, `7e-13`, a part in `1e8` of the cap.
    for big in [1.0, 10.0, 100.0, 1000.0] {
        let mut m = Model::new();
        let (solid, volume) = capped_drum(&mut m, 8.66e-5, big, 1e-4);
        let case = format!("a drum capped by a ball of radius {big}");
        assert!(
            ogeom_algo::check(&m, &solid, T).unwrap().is_valid(),
            "{case}"
        );
        let got = volume_properties(&m, &solid, Deflection::default(), T).unwrap();
        holds(&case, &got, volume, 1e-9);
    }
}

/// A drum of radius `8.66e-5`, `1e-4` long along `x` from `(1e-3, 0, 0)`,
/// placed by a datum `2.3e5` out, turned or mirrored on the way: its
/// volume, centre and inertia are the drum's own carried through the
/// placement, the volume to a part in `1e12`, as at home, where sampling
/// it placed rounds every sample by `eps` times the distance moved.
#[test]
fn a_drum_placed_far_out_measures_as_at_home() {
    let (r, h) = (8.66e-5, 1e-4);
    let volume = PI * r * r * h;
    let along = volume * r * r / 2.0;
    let across = volume * (3.0 * r * r + h * h) / 12.0;
    let far = Transform::translation(Vector::new(1e5, -3e4, 2e5));
    let turn = Transform::rotation(
        Axis::new(
            Point::new(1.0, 0.0, 0.0),
            Direction::new(Vector::new(0.2, 1.0, 0.3), T).unwrap(),
        ),
        0.7,
    );
    let mirror = Transform::plane_mirror(
        Point::new(0.3, -0.2, 0.1),
        Direction::new(Vector::new(1.0, 2.0, -0.5), T).unwrap(),
    );
    for (name, placement) in [
        ("far", far),
        ("turned", far * turn),
        ("mirrored", mirror * far),
    ] {
        let mut m = Model::new();
        let drum = ogeom_algo::make_cylinder(
            &mut m,
            Frame::about(Point::new(1e-3, 0.0, 0.0), Direction::X),
            r,
            h,
            T,
        )
        .unwrap()
        .shape;
        let datum = m.add_datum(placement);
        let placed = drum.moved(&Location::of(datum));
        let got = volume_properties(&m, &placed, Deflection::default(), T).unwrap();
        holds(name, &got, volume, 1e-12);
        let centre = placement.apply(Point::new(1e-3 + h / 2.0, 0.0, 0.0));
        let off = (got.centre - centre).magnitude();
        assert!(
            off <= 8.0 * f64::EPSILON * centre.to_vector().magnitude(),
            "{name}: centre {off} off"
        );
        // The drum's tensor `diag(along, across, across)` turned with it.
        let axis = placement.apply_vector(Vector::new(1.0, 0.0, 0.0));
        let a = [axis.x, axis.y, axis.z];
        for (i, row) in got.inertia.rows.iter().enumerate() {
            for (j, &value) in row.iter().enumerate() {
                let identity = if i == j { across } else { 0.0 };
                let want = identity + (along - across) * a[i] * a[j];
                assert!(
                    (value - want).abs() <= 1e-12 * across,
                    "{name}: inertia [{i}][{j}] {value} against {want}"
                );
            }
        }
    }
}
