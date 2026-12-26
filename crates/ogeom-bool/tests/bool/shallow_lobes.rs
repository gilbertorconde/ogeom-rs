#![allow(clippy::unwrap_used)]

use ogeom_core::Tolerances;
use ogeom_geom::{
    BSpline2d, BSplineCurve, Curve, CurveOnSurface, CylinderSurface, PlanarCurve, PlaneSurface,
    Surface as _, SurfaceGeometry,
};
use ogeom_math::{Cylinder, Direction, Frame, KnotVector, Plane, Point, Point2, Vector};
use ogeom_topo::{EdgeData, EdgeRepr, Location, Model, Shape, VertexData};

const T: Tolerances = Tolerances::millimetres();

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Lobe {
    Polyline,
    Quadratic,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Side {
    Left,
    Right,
}

/// One edge as a clamped spline: degree, interior knots, control points.
struct Piece {
    degree: usize,
    interior: Vec<f64>,
    points: Vec<Point2>,
}

impl Piece {
    fn line(a: Point2, b: Point2) -> Self {
        Self {
            degree: 1,
            interior: vec![],
            points: vec![a, b],
        }
    }

    fn mirrored(&self) -> Self {
        let mut interior: Vec<f64> = self.interior.iter().map(|k| 1.0 - k).collect();
        interior.reverse();
        let mut points: Vec<Point2> = self
            .points
            .iter()
            .map(|p| Point2::new(1.0 - p.x, p.y))
            .collect();
        points.reverse();
        Self {
            degree: self.degree,
            interior,
            points,
        }
    }

    fn knots(&self) -> KnotVector {
        let mut knots = vec![0.0; self.degree + 1];
        knots.extend_from_slice(&self.interior);
        knots.extend(std::iter::repeat_n(1.0, self.degree + 1));
        KnotVector::new(knots, self.degree).unwrap()
    }

    fn pcurve(&self) -> PlanarCurve {
        BSpline2d::new(self.knots(), self.points.clone(), T)
            .unwrap()
            .into()
    }
}

/// The chart square [0.2, 0.8] x [-0.3, 0.3] walked anticlockwise, its
/// left side carrying a lobe `depth` deep over `span` of its parameter;
/// on the right side where `side` says so, mirrored about u = 0.5.
fn lobed_loop(lobe: Lobe, span: (f64, f64), depth: f64, side: Side) -> Vec<Piece> {
    let p = Point2::new;
    let (a, b) = span;
    let left = match lobe {
        Lobe::Polyline => {
            let third = (b - a) / 3.0;
            Piece {
                degree: 1,
                interior: vec![a, a + third, a + 2.0 * third, b],
                points: vec![
                    p(0.2, 0.3),
                    p(0.2, 0.15),
                    p(0.2 - depth, 0.15),
                    p(0.2 - depth, -0.15),
                    p(0.2, -0.15),
                    p(0.2, -0.3),
                ],
            }
        }
        Lobe::Quadratic => Piece {
            degree: 2,
            interior: vec![a, a, b, b],
            points: vec![
                p(0.2, 0.3),
                p(0.2, 0.225),
                p(0.2, 0.15),
                p(0.2 - 2.0 * depth, 0.0),
                p(0.2, -0.15),
                p(0.2, -0.225),
                p(0.2, -0.3),
            ],
        },
    };
    let ring = vec![
        Piece::line(p(0.2, -0.3), p(0.8, -0.3)),
        Piece::line(p(0.8, -0.3), p(0.8, 0.3)),
        Piece::line(p(0.8, 0.3), p(0.2, 0.3)),
        left,
    ];
    match side {
        Side::Left => ring,
        Side::Right => ring.iter().rev().map(Piece::mirrored).collect(),
    }
}

/// The lobe's chart area.
fn lobe_area(lobe: Lobe, depth: f64) -> f64 {
    match lobe {
        Lobe::Polyline => 0.3 * depth,
        // The parabola u = 0.2 - d (1 - (v / 0.15)^2) over |v| < 0.15.
        Lobe::Quadratic => 0.2 * depth,
    }
}

/// The chart area of the left-lobed face inside [lo, hi] x [-0.1, 0.1].
fn common_area(lobe: Lobe, depth: f64, (lo, hi): (f64, f64)) -> f64 {
    let square = 0.2 * (hi.min(0.8) - lo.max(0.2)).max(0.0);
    let part = match lobe {
        Lobe::Polyline => 0.2 * (hi.min(0.2) - lo.max(0.2 - depth)).max(0.0),
        Lobe::Quadratic => {
            if lo <= 0.2 - depth && hi >= 0.2 {
                // d * integral of 1 - (v / 0.15)^2 over |v| < 0.1.
                depth * (0.2 - 2.0 * 0.001 / (3.0 * 0.0225))
            } else {
                // The parabola stands past lo all along |v| < 0.1.
                assert!(0.2 - lo <= depth * (1.0 - 0.1 * 0.1 / 0.0225) * (1.0 - 1e-9));
                0.2 * (hi.min(0.2) - lo).max(0.0)
            }
        }
    };
    square + part
}

fn face_on(
    model: &mut Model,
    surface: &SurfaceGeometry,
    ring: &[Piece],
    lift_splines: bool,
) -> Shape {
    let lift = |p: Point2| surface.point_at(p.x, p.y, T).unwrap();
    let id = model.geometry_mut().add_surface(surface.clone());
    let corners: Vec<Shape> = ring
        .iter()
        .map(|c| model.add_vertex(VertexData::new(lift(c.points[0]))))
        .collect();
    let mut edges = Vec::new();
    for (i, piece) in ring.iter().enumerate() {
        let pcurve = piece.pcurve();
        let curve: Curve = if lift_splines {
            let lifted: Vec<Point> = piece.points.iter().map(|w| lift(*w)).collect();
            BSplineCurve::new(piece.knots(), lifted, T).unwrap().into()
        } else {
            Curve::OnSurface(Box::new(CurveOnSurface::new(
                pcurve.clone(),
                surface.clone(),
            )))
        };
        let mut data = EdgeData::new();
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
        let ends = [corners[i].clone(), corners[(i + 1) % corners.len()].clone()];
        edges.push(model.add_edge(data, &ends).unwrap());
    }
    let wire = ogeom_algo::make_wire(model, &edges, T).unwrap().shape;
    ogeom_algo::make_face_on(model, id, &[wire], T)
        .unwrap()
        .shape
}

fn plane_facing(x: Direction) -> SurfaceGeometry {
    PlaneSurface::new(Plane::new(
        Frame::new(Point::ORIGIN, Direction::Z, x, T).unwrap(),
    ))
    .into()
}

fn volume(model: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(model, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

fn area(model: &Model, s: &Shape) -> f64 {
    ogeom_algo::surface_properties(model, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

fn drum() -> SurfaceGeometry {
    CylinderSurface::new(Cylinder::new(Frame::WORLD, 5.0, T).unwrap(), (-10.0, 10.0))
        .unwrap()
        .into()
}

/// A box over `x0..x1` by `y0..y1`, two high about `z = 0`.
fn block(model: &mut Model, (x0, x1): (f64, f64), (y0, y1): (f64, f64)) -> Shape {
    let corner = Frame::new(Point::new(x0, y0, -1.0), Direction::Z, Direction::X, T).unwrap();
    ogeom_algo::make_box(model, corner, (x1 - x0, y1 - y0, 2.0), T)
        .unwrap()
        .shape
}

/// A box covering the angles `angle..angle + pi / 2` about the z axis out
/// to radius 20, a fifth high about `z = 0`.
fn wedge(model: &mut Model, angle: f64) -> Shape {
    let x = Direction::new(Vector::new(angle.cos(), angle.sin(), 0.0), T).unwrap();
    let corner = Frame::new(Point::new(0.0, 0.0, -0.1), Direction::Z, x, T).unwrap();
    ogeom_algo::make_box(model, corner, (20.0, 20.0, 0.2), T)
        .unwrap()
        .shape
}

fn prism(model: &mut Model, face: &Shape) -> Shape {
    ogeom_algo::make_prism(model, face, Vector::new(0.0, 0.0, 2.0), T)
        .unwrap()
        .shape
}

fn boolean(model: &mut Model, op: &str, a: &Shape, b: &Shape) -> Shape {
    let made = match op {
        "common" => ogeom_bool::common(model, a, b, T),
        "cut" => ogeom_bool::cut(model, a, b, T),
        _ => ogeom_bool::fuse(model, a, b, T),
    };
    match made {
        Ok(made) => made.shape,
        Err(e) => panic!("{op}: {e}"),
    }
}

fn assert_near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.max(1.0),
        "{what}: {got} against {want}"
    );
}

/// A prism two high over the chart square [0.2, 0.8] x [-0.3, 0.3] with a
/// lobe out to u = -0.3 over |v| < 0.15, its left side one polyline edge
/// whose lobe spans a fiftieth of its parameter, and a box 0.35 by 0.2 by
/// 2 standing in the lobe from z = -1. They share 0.35 x 0.2 x 1, whether
/// the plane's u runs along +x or -x.
#[test]
fn a_box_in_a_prism_s_lobe_is_shared_whichever_way_the_plane_faces() {
    let ring = lobed_loop(Lobe::Polyline, (0.6, 0.62), 0.5, Side::Left);
    let (prism_volume, box_volume, shared) = (2.0 * (0.36 + 0.15), 0.35 * 0.2 * 2.0, 0.07);
    for (x, span) in [(Direction::X, (-0.25, 0.1)), (-Direction::X, (-0.1, 0.25))] {
        for (op, want) in [
            ("common", shared),
            ("cut", prism_volume - shared),
            ("fuse", prism_volume + box_volume - shared),
        ] {
            let mut model = Model::new();
            let face = face_on(&mut model, &plane_facing(x), &ring, true);
            let solid = prism(&mut model, &face);
            let tool = block(&mut model, span, (-0.1, 0.1));
            let made = boolean(&mut model, op, &solid, &tool);
            assert_near(volume(&model, &made), want, &format!("{op} facing {x:?}"));
        }
    }
}

/// A lobe 0.1 deep over a ten-thousandth of its edge's parameter, and a
/// box over u in [0, 1], |v| < 0.1, past the lobe's floor: the box's faces
/// cross the edge inside that ten-thousandth, between two of the even
/// samples a curve is first read at, on either side of the square and on
/// the prism over it.
#[test]
fn a_box_across_a_lobe_over_a_ten_thousandth_of_its_edge_cuts_it() {
    let (depth, span) = (0.1, (0.51, 0.5101));
    let face_area = 0.36 + lobe_area(Lobe::Polyline, depth);
    let shared = common_area(Lobe::Polyline, depth, (0.0, 1.0));
    for side in [Side::Left, Side::Right] {
        let ring = lobed_loop(Lobe::Polyline, span, depth, side);
        // Mirrored about u = 0.5, the box covers the right side's lobe alike.
        let reach = (0.0, 1.0);
        for (op, want) in [("common", shared), ("cut", face_area - shared)] {
            let mut model = Model::new();
            let face = face_on(&mut model, &plane_facing(Direction::X), &ring, true);
            let tool = block(&mut model, reach, (-0.1, 0.1));
            let made = boolean(&mut model, op, &face, &tool);
            assert_near(area(&model, &made), want, &format!("{op} {side:?}"));
        }
    }
    let ring = lobed_loop(Lobe::Polyline, span, depth, Side::Left);
    let mut model = Model::new();
    let face = face_on(&mut model, &plane_facing(Direction::X), &ring, true);
    let solid = prism(&mut model, &face);
    let tool = block(&mut model, (0.0, 1.0), (-0.1, 0.1));
    let made = boolean(&mut model, "common", &solid, &tool);
    assert_near(volume(&model, &made), shared, "prism common");
}

/// A box 4e-4 wide standing wholly inside a lobe a thousandth deep, which
/// spans a ten-thousandth of its edge's parameter: shallower than the
/// sixteen strand sags a curved trim's strands are held to, and narrower
/// than the even samples a corner-kinked trim is read at.
#[test]
fn a_box_inside_a_lobe_shallower_than_the_strands_band_is_kept() {
    let (depth, span, reach) = (1e-3, (0.51, 0.5101), (0.1995, 0.1999));
    for lobe in [Lobe::Polyline, Lobe::Quadratic] {
        let face_area = 0.36 + lobe_area(lobe, depth);
        let shared = common_area(lobe, depth, reach);
        for (op, want) in [("common", shared), ("cut", face_area - shared)] {
            let mut model = Model::new();
            let ring = lobed_loop(lobe, span, depth, Side::Left);
            let face = face_on(&mut model, &plane_facing(Direction::X), &ring, true);
            let tool = block(&mut model, reach, (-0.1, 0.1));
            let made = boolean(&mut model, op, &face, &tool);
            assert_near(area(&model, &made), want, &format!("{op} {lobe:?}"));
        }
    }
}

/// A curved lobe 1e-5 deep and a box face standing halfway down it: the
/// box's section runs within the weld distance of the lobe's rim all its
/// length, where the outline drawn for the trim stands a thousandth off.
#[test]
fn a_section_halfway_down_a_lobe_within_the_weld_distance_keeps_its_side() {
    let (depth, span) = (1e-5, (0.51, 0.5101));
    let reach = (0.2 - depth / 2.0, 1.0);
    let face_area = 0.36 + lobe_area(Lobe::Quadratic, depth);
    let shared = common_area(Lobe::Quadratic, depth, reach);
    for (op, want) in [("common", shared), ("cut", face_area - shared)] {
        let mut model = Model::new();
        let ring = lobed_loop(Lobe::Quadratic, span, depth, Side::Left);
        let face = face_on(&mut model, &plane_facing(Direction::X), &ring, true);
        let tool = block(&mut model, reach, (-0.1, 0.1));
        let made = boolean(&mut model, op, &face, &tool);
        assert_near(area(&model, &made), want, op);
    }
}

/// A drum's face of radius 5 whose curved lobe is a thousandth of a
/// radian deep, cut by a wedge from halfway down it: the wedge's ruling
/// on the drum stands farther off the trim's outline than four strand
/// sags, and nearer than the sixteen the outline is held to: a side read
/// off the outline there is the chords' side, not the trim's.
#[test]
fn a_wedge_halfway_down_a_drum_s_shallow_lobe_cuts_it() {
    let (depth, span) = (1e-3, (0.51, 0.5101));
    let reach = (0.2 - depth / 2.0, 1.0);
    let face_area = 5.0 * (0.36 + lobe_area(Lobe::Quadratic, depth));
    let shared = 5.0 * common_area(Lobe::Quadratic, depth, reach);
    for (op, want) in [("common", shared), ("cut", face_area - shared)] {
        let mut model = Model::new();
        let ring = lobed_loop(Lobe::Quadratic, span, depth, Side::Left);
        let face = face_on(&mut model, &drum(), &ring, false);
        let tool = wedge(&mut model, reach.0);
        let made = boolean(&mut model, op, &face, &tool);
        assert_near(area(&model, &made), want, op);
    }
}

/// A prism over a polyline lobe, and points inside it whose first ray
/// runs exactly through the ruling over one of the lobe's reflex corners:
/// material lies on both sides of that crease, and the ray passes from
/// the lobe into the square without leaving the solid.
#[test]
fn a_ray_through_the_ruling_of_a_lobe_s_corner_does_not_leave_the_prism() {
    for (depth, at) in [
        (0.1, Point::new(0.15, 0.1, 1.3)),
        (0.5, Point::new(0.05, 0.0, 1.0)),
        (0.5, Point::new(0.05, 0.0, 0.5)),
    ] {
        let mut model = Model::new();
        let ring = lobed_loop(Lobe::Polyline, (0.6, 0.62), depth, Side::Left);
        let face = face_on(&mut model, &plane_facing(Direction::X), &ring, true);
        let solid = prism(&mut model, &face);
        let got = ogeom_algo::classify_in_solid_exact(&model, &solid, at, T).unwrap();
        assert_eq!(got, ogeom_algo::Containment::In, "depth {depth} at {at:?}");
    }
}
