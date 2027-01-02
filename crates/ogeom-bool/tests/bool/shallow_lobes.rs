#![allow(clippy::unwrap_used)]

use ogeom_core::Tolerances;
use ogeom_geom::{
    BSpline2d, BSplineCurve, Curve, CurveOnSurface, CylinderSurface, PlanarCurve, PlaneSurface,
    Surface as _, SurfaceGeometry,
};
use ogeom_math::{Cylinder, Direction, Frame, KnotVector, Plane, Point, Point2, Vector};
use ogeom_topo::{EdgeData, EdgeRepr, Location, Model, Shape, ShapeType, VertexData};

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

/// Where a thin-strip case is placed: in the world, turned about a skew
/// axis, and turned and moved out to 1e5 and to 1e6.
fn strip_places() -> Vec<(&'static str, Frame)> {
    let n = |x: f64, y: f64, z: f64| Direction::from_coords(x, y, z, T).unwrap();
    let turned = |o: Point| Frame::new(o, n(1.0, 2.0, 3.0), n(2.0, -1.0, 0.0), T).unwrap();
    vec![
        ("world", Frame::WORLD),
        ("turned", turned(Point::ORIGIN)),
        (
            "turned and moved to 1e5",
            turned(Point::new(1e5, -2e5, 1e5)),
        ),
        (
            "turned and moved to 1e6",
            turned(Point::new(1e6, 2e5, -1e6)),
        ),
    ]
}

/// The plane through `frame`'s origin moved `z` along its normal, its chart
/// the frame's x and y.
fn plane_in(frame: &Frame, z: f64) -> SurfaceGeometry {
    let at = frame.to_world(Point::new(0.0, 0.0, z));
    PlaneSurface::new(Plane::new(Frame::new(at, frame.z(), frame.x(), T).unwrap())).into()
}

/// A box in `frame` from `corner` of `size`, both in the frame's lengths.
fn block_in(
    model: &mut Model,
    frame: &Frame,
    corner: (f64, f64, f64),
    size: (f64, f64, f64),
) -> Shape {
    let at = frame.to_world(Point::new(corner.0, corner.1, corner.2));
    let at = Frame::new(at, frame.z(), frame.x(), T).unwrap();
    ogeom_algo::make_box(model, at, size, T).unwrap().shape
}

/// Each vertex of `shape` in `frame`'s coordinates, with its tolerance.
fn vertices_in(model: &Model, shape: &Shape, frame: &Frame) -> Vec<(Point, f64)> {
    ogeom_topo::explore_unique(model, shape, ShapeType::Vertex)
        .unwrap()
        .iter()
        .map(|v| {
            let node = model.node(v).unwrap();
            let data = node.data().as_vertex().unwrap();
            (frame.to_local(data.point), data.tolerance.get())
        })
        .collect()
}

/// The counts of vertices, edges and faces of `shape`.
fn counts(model: &Model, shape: &Shape) -> [usize; 3] {
    [ShapeType::Vertex, ShapeType::Edge, ShapeType::Face].map(|kind| {
        ogeom_topo::explore_unique(model, shape, kind)
            .unwrap()
            .len()
    })
}

/// Whether every vertex stands within `within` of one of `at`, and every
/// one of `at` has a vertex there, each vertex stating no more than twice
/// the sum of what the two operands' faces state.
fn on_the_corners(found: &[(Point, f64)], at: &[Point], within: f64) -> Result<(), String> {
    for (p, t) in found {
        if !at.iter().any(|q| q.distance(*p) <= within) {
            return Err(format!("a vertex at {p:?} stands on no corner"));
        }
        if *t > 4.0 * T.confusion() * (1.0 + 1e-9) {
            return Err(format!("the vertex at {p:?} states {t:e}"));
        }
    }
    match at
        .iter()
        .find(|q| !found.iter().any(|(p, _)| q.distance(*p) <= within))
    {
        Some(q) => Err(format!("no vertex at the corner {q:?}")),
        None => Ok(()),
    }
}

/// A box 4e-6 wide across a sheet: standing 1e-6 or 2e-6 inside the floor
/// of a lobe 1e-5 deep of the sheet's trim, or in the middle of the
/// square, at sizes 1 and 1e-2. The box's faces are 4e-6 apart, twenty
/// times what the two faces state together, and 1e-6 from the lobe's
/// floor where it stands in the lobe: the common is the box's section, a
/// rectangle 4e-6 by a fifth of the size, with a vertex at each corner,
/// and the cut is the sheet with that rectangle out of it, its four
/// corners and the lobed square's.
#[test]
fn a_box_a_few_microns_wide_across_a_sheet_keeps_its_strip_beside_a_lobe_s_floor() {
    let (depth, width) = (1e-5, 4e-6);
    let mut failed = Vec::new();
    for (name, frame) in strip_places() {
        for s in [1.0, 1e-2] {
            for from in [0.2 * s - depth + 1e-6, 0.2 * s - depth + 2e-6, 0.5 * s] {
                for op in ["common", "cut"] {
                    let case = format!("{name}, size {s}, box from {from}: {op}");
                    let mut model = Model::new();
                    let ring: Vec<Piece> =
                        lobed_loop(Lobe::Polyline, (0.51, 0.5101), depth / s, Side::Left)
                            .iter()
                            .map(|piece| Piece {
                                degree: piece.degree,
                                interior: piece.interior.clone(),
                                points: piece
                                    .points
                                    .iter()
                                    .map(|p| Point2::new(p.x * s, p.y * s))
                                    .collect(),
                            })
                            .collect();
                    let sheet = face_on(&mut model, &plane_in(&frame, 0.0), &ring, true);
                    let tool = block_in(
                        &mut model,
                        &frame,
                        (from, -0.1 * s, -s),
                        (width, 0.2 * s, 2.0 * s),
                    );
                    let made = match op {
                        "common" => ogeom_bool::common(&mut model, &sheet, &tool, T),
                        _ => ogeom_bool::cut(&mut model, &sheet, &tool, T),
                    };
                    let made = match made {
                        Ok(made) => made.shape,
                        Err(e) => {
                            failed.push(format!("{case}: refused: {e}"));
                            continue;
                        }
                    };
                    let shared = width * 0.2 * s;
                    let whole = 0.36 * s * s + 0.3 * s * depth;
                    let strip: Vec<Point> = [
                        (from, -0.1 * s),
                        (from + width, -0.1 * s),
                        (from + width, 0.1 * s),
                        (from, 0.1 * s),
                    ]
                    .map(|(x, y)| Point::new(x, y, 0.0))
                    .to_vec();
                    let (want, at, count) = if op == "common" {
                        (shared, strip, [4, 4, 1])
                    } else {
                        let mut at = strip;
                        at.extend(
                            [(0.2, -0.3), (0.8, -0.3), (0.8, 0.3), (0.2, 0.3)]
                                .map(|(x, y)| Point::new(x * s, y * s, 0.0)),
                        );
                        (whole - shared, at, [8, 8, 1])
                    };
                    // Each vertex within its tolerance, over the boundary's
                    // length, moves the area by no more than that.
                    let boundary = if op == "common" {
                        0.4 * s + 2.0 * width
                    } else {
                        2.8 * s + 2.0 * width
                    };
                    let got = area(&model, &made);
                    if (got - want).abs() > 2.0 * T.confusion() * boundary {
                        failed.push(format!(
                            "{case}: an area of {got:e}, where {want:e} is exact"
                        ));
                    }
                    if counts(&model, &made) != count {
                        failed.push(format!(
                            "{case}: {:?} vertices, edges and faces, where {count:?}",
                            counts(&model, &made)
                        ));
                    }
                    if let Err(e) = on_the_corners(
                        &vertices_in(&model, &made, &frame),
                        &at,
                        2.0 * T.confusion(),
                    ) {
                        failed.push(format!("{case}: {e}"));
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The prism `2 s` tall over the square [0.2, 0.8] x [-0.3, 0.3] times
/// `s` in `frame`, from `z = -s`: its edges degree-one B-splines with
/// B-spline pcurves, its sides their extrusions.
fn spline_edged_prism(model: &mut Model, frame: &Frame, s: f64) -> Shape {
    let p = |x: f64, y: f64| Point2::new(x * s, y * s);
    let ring = [
        Piece::line(p(0.2, -0.3), p(0.8, -0.3)),
        Piece::line(p(0.8, -0.3), p(0.8, 0.3)),
        Piece::line(p(0.8, 0.3), p(0.2, 0.3)),
        Piece::line(p(0.2, 0.3), p(0.2, -0.3)),
    ];
    let face = face_on(model, &plane_in(frame, -s), &ring, true);
    ogeom_algo::make_prism(model, &face, frame.z().vector() * (2.0 * s), T)
        .unwrap()
        .shape
}

/// A box 4e-6 thick standing 1e-6 off the side x = 0.2 s of the
/// spline-edged prism, its top and bottom in the prism's, at size 1e-2:
/// in a frame facing down and turned 0.3 rad about it, a hundred thousand
/// out and moved by a few nanometres, and at each of [`strip_places`]. The two
/// share nothing and stand ten confusions apart: the fuse is the two
/// solids, and each solid less the other is itself. The prism's cap edges
/// on that side are split at the feet of the box's corners beside them,
/// in the fuse and in the prism less the box, as in the world frame. Each
/// vertex stands at a corner of either solid or at one of those feet.
#[test]
fn a_box_a_micron_off_a_spline_edged_prism_stays_apart_far_from_the_origin() {
    let (s, gap, width) = (1e-2, 1e-6, 4e-6);
    let n = |x: f64, y: f64, z: f64| Direction::from_coords(x, y, z, T).unwrap();
    let down = |o: Point| {
        Frame::new(
            o,
            n(0.0, 0.0, -1.0),
            n(0.3_f64.cos(), 0.3_f64.sin(), 0.0),
            T,
        )
        .unwrap()
    };
    let mut places: Vec<(String, Frame)> = [0.0, 1.0, 2.0, 4.3]
        .iter()
        .map(|k| {
            let at = Point::new(1e5 + k * 3e-9, 1e5 - k * 2e-9, -1e5 + k * 1e-9);
            (format!("facing down at {at:?}"), down(at))
        })
        .collect();
    places.extend(
        strip_places()
            .into_iter()
            .map(|(name, frame)| (name.to_string(), frame)),
    );
    let x1 = 0.2 * s - gap;
    let prism_corners: Vec<Point> = [(0.2, -0.3), (0.8, -0.3), (0.8, 0.3), (0.2, 0.3)]
        .iter()
        .flat_map(|&(x, y)| [-s, s].map(|z| Point::new(x * s, y * s, z)))
        .collect();
    let box_corners: Vec<Point> = [x1 - width, x1]
        .iter()
        .flat_map(|&x| [-0.1 * s, 0.1 * s].map(|y| (x, y)))
        .flat_map(|(x, y)| [-s, s].map(|z| Point::new(x, y, z)))
        .collect();
    let feet: Vec<Point> = [-0.1 * s, 0.1 * s]
        .iter()
        .flat_map(|&y| [-s, s].map(|z| Point::new(0.2 * s, y, z)))
        .collect();
    let (prism_volume, box_volume) = (0.72 * s * s * s, width * 0.4 * s * s);
    let mut failed = Vec::new();
    for (name, frame) in &places {
        for (op, box_first) in [
            ("fuse", false),
            ("fuse", true),
            ("cut", false),
            ("cut", true),
        ] {
            let case = format!("{name}: {op}, box first {box_first}");
            let mut model = Model::new();
            let prism = spline_edged_prism(&mut model, frame, s);
            let tool = block_in(
                &mut model,
                frame,
                (x1 - width, -0.1 * s, -s),
                (width, 0.2 * s, 2.0 * s),
            );
            let (a, b) = if box_first {
                (&tool, &prism)
            } else {
                (&prism, &tool)
            };
            let made = match op {
                "fuse" => ogeom_bool::fuse(&mut model, a, b, T),
                _ => ogeom_bool::cut(&mut model, a, b, T),
            };
            let made = match made {
                Ok(made) => made.shape,
                Err(e) => {
                    failed.push(format!("{case}: refused: {e}"));
                    continue;
                }
            };
            let diagnosis = ogeom_algo::check(&model, &made, T).unwrap();
            if !diagnosis.is_valid() {
                failed.push(format!("{case}: {diagnosis}"));
                continue;
            }
            let (count, at): ([usize; 3], Vec<Point>) = match (op, box_first) {
                ("fuse", _) => (
                    [20, 28, 12],
                    [&prism_corners[..], &box_corners, &feet].concat(),
                ),
                (_, false) => ([12, 16, 6], [&prism_corners[..], &feet].concat()),
                _ => ([8, 12, 6], box_corners.clone()),
            };
            if counts(&model, &made) != count {
                failed.push(format!(
                    "{case}: {:?} vertices, edges and faces, where {count:?}",
                    counts(&model, &made)
                ));
            }
            if let Err(e) =
                on_the_corners(&vertices_in(&model, &made, frame), &at, 2.0 * T.confusion())
            {
                failed.push(format!("{case}: {e}"));
            }
            // The volume, read back in the frame: the layer welded would
            // add 4e-11, the box lost take 1.6e-10 from the fuse.
            if op == "fuse" {
                let back = ogeom_algo::transformed(
                    &mut model,
                    &made,
                    ogeom_math::Transform::to_frame(frame),
                )
                .unwrap()
                .shape;
                let got = volume(&model, &back);
                let want = prism_volume + box_volume;
                if (got - want).abs() > 1e-11 {
                    failed.push(format!(
                        "{case}: a volume of {got:e}, where {want:e} is exact"
                    ));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}
