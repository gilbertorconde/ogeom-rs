//! Booleans between a solid and the same solid with many holes through a
//! face the two share: the plugs, the solid, and the holed one, each of
//! its closed-form volume and counts, and a boolean whose weld between
//! strand ends asks pairs in proportion to the rings, not to their square.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;
use ogeom::algo::{
    check, make_box, make_compound, make_cylinder, make_face, make_polygon, make_prism,
    volume_properties,
};
use ogeom::boolean::{common, cut, fuse};
use ogeom::core::Tolerances;
use ogeom::geom::PlaneSurface;
use ogeom::math::{Direction, Frame, Plane, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The holes' radius, and the hexagons' circumradius.
const HOLE: f64 = 1.5;
const HEX: f64 = 2.0;

/// The plate's thickness, and how deep a hole runs into the drum.
const THICK: f64 = 5.0;
const DEPTH: f64 = 5.0;

/// The drum's radius.
const DRUM: f64 = 20.0;

#[derive(Clone, Copy, Debug)]
enum Rings {
    Round,
    Hexagonal,
    /// Round holes into a drum's side, `nx` about its axis by `ny` along it.
    Drum,
}

fn upright(at: Point) -> Frame {
    Frame::new(at, Direction::Z, Direction::X, T).unwrap()
}

fn hexagonal_prism(model: &mut Model, at: Point, height: f64) -> Shape {
    let corners: Vec<Point> = (0..6)
        .map(|k| {
            let a = PI / 3.0 * f64::from(k) + 0.1;
            Point::new(at.x + HEX * a.cos(), at.y + HEX * a.sin(), at.z)
        })
        .collect();
    let wire = make_polygon(model, &corners, true, T).unwrap().shape;
    let plane = PlaneSurface::new(Plane::new(upright(at))).into();
    let face = make_face(model, plane, &[wire], T).unwrap().shape;
    make_prism(model, &face, Vector::new(0.0, 0.0, height), T)
        .unwrap()
        .shape
}

/// The whole solid, and the same solid holed by `nx` by `ny` rings.
fn solid_and_holed(model: &mut Model, rings: Rings, nx: u32, ny: u32) -> (Shape, Shape) {
    let whole = |model: &mut Model| match rings {
        Rings::Drum => {
            make_cylinder(model, upright(Point::ORIGIN), DRUM, 10.0 * f64::from(ny), T)
                .unwrap()
                .shape
        }
        _ => {
            let size = (10.0 * f64::from(nx), 10.0 * f64::from(ny), THICK);
            make_box(model, upright(Point::ORIGIN), size, T)
                .unwrap()
                .shape
        }
    };
    let mut tools = Vec::new();
    for i in 0..nx {
        for j in 0..ny {
            let (x, y) = (f64::from(i), f64::from(j));
            tools.push(match rings {
                Rings::Round => {
                    let at = Point::new(5.0 + 10.0 * x, 5.0 + 10.0 * y, -1.0);
                    make_cylinder(model, upright(at), HOLE, THICK + 2.0, T)
                        .unwrap()
                        .shape
                }
                Rings::Hexagonal => {
                    hexagonal_prism(model, Point::new(5.0 + 10.0 * x, 5.0 + 10.0 * y, -1.0), 7.0)
                }
                // Each from a millimetre outside the drum, pointing in,
                // half a step off the drum's seam.
                Rings::Drum => {
                    let a = 2.0 * PI * (x + 0.5) / f64::from(nx);
                    let out = DRUM + 1.0;
                    let at = Point::new(out * a.cos(), out * a.sin(), 5.0 + 10.0 * y);
                    let inward = Direction::from_coords(-a.cos(), -a.sin(), 0.0, T).unwrap();
                    let frame = Frame::new(at, inward, Direction::Z, T).unwrap();
                    make_cylinder(model, frame, HOLE, DEPTH + 1.0, T)
                        .unwrap()
                        .shape
                }
            });
        }
    }
    let solid = whole(model);
    let tools = make_compound(model, &tools).unwrap().shape;
    let holed = cut(model, &solid, &tools, T).unwrap().shape;
    (whole(model), holed)
}

/// One plug's volume: a round or hexagonal prism through the plate, or
/// a round hole's core from the drum's side to the hole's flat end. On
/// the drum, across the hole at `x = HOLE sin θ` from its axis the side
/// stands `√(DRUM² − x²)` out, so the core's volume is
/// `∫ 2 HOLE² cos²θ (√(DRUM² − HOLE² sin²θ) − DRUM + DEPTH) dθ` over a
/// half turn, summed by Simpson's rule, whose error on a smooth integrand
/// of so many steps is below rounding.
fn plug(rings: Rings) -> f64 {
    match rings {
        Rings::Round => PI * HOLE * HOLE * THICK,
        Rings::Hexagonal => 1.5 * 3.0_f64.sqrt() * HEX * HEX * THICK,
        Rings::Drum => {
            let f = |t: f64| {
                2.0 * HOLE
                    * HOLE
                    * t.cos().powi(2)
                    * ((DRUM * DRUM - (HOLE * t.sin()).powi(2)).sqrt() - DRUM + DEPTH)
            };
            let steps = 4000_u32;
            let h = PI / f64::from(steps);
            let inner: f64 = (1..steps)
                .map(|k| f(-PI / 2.0 + h * f64::from(k)) * if k % 2 == 1 { 4.0 } else { 2.0 })
                .sum();
            (f(-PI / 2.0) + f(PI / 2.0) + inner) * h / 3.0
        }
    }
}

/// What a result holds: solids, faces, edges and vertices.
fn counts(model: &Model, shape: &Shape) -> [usize; 4] {
    [
        ShapeType::Solid,
        ShapeType::Face,
        ShapeType::Edge,
        ShapeType::Vertex,
    ]
    .map(|kind| explore_unique(model, shape, kind).unwrap().len())
}

/// Every boolean between the solid and the holed one, either first, is
/// valid and of the closed-form volume and counts. The plugs (the solid
/// less the holed one) are one solid per ring; the holed one less the
/// solid is nothing; the union is the solid, its shared faces split along
/// the rings; the intersection is the holed solid. A round hole's rims
/// are two arcs each, and its wall has a seam.
fn closed_forms(rings: Rings, sizes: &[(u32, u32)]) {
    for &(nx, ny) in sizes {
        let mut model = Model::new();
        let (solid, holed) = solid_and_holed(&mut model, rings, nx, ny);
        let n = (nx * ny) as usize;
        let whole = match rings {
            Rings::Drum => PI * DRUM * DRUM * 10.0 * f64::from(ny),
            _ => 100.0 * f64::from(nx * ny) * THICK,
        };
        let plugs = plug(rings) * f64::from(nx * ny);
        // The faces, edges and vertices every result but the plugs
        // keeps of the solid's, and per ring: a plug's, and what the
        // union and the holed solid add.
        let (own, plug_counts, union_adds, holed_adds) = match rings {
            Rings::Round => ([6, 12, 8], [3, 5, 4], [2, 4, 4], [1, 5, 4]),
            Rings::Hexagonal => ([6, 12, 8], [8, 18, 12], [2, 12, 12], [6, 18, 12]),
            Rings::Drum => ([3, 5, 4], [3, 5, 4], [1, 2, 2], [2, 5, 4]),
        };
        let with = |adds: [usize; 3]| {
            [
                1,
                own[0] + adds[0] * n,
                own[1] + adds[1] * n,
                own[2] + adds[2] * n,
            ]
        };
        for swap in [false, true] {
            let (a, b) = if swap {
                (&holed, &solid)
            } else {
                (&solid, &holed)
            };
            for (op, volume, count) in [
                ("fuse", whole, with(union_adds)),
                ("common", whole - plugs, with(holed_adds)),
                (
                    "cut",
                    if swap { 0.0 } else { plugs },
                    if swap {
                        [0; 4]
                    } else {
                        [
                            n,
                            plug_counts[0] * n,
                            plug_counts[1] * n,
                            plug_counts[2] * n,
                        ]
                    },
                ),
            ] {
                let mut m = model.clone();
                let built = match op {
                    "fuse" => fuse(&mut m, a, b, T),
                    "common" => common(&mut m, a, b, T),
                    _ => cut(&mut m, a, b, T),
                }
                .unwrap_or_else(|e| panic!("{rings:?} {nx}x{ny} {op} {swap}: {e}"));
                let case = format!("{rings:?} {nx}x{ny} {op}, holed first {swap}");
                assert!(
                    check(&m, &built.shape, T).unwrap().is_valid(),
                    "{case}: invalid"
                );
                assert_eq!(counts(&m, &built.shape), count, "{case}");
                let got =
                    volume_properties(&m, &built.shape, Deflection::with_chord(1e-3).unwrap(), T)
                        .unwrap()
                        .mass;
                assert!(
                    (got - volume).abs() <= 1e-9 * whole,
                    "{case}: {got:.12e} where {volume:.12e}"
                );
            }
        }
    }
}

#[test]
fn round_holes_through_a_plate_have_their_closed_forms() {
    closed_forms(Rings::Round, &[(1, 1), (2, 3), (5, 4)]);
}

#[test]
fn hexagonal_holes_through_a_plate_have_their_closed_forms() {
    closed_forms(Rings::Hexagonal, &[(1, 1), (2, 3), (5, 4)]);
}

#[test]
fn round_holes_into_a_drum_have_their_closed_forms() {
    closed_forms(Rings::Drum, &[(1, 1), (6, 2), (8, 3)]);
}

/// Four times the rings ask the weld between strand ends about some four
/// times the pairs of ends, and read some four times the vertices for
/// them, not sixteen or sixty-four: each end meets only the ends and
/// vertices within its reach.
#[test]
fn the_weld_between_ring_ends_grows_with_the_rings() {
    for rings in [Rings::Round, Rings::Hexagonal] {
        let work = |side: u32| {
            let mut model = Model::new();
            let (solid, holed) = solid_and_holed(&mut model, rings, side, side);
            let (built, work) = ogeom_bool::work::counted(|| cut(&mut model, &solid, &holed, T));
            let plugs = explore_unique(&model, &built.unwrap().shape, ShapeType::Solid).unwrap();
            assert_eq!(plugs.len(), (side * side) as usize, "{rings:?}");
            work
        };
        let (few, many) = (work(4), work(8));
        assert!(
            many.weld_pairs <= 6 * few.weld_pairs,
            "{rings:?}: {} pairs at 16 rings, {} at 64",
            few.weld_pairs,
            many.weld_pairs
        );
        assert!(
            many.weld_vertex_reads <= 6 * few.weld_vertex_reads,
            "{rings:?}: {} vertex reads at 16 rings, {} at 64",
            few.weld_vertex_reads,
            many.weld_vertex_reads
        );
    }
}
