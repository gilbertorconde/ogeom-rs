//! Booleans whose operands hold two features forty nanometres apart, with
//! loose faces elsewhere: the top faces state a tolerance of twenty
//! nanometres, as an imported part's do, and lie in one plane, so their
//! edges are contacts, and a contact lets the rebuild weld points within
//! three times its tolerance. Each case runs in the world, turned thirty
//! degrees about the upright, in a frame whose upright is the diagonal, and
//! moved by (1000, -2000, 500), with either operand first, each operation
//! in a model of its own. The results must be valid, of the closed-form
//! volume, whether the rebuild kept the features apart or closed them up.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{
    check, face_normal, make_box, make_cylinder, make_prism, make_prism_tapered,
    surface_properties, volume_properties,
};
use ogeom::core::{Tolerance, Tolerances};
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// How far apart the two features stand.
const GAP: f64 = 4e-5;
/// The top faces' stated tolerance.
const LOOSE: f64 = 2e-5;
/// The most closing up features `GAP` across may take from a result's
/// volume or add to it: four slivers `GAP` by `GAP` up a wall ten high.
const CLOSED_UP: f64 = 4.0 * GAP * GAP * 10.0;

/// The four frames each case runs in.
fn frames() -> [(&'static str, Frame); 4] {
    let n = |x: f64, y: f64, z: f64| Direction::from_coords(x, y, z, T).unwrap();
    let at = Point::new(0.0, 0.0, 0.0);
    [
        ("world", Frame::WORLD),
        (
            "turned",
            Frame::new(at, Direction::Z, n(3.0_f64.sqrt(), 1.0, 0.0), T).unwrap(),
        ),
        (
            "diagonal",
            Frame::new(at, n(1.0, 1.0, 1.0), n(1.0, -1.0, 0.0), T).unwrap(),
        ),
        (
            "moved",
            Frame::new(Point::new(1e3, -2e3, 5e2), Direction::Z, Direction::X, T).unwrap(),
        ),
    ]
}

/// The faces of `solid` on the plane at `height` in `frame`, facing up or
/// down along its upright.
fn faces_at(model: &Model, solid: &Shape, frame: &Frame, height: f64, up: bool) -> Vec<Shape> {
    let z: Vector = frame.z().into();
    explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let (at, n) = face_normal(model, f, T).unwrap();
            let along = n.dot(z) / n.magnitude();
            (frame.to_local(at).z - height).abs() < 1e-9
                && along.abs() > 0.999_999
                && (along > 0.0) == up
        })
        .collect()
}

/// `solid`'s top face at height 10 in `frame`, widened to [`LOOSE`].
fn loose_top(model: &mut Model, solid: &Shape, frame: &Frame) -> Shape {
    let [top] = faces_at(model, solid, frame, 10.0, true)
        .try_into()
        .unwrap();
    model
        .widen(&top, Tolerance::new_in(LOOSE, T).unwrap())
        .unwrap();
    top
}

fn operation(name: &str, model: &mut Model, a: &Shape, b: &Shape) -> Result<Shape, String> {
    match name {
        "fuse" => ogeom::boolean::fuse(model, a, b, T),
        "common" => ogeom::boolean::common(model, a, b, T),
        _ => ogeom::boolean::cut(model, a, b, T),
    }
    .map(|built| built.shape)
    .map_err(|e| e.to_string())
}

/// The volume of `name` on operands of volumes `a` and `b` sharing
/// `common`, the second operand first where `swap` says so.
fn expected(name: &str, swap: bool, a: f64, b: f64, common: f64) -> f64 {
    match name {
        "fuse" => a + b - common,
        "common" => common,
        _ if swap => b - common,
        _ => a - common,
    }
}

/// Whether `shape` is valid and of the volume `expected`, to within what
/// closing up the features may change.
fn valid_of_volume(model: &Model, shape: &Shape, expected: f64) -> Result<(), String> {
    let diagnosis = check(model, shape, T).unwrap();
    if !diagnosis.is_valid() {
        return Err(diagnosis.to_string());
    }
    let fine = Deflection::with_chord(1e-3).unwrap();
    let volume = volume_properties(model, shape, fine, T).unwrap().mass;
    if (volume - expected).abs() > CLOSED_UP {
        return Err(format!(
            "a volume of {volume:.9}, where {expected:.9} is exact"
        ));
    }
    Ok(())
}

/// Each operation in each frame with either operand first, on the operands
/// `make` builds in a model of its own, each result passing `look`: what
/// fails, case by case.
fn every_way(
    make: impl Fn(&mut Model, &Frame) -> (Shape, Shape),
    look: impl Fn(&str, bool, &Frame, &Model, Result<Shape, String>) -> Result<(), String>,
) -> Vec<String> {
    let mut failed = Vec::new();
    for (frame_name, frame) in frames() {
        for swap in [false, true] {
            for name in ["fuse", "common", "cut"] {
                let mut model = Model::new();
                let (a, b) = make(&mut model, &frame);
                let (a, b) = if swap { (b, a) } else { (a, b) };
                let made = operation(name, &mut model, &a, &b);
                if let Err(e) = look(name, swap, &frame, &model, made) {
                    failed.push(format!("{frame_name}, swapped {swap}: {name}: {e}"));
                }
            }
        }
    }
    failed
}

/// A block ten on a side drafted in by `GAP` in three, its top loose, and
/// the pad its top makes pushed three down into it: the pad's floor stands
/// out of the walls by `GAP` on every side. The fuse's floor is the square
/// less the walls' section, the square inset by `GAP`: one face, its
/// outline and its hole sharing no vertex, of the area of the square less
/// the inset one. Its corners stand `GAP` times the square root of two
/// apart, within the contacts' weld, and a fuse that welds them all closes
/// the ring up and has no floor: either is the fuse, but a floor whose
/// hole is welded onto its outline at some corners and not at others is a
/// face pinched shut, and one welded at all of them encloses nothing.
///
/// The pad less the block is a skin as thin as `GAP` round the pad's
/// walls. In the turned and moved frames the rebuild welds it shut and the
/// cut is refused, as leaving nothing or as welding shut what it kept.
#[test]
fn a_pad_into_a_drafted_block_with_a_loose_top_in_every_frame() {
    let make = |model: &mut Model, frame: &Frame| {
        let block = make_box(model, *frame, (10.0, 10.0, 10.0), T)
            .unwrap()
            .shape;
        let [top] = faces_at(model, &block, frame, 10.0, true)
            .try_into()
            .unwrap();
        let lean = (GAP / 3.0).atan();
        let down = frame.vector_to_world(Vector::new(0.0, 0.0, -10.0));
        let drafted = make_prism_tapered(model, &top, down, -lean, T)
            .unwrap()
            .shape;
        let lid = loose_top(model, &drafted, frame);
        let pad = make_prism(
            model,
            &lid,
            frame.vector_to_world(Vector::new(0.0, 0.0, -3.0)),
            T,
        )
        .unwrap()
        .shape;
        (drafted, pad)
    };
    // The side at height z is 10 - k (10 - z), the block the integral of
    // its square from the bottom, the common part from the floor at 7.
    let k = 2.0 * GAP / 3.0;
    let below = |w: f64| 100.0 * w - 10.0 * k * w * w + k * k * w * w * w / 3.0;
    let (drafted, pad, common) = (below(10.0), 300.0, below(3.0));
    let side = 10.0 - 2.0 * GAP;
    let ring = 100.0 - side * side;
    let failed = every_way(make, |name, swap, frame, model, made| {
        let made = match made {
            Err(e)
                if swap
                    && name == "cut"
                    && (e.contains("the cut left nothing")
                        || e.contains("welded shut every piece")) =>
            {
                return Ok(());
            }
            made => made?,
        };
        valid_of_volume(model, &made, expected(name, swap, drafted, pad, common))?;
        if name != "fuse" {
            return Ok(());
        }
        let floors = faces_at(model, &made, frame, 7.0, false);
        let [floor] = floors.as_slice() else {
            return if floors.is_empty() {
                Ok(())
            } else {
                Err(format!("{} floor faces, where one is", floors.len()))
            };
        };
        let wires = model.children_of(floor).unwrap();
        let [outline, hole] = wires.as_slice() else {
            return Err(format!("a floor of {} wires, where two are", wires.len()));
        };
        let corners = |wire: &Shape| -> Vec<_> {
            explore_unique(model, wire, ShapeType::Vertex)
                .unwrap()
                .iter()
                .map(Shape::node)
                .collect()
        };
        let outer = corners(outline);
        if corners(hole).iter().any(|v| outer.contains(v)) {
            return Err("the floor's outline and its hole share a vertex".into());
        }
        let area = surface_properties(model, floor, Deflection::default(), T)
            .unwrap()
            .mass;
        // Far below the GAP squared a corner welded shut would take.
        if (area - ring).abs() > 1e-10 {
            return Err(format!("the floor's area {area:.9e}, where {ring:.9e} is"));
        }
        Ok(())
    });
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The area of the disc of radius `r` about (`c`, `c`) inside the box from
/// (`x0`, `y0`) to (`x1`, `y1`): the chord clipped to the box, integrated in
/// closed form between the abscissas where the circle crosses its sides.
fn box_in_disc(c: f64, r: f64, (x0, y0): (f64, f64), (x1, y1): (f64, f64)) -> f64 {
    let half = |x: f64| (r * r - (x - c) * (x - c)).max(0.0).sqrt();
    // The integral of `half`.
    let swept = |x: f64| {
        let u = (x - c).clamp(-r, r);
        0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * (u / r).asin())
    };
    let (lo, hi) = (x0.max(c - r), x1.min(c + r));
    if hi <= lo {
        return 0.0;
    }
    let mut cuts = vec![lo, hi];
    for y in [y0, y1] {
        let d = r * r - (y - c) * (y - c);
        if d > 0.0 {
            cuts.extend(
                [c - d.sqrt(), c + d.sqrt()]
                    .into_iter()
                    .filter(|x| lo < *x && *x < hi),
            );
        }
    }
    cuts.sort_by(f64::total_cmp);
    let mut area = 0.0;
    for span in cuts.windows(2) {
        let (a, b) = (span[0], span[1]);
        let h = half(f64::midpoint(a, b));
        let (top_arc, bottom_arc) = (c + h < y1, c - h > y0);
        let arc = swept(b) - swept(a);
        let top = if top_arc {
            c * (b - a) + arc
        } else {
            y1 * (b - a)
        };
        let bottom = if bottom_arc {
            c * (b - a) - arc
        } else {
            y0 * (b - a)
        };
        let (high, low) = (
            if top_arc { c + h } else { y1 },
            if bottom_arc { c - h } else { y0 },
        );
        if high > low {
            area += top - bottom;
        }
    }
    area
}

/// A block ten on a side, its top loose, and a cylinder of radius five
/// standing from below it to its top, the wall passing the block's upright
/// corner edge at (10, 10) on the outside: it crosses the block's two faces
/// at that corner `GAP` from the edge, all the way up. The corner's sliver
/// outside the cylinder is the block's own, and the rebuild may keep it or
/// weld it shut. The common part then meets a box over the corner and a
/// slab across the middle, each operation of each as valid, and of its
/// closed-form volume, as the first.
#[test]
fn a_cylinder_passing_a_block_corner_with_a_loose_top_in_every_frame() {
    let radius = 5.0;
    // The centre on the diagonal, where the circle meets x = 10 at
    // y = 10 - GAP: (10 - c)^2 + (10 - GAP - c)^2 = r^2.
    let (h, k) = (10.0, 10.0 - GAP);
    let c = f64::midpoint(h, k) - (radius * radius / 2.0 - (h - k).powi(2) / 4.0).sqrt();
    let make = |model: &mut Model, frame: &Frame| {
        let block = make_box(model, *frame, (10.0, 10.0, 10.0), T)
            .unwrap()
            .shape;
        loose_top(model, &block, frame);
        let axis = Frame::new(
            frame.to_world(Point::new(c, c, -1.0)),
            frame.z(),
            frame.x(),
            T,
        )
        .unwrap();
        let cylinder = make_cylinder(model, axis, radius, 11.0, T).unwrap().shape;
        (block, cylinder)
    };
    let plan = box_in_disc(c, radius, (0.0, 0.0), (10.0, 10.0));
    let (block, cylinder) = (1000.0, core::f64::consts::PI * radius * radius * 11.0);
    let common = plan * 10.0;
    let later = [
        (
            "a box over the corner",
            Point::new(5.0, 5.0, -2.0),
            (8.0, 8.0, 6.0),
            box_in_disc(c, radius, (5.0, 5.0), (10.0, 10.0)) * 4.0,
        ),
        (
            "a slab across",
            Point::new(-1.0, -1.0, 2.0),
            (12.0, 12.0, 1.0),
            plan,
        ),
    ];
    let failed = every_way(make, |name, swap, frame, model, made| {
        let made = made?;
        valid_of_volume(model, &made, expected(name, swap, block, cylinder, common))?;
        if name != "common" {
            return Ok(());
        }
        let mut failed = Vec::new();
        for (what, corner, size, shared) in later {
            for then in ["fuse", "common", "cut"] {
                let mut model = model.clone();
                let at = Frame::new(frame.to_world(corner), frame.z(), frame.x(), T).unwrap();
                let other = make_box(&mut model, at, size, T).unwrap().shape;
                let volume = expected(then, false, common, size.0 * size.1 * size.2, shared);
                if let Err(e) = operation(then, &mut model, &made, &other)
                    .and_then(|r| valid_of_volume(&model, &r, volume))
                {
                    failed.push(format!("then {then} with {what}: {e}"));
                }
            }
        }
        if failed.is_empty() {
            Ok(())
        } else {
            Err(failed.join("; "))
        }
    });
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A block ten on a side whose top is split along a rectangle drawn in the
/// top plane's chart, the rectangle's edges curves on that plane, the two
/// tops then widened loose, and a box twelve by twelve by two standing on
/// the top over the rectangle and beyond. The fuse is the two side by
/// side and the cut either one whole. The two share no volume: the common
/// part is made in every frame and holds nothing. The rectangle's edges
/// are bounded by their stretch of the plane, which runs on without end.
#[test]
fn a_box_on_a_top_split_along_its_chart_with_loose_tops_in_every_frame() {
    use ogeom::algo::{SheetMethod, SheetPlacement, SurfaceSheet};
    use ogeom::geom::{Curve2d as _, Line2d, PlanarCurve};
    use ogeom::heal::{Projection, split_face};
    use ogeom::math::Point2;
    let make = |model: &mut Model, frame: &Frame| {
        let block = make_box(model, *frame, (10.0, 10.0, 10.0), T)
            .unwrap()
            .shape;
        let [top] = faces_at(model, &block, frame, 10.0, true)
            .try_into()
            .unwrap();
        let placement = SheetPlacement {
            at: frame.to_world(Point::new(5.0, 5.0, 10.0)),
            x_direction: frame.x(),
            method: SheetMethod::Geodesic,
        };
        let sheet = SurfaceSheet::new(model, &top, &placement, 4.0, T).unwrap();
        let corners = [(-3.0, -2.0), (3.0, -2.0), (3.0, 2.0), (-3.0, 2.0)];
        let edges: Vec<Shape> = (0..4)
            .map(|k| {
                let (a, b) = (corners[k], corners[(k + 1) % 4]);
                let line: PlanarCurve =
                    Line2d::segment(Point2::new(a.0, a.1), Point2::new(b.0, b.1), T)
                        .unwrap()
                        .into();
                let range = line.domain();
                sheet.chart_edge(model, &line, range, 1e-5).unwrap().shape
            })
            .collect();
        let split = split_face(model, &block, &top, &edges, Projection::OnFace, T)
            .unwrap()
            .shape;
        for face in faces_at(model, &split, frame, 10.0, true) {
            model
                .widen(&face, Tolerance::new_in(LOOSE, T).unwrap())
                .unwrap();
        }
        let at = Frame::new(
            frame.to_world(Point::new(-1.0, -1.0, 10.0)),
            frame.z(),
            frame.x(),
            T,
        )
        .unwrap();
        let lid = make_box(model, at, (12.0, 12.0, 2.0), T).unwrap().shape;
        (split, lid)
    };
    let failed = every_way(make, |name, swap, _, model, made| {
        if name == "common" {
            return match made {
                Ok(made)
                    if explore_unique(model, &made, ShapeType::Face)
                        .unwrap()
                        .is_empty() =>
                {
                    Ok(())
                }
                Ok(_) => Err("a common part of two solids sharing no volume".into()),
                Err(e) => Err(format!(
                    "the common of solids that only touch is refused: {e}"
                )),
            };
        }
        valid_of_volume(model, &made?, expected(name, swap, 1000.0, 288.0, 0.0))
    });
    assert!(failed.is_empty(), "{failed:#?}");
}
