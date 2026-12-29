//! Sweeps of profiles placed by a rotation, a mirror, a scale and a mirror
//! that scales, on the profile whole or across two levels of its location
//! chain: edges, wires, faces, shells and compounds swept into prisms,
//! quarter and full revolutions and tapered prisms build valid shapes of
//! the placed profile's exact area or volume, and their histories name
//! what the unplaced profile's name, every image a shape of the result.
#![allow(clippy::unwrap_used, reason = "test code")]

use core::f64::consts::{PI, TAU};

use ogeom_algo::{Built, check, make_edge, make_face, make_polygon, make_wire};
use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{CircleCurve, PlaneSurface};
use ogeom_math::{Axis, Circle, Direction, Frame, Plane, Point, Transform, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{Filter, Model, Shape, ShapeType, explore, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The kinds of profile, each cut from the holed square: the outer
/// square's side along `y = 0`, the hole's circle, the outer square, the
/// face, and the face in a shell and in a compound.
const KINDS: [&str; 6] = ["edge", "circle", "wire", "face", "shell", "compound"];

/// The holed square's outer side and its hole's radius and centre.
const SIDE: f64 = 2.0;
const HOLE: f64 = 0.4;
const CENTRE: (f64, f64) = (2.0, 1.0);

/// The profile of `kind`: the square `[1, 3] x [0, 2]` on `z = 0`, its
/// side from `(1, 0)` to `(3, 0)`, and its hole, the circle of radius 0.4
/// about `(2, 1)`.
fn profile(model: &mut Model, kind: &str) -> Shape {
    let p = |x, y| Point::new(x, y, 0.0);
    let outer = make_polygon(
        model,
        &[p(1.0, 0.0), p(3.0, 0.0), p(3.0, 2.0), p(1.0, 2.0)],
        true,
        T,
    )
    .unwrap()
    .shape;
    let frame = Frame::new(p(CENTRE.0, CENTRE.1), Direction::Z, Direction::X, T).unwrap();
    let circle = CircleCurve::new(Circle::new(frame, HOLE, T).unwrap());
    let circle = make_edge(model, circle.into(), (0.0, TAU), T)
        .unwrap()
        .shape;
    match kind {
        "edge" => return model.ordered_children_of(&outer).unwrap()[0].clone(),
        "circle" => return circle,
        "wire" => return outer,
        _ => {}
    }
    let hole = make_wire(model, &[circle], T).unwrap().shape;
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let face = make_face(model, plane, &[outer, hole], T).unwrap().shape;
    match kind {
        "face" => face,
        "shell" => ogeom_algo::make_shell(model, &[face]).unwrap().shape,
        _ => ogeom_algo::make_compound(model, &[face]).unwrap().shape,
    }
}

/// A placement: its name, how it places a shape, and its scale.
struct Placing {
    name: &'static str,
    /// The whole placement, which the sweep's arguments are carried by.
    whole: Transform,
    /// Where set, the placement split across two levels of the chain:
    /// `whole` is `outer * inner`, the inner level placed first.
    levels: Option<(Transform, Transform)>,
    scale: f64,
}

fn placings() -> Vec<Placing> {
    let turn = Transform::rotation(
        Axis {
            location: Point::new(0.5, -1.0, 2.0),
            direction: Direction::new(Vector::new(0.3, 0.4, 1.0), T).unwrap(),
        },
        0.7,
    );
    let mirror = Transform::plane_mirror(
        Point::new(0.2, 0.0, 0.1),
        Direction::new(Vector::new(1.0, 0.3, 0.2), T).unwrap(),
    );
    let scale = Transform::scaling(Point::new(0.2, 0.1, -0.3), 1.3, T).unwrap();
    let one = |name, whole, scale| Placing {
        name,
        whole,
        levels: None,
        scale,
    };
    vec![
        one("turned", turn, 1.0),
        one("mirrored", mirror, 1.0),
        one("scaled", scale, 1.3),
        one("mirrored and scaled", turn * scale * mirror, 1.3),
        Placing {
            name: "scaled inside, mirrored outside",
            whole: turn * mirror * scale,
            levels: Some((turn * mirror, scale)),
            scale: 1.3,
        },
    ]
}

/// `shape` placed as `placing` says, as `Model::placed` names it.
fn placed(model: &mut Model, shape: &Shape, placing: &Placing) -> Shape {
    match placing.levels {
        None => model.placed(shape, placing.whole),
        Some((outer, inner)) => {
            let inside = model.placed(shape, inner);
            model.placed(&inside, outer)
        }
    }
}

const SWEEPS: [&str; 4] = ["prism", "quarter turn", "full turn", "tapered prism"];

/// The taper the tapered prism leans its walls by.
const TAPER: f64 = 0.1;

/// The sweep `name` of `profile`, its arguments carried by `whole`: a
/// prism 3 along `+z`, a quarter or a full turn about the `y` axis, a
/// prism 3 along `+z` tapered by [`TAPER`].
fn swept(model: &mut Model, name: &str, profile: &Shape, whole: Transform) -> OgeomResult<Built> {
    let travel = whole.apply_vector(Vector::new(0.0, 0.0, 3.0));
    let axis = Axis {
        location: whole.apply(Point::ORIGIN),
        direction: whole.apply_direction(Direction::Y, T).unwrap(),
    };
    match name {
        "prism" => ogeom_algo::make_prism(model, profile, travel, T),
        "quarter turn" => ogeom_algo::make_revolution(model, profile, axis, 0.5 * PI, T),
        "full turn" => ogeom_algo::make_revolution(model, profile, axis, TAU, T),
        _ => ogeom_algo::make_prism_tapered(model, profile, travel, TAPER, T),
    }
}

/// Whether `kind` sweeps a sheet, measured by its area, or a solid,
/// measured by its volume.
fn is_sheet(kind: &str) -> bool {
    matches!(kind, "edge" | "circle" | "wire")
}

/// The unplaced sweep's area (a sheet) or volume (a solid), in closed
/// form, or `None` where the sweep takes no such profile.
///
/// A side or ring revolves by Pappus: its length times the path of its
/// centre, at 2 from the axis for the square, its face and its hole
/// alike; the annulus the side sweeps is a quarter or the whole of
/// `pi (3² - 1²)`. The tapered prism's sections are the square's offsets
/// out by `h tan taper` at height `h` and the hole's in by as much.
fn exact(kind: &str, sweep: &str) -> Option<f64> {
    let annulus = PI * (9.0 - 1.0);
    let ring = TAU * HOLE;
    let area = SIDE * SIDE - PI * HOLE * HOLE;
    let path = |turn: f64| CENTRE.0 * turn;
    let (quarter, full) = (path(0.5 * PI), path(TAU));
    let solid = !is_sheet(kind);
    Some(match (kind, sweep) {
        ("edge", "prism") => SIDE * 3.0,
        ("edge", "quarter turn") => annulus / 4.0,
        ("edge", "full turn") => annulus,
        ("circle", "prism") => ring * 3.0,
        ("circle", "quarter turn") => ring * quarter,
        ("circle", "full turn") => ring * full,
        ("wire", "prism") => 4.0 * SIDE * 3.0,
        ("wire", "quarter turn") => 4.0 * SIDE * quarter,
        ("wire", "full turn") => 4.0 * SIDE * full,
        (_, "prism") if solid => area * 3.0,
        (_, "quarter turn") if solid => area * quarter,
        (_, "full turn") if solid => area * full,
        (_, "tapered prism") if solid => {
            // The integral over `[0, h]` of `(a + b x)²`.
            let squared =
                |a: f64, b: f64, h: f64| a * a * h + a * b * h * h + b * b * h * h * h / 3.0;
            let lean = TAPER.tan();
            squared(SIDE, 2.0 * lean, 3.0) - PI * squared(HOLE, -lean, 3.0)
        }
        _ => return None,
    })
}

fn measure(model: &Model, kind: &str, shape: &Shape) -> f64 {
    let deflection = Deflection::default();
    if is_sheet(kind) {
        ogeom_algo::surface_properties(model, shape, deflection, T)
    } else {
        ogeom_algo::volume_properties(model, shape, deflection, T)
    }
    .unwrap()
    .mass
}

#[test]
fn a_placed_profile_sweeps_to_a_valid_shape_of_its_exact_measure() {
    // Each measure is integrated on the exact surfaces, so it meets the
    // closed form to rounding: a part in a thousand million.
    for kind in KINDS {
        for sweep in SWEEPS {
            let Some(unplaced) = exact(kind, sweep) else {
                continue;
            };
            for placing in placings() {
                let mut model = Model::new();
                let shape = profile(&mut model, kind);
                let shape = placed(&mut model, &shape, &placing);
                let case = format!("{kind} {sweep} {}", placing.name);
                let built = swept(&mut model, sweep, &shape, placing.whole)
                    .unwrap_or_else(|e| panic!("{case}: {e}"));
                let found = check(&model, &built.shape, T).unwrap();
                assert!(found.is_valid(), "{case}: {found}");
                let power = if is_sheet(kind) { 2 } else { 3 };
                let want = unplaced * placing.scale.powi(power);
                let got = measure(&model, kind, &built.shape);
                assert!(
                    (got - want).abs() <= 1e-9 * want,
                    "{case}: {got} against {want}"
                );
            }
        }
    }
}

/// What a sweep's history says of each piece of its profile: the kinds of
/// what it was modified into and generated, each marked where it is not a
/// shape of the result.
fn images(model: &Model, built: &Built, profile: &Shape) -> Vec<String> {
    let held = explore(model, &built.shape, Filter::All).unwrap();
    let read = |shapes: &[Shape]| {
        let mut kinds: Vec<String> = shapes
            .iter()
            .map(|s| {
                let kind = model.kind_of(s).unwrap();
                let at = held.iter().any(|h| h.is_same(s));
                format!("{kind:?}{}", if at { "" } else { " (not in the result)" })
            })
            .collect();
        kinds.sort();
        kinds.join(", ")
    };
    let mut out = Vec::new();
    for kind in [
        ShapeType::Shell,
        ShapeType::Face,
        ShapeType::Wire,
        ShapeType::Edge,
        ShapeType::Vertex,
    ] {
        for piece in explore_unique(model, profile, kind).unwrap() {
            // A piece is held either as itself (no record) or as the
            // shape it was modified into (a twin a sweep baked); either
            // way the result holds it once, and both read alike.
            let modified = read(built.history.modified(&piece));
            let modified = if modified.contains("not in the result") {
                format!("modified into [{modified}]")
            } else {
                "held".to_owned()
            };
            let generated = read(built.history.generated(&piece));
            out.push(format!("{kind:?}: {modified}, generates [{generated}]"));
        }
    }
    out.sort();
    out
}

#[test]
fn a_placed_profile_s_history_names_shapes_of_the_result() {
    // Placed or not, every piece of the profile is modified into and
    // generates shapes of the same kinds, all of them in the result.
    for kind in KINDS {
        for sweep in SWEEPS {
            if exact(kind, sweep).is_none() {
                continue;
            }
            let read = |placing: Option<&Placing>| {
                let mut model = Model::new();
                let shape = profile(&mut model, kind);
                let (shape, whole) = match placing {
                    Some(placing) => (placed(&mut model, &shape, placing), placing.whole),
                    None => (shape, Transform::IDENTITY),
                };
                let built = swept(&mut model, sweep, &shape, whole).unwrap();
                images(&model, &built, &shape)
            };
            let unplaced = read(None);
            assert!(
                unplaced.iter().all(|l| !l.contains("not in the result")),
                "{kind} {sweep}: {unplaced:#?}"
            );
            for placing in placings() {
                let case = format!("{kind} {sweep} {}", placing.name);
                assert_eq!(read(Some(&placing)), unplaced, "{case}");
            }
        }
    }
}
