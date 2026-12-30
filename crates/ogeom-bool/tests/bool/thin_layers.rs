//! Thin layers, from a confusion distance and a half to a centimetre
//! thick: a slot through a block, a slab left on one side of a block, a
//! notch a box fills part of, two blocks standing apart, shells between
//! coaxial drums and concentric balls, wedges, and sheets trimmed or split
//! a layer from an edge. Most run in the world, turned about a skew axis,
//! moved out to 1e4, and scaled by ten and by a tenth, with either operand
//! first. Every face states the confusion distance, so the faces either side of a layer
//! state twice that between them ([`SUMMED`]). A layer within that may go,
//! as the two faces are one surface within what they state; a thicker one
//! is material or space of its own: the result is valid and of the
//! closed-form volume, or, for a layer thinner than [`KEPT_FROM`], refused
//! by one of the names in [`NAMED`]. Where a case is still wrong, a test
//! says so and records the wrong result.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{
    check, make_box, make_cylinder, make_face, make_faceted_solid, make_polygon, make_sphere,
    make_torus, surface_properties, to_nurbs, transformed, volume_properties,
};
use ogeom_core::Tolerances;
use ogeom_geom::PlaneSurface;
use ogeom_math::{Axis, Direction, Frame, Plane, Point, Transform, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The layer widths each case runs at.
const WIDTHS: [f64; 9] = [1.5e-7, 2e-7, 4e-7, 1e-6, 4e-6, 1e-5, 2e-5, 1e-4, 1e-2];

/// What the faces either side of a layer state between them: the
/// confusion distance each. A layer this thin, or thinner, may go.
const SUMMED: f64 = 2e-7;

/// The refusal of a layer no run builds.
const UNBUILT: &str = "a layer thicker than the tolerances its faces state together";

/// The names a boolean refuses a layer by, between [`SUMMED`] and
/// [`KEPT_FROM`].
const NAMED: [&str; 3] = [
    "welded shut every piece",
    "thinner than the boolean builds",
    "encloses no volume",
];

/// Whether `e` refuses a layer by one of the [`NAMED`] refusals.
fn named(e: &str) -> bool {
    NAMED.iter().any(|n| e.contains(n))
}

/// The thinnest layer every operation must build. Thinner ones, two to
/// four confusion distances, may be refused.
const KEPT_FROM: f64 = 2e-6;

/// Where a case is placed: a frame, and the scale its lengths are taken at.
/// The layer keeps its width at every scale: the case is built with the
/// width divided by the scale.
struct Placement {
    name: &'static str,
    frame: Frame,
    scale: f64,
}

fn placements() -> Vec<Placement> {
    let n = |x: f64, y: f64, z: f64| Direction::from_coords(x, y, z, T).unwrap();
    let at = Point::new(0.0, 0.0, 0.0);
    vec![
        Placement {
            name: "world",
            frame: Frame::WORLD,
            scale: 1.0,
        },
        Placement {
            name: "turned",
            frame: Frame::new(at, n(1.0, 2.0, 3.0), n(2.0, -1.0, 0.0), T).unwrap(),
            scale: 1.0,
        },
        Placement {
            name: "moved",
            frame: Frame::new(Point::new(1e4, -1e4, 1e4), Direction::Z, Direction::X, T).unwrap(),
            scale: 1.0,
        },
        Placement {
            name: "ten times",
            frame: Frame::WORLD,
            scale: 10.0,
        },
        Placement {
            name: "a tenth",
            frame: Frame::WORLD,
            scale: 0.1,
        },
        Placement {
            name: "turned and far",
            frame: Frame::new(
                Point::new(1e6, 2e5, -1e6),
                n(1.0, 2.0, 3.0),
                n(2.0, -1.0, 0.0),
                T,
            )
            .unwrap(),
            scale: 1.0,
        },
    ]
}

impl Placement {
    /// Whether this is the placement turned and moved out to a million,
    /// where cases come out wrong by up to a few tenths of a micron, as on
    /// main: the outcomes recorded there are what they give.
    fn far(&self) -> bool {
        self.name == "turned and far"
    }

    fn point(&self, (x, y, z): (f64, f64, f64)) -> Point {
        self.frame
            .to_world(Point::new(x * self.scale, y * self.scale, z * self.scale))
    }

    /// A box from `corner` of `size`, both in the case's own lengths.
    fn block(&self, model: &mut Model, corner: (f64, f64, f64), size: (f64, f64, f64)) -> Shape {
        let at = Frame::new(self.point(corner), self.frame.z(), self.frame.x(), T).unwrap();
        let s = self.scale;
        make_box(model, at, (size.0 * s, size.1 * s, size.2 * s), T)
            .unwrap()
            .shape
    }

    /// A volume in the case's own lengths, at this placement's scale.
    fn volume(&self, v: f64) -> f64 {
        v * self.scale.powi(3)
    }
}

/// The volumes of each operation on `a` and `b`, in the case's lengths:
/// `a` and `b` themselves and what they share.
struct Volumes {
    a: f64,
    b: f64,
    common: f64,
}

/// A wrong outcome a case is known to give, recorded so that a change to
/// it is seen: a volume, or a refusal holding the words given. A volume
/// recorded is still a valid shape's, and a case recording any outcome
/// fails where it gives none of them.
enum Known {
    Volume(f64),
    Refused(&'static str),
}

/// Each operation on the two solids `make` builds, either first, at every
/// placement and width: what fails, case by case. `known` gives, for a
/// width, the width in the case's own lengths, an operation and whether
/// the operands are swapped, the wrong outcomes still recorded for it, in
/// the case's own lengths.
fn every_way(
    widths: &[f64],
    left_out: impl Fn(&Placement, f64) -> bool,
    make: impl Fn(&mut Model, &Placement, f64) -> (Shape, Shape),
    volumes: impl Fn(f64) -> Volumes,
    layer: impl Fn(f64) -> f64,
    known: impl Fn(f64, f64, &str, bool) -> Vec<Known>,
) -> Vec<String> {
    every_way_in(
        placements(),
        widths,
        left_out,
        make,
        volumes,
        layer,
        |_, w, local, name, swap| known(w, local, name, swap),
    )
}

/// [`every_way`] at the placements given, `known` told the placement too.
fn every_way_in(
    placements: Vec<Placement>,
    widths: &[f64],
    left_out: impl Fn(&Placement, f64) -> bool,
    make: impl Fn(&mut Model, &Placement, f64) -> (Shape, Shape),
    volumes: impl Fn(f64) -> Volumes,
    layer: impl Fn(f64) -> f64,
    known: impl Fn(&Placement, f64, f64, &str, bool) -> Vec<Known>,
) -> Vec<String> {
    let mut failed = Vec::new();
    for place in placements {
        for &w in widths.iter().filter(|&&w| !left_out(&place, w)) {
            let local = w / place.scale;
            let v = volumes(local);
            for swap in [false, true] {
                for name in ["fuse", "common", "cut"] {
                    let mut model = Model::new();
                    let (a, b) = make(&mut model, &place, local);
                    let (a, b) = if swap { (b, a) } else { (a, b) };
                    let made = match name {
                        "fuse" => ogeom_bool::fuse(&mut model, &a, &b, T),
                        "common" => ogeom_bool::common(&mut model, &a, &b, T),
                        _ => ogeom_bool::cut(&mut model, &a, &b, T),
                    };
                    let want = place.volume(match name {
                        "fuse" => v.a + v.b - v.common,
                        "common" => v.common,
                        _ if swap => v.b - v.common,
                        _ => v.a - v.common,
                    });
                    // A hundredth of the layer's width over a unit area,
                    // which a layer lost or half welded moves the result
                    // by; a layer within what its faces state may go whole.
                    let within = if w <= SUMMED {
                        place.volume(layer(local) + local * 1e-2)
                    } else {
                        place.volume(local * 1e-2)
                    };
                    let known = known(&place, w, local, name, swap);
                    // Whether the outcome is one `known` records, which a
                    // case listing any must still give.
                    let recorded;
                    let outcome;
                    let what = match made {
                        Err(e) => {
                            let e = e.to_string();
                            outcome = format!("refused: {e}");
                            recorded = known
                                .iter()
                                .any(|k| matches!(k, Known::Refused(m) if e.contains(m)));
                            if recorded || w < KEPT_FROM && named(&e) {
                                Ok(())
                            } else {
                                Err(e)
                            }
                        }
                        Ok(built) => {
                            let diagnosis = check(&model, &built.shape, T).unwrap();
                            let got =
                                volume_properties(&model, &built.shape, Deflection::default(), T)
                                    .map_or(0.0, |p| p.mass);
                            outcome = format!("a volume of {got:.12e}, where {want:.12e} is exact");
                            recorded = known.iter().any(|k| {
                                matches!(k, Known::Volume(v) if (got - place.volume(*v)).abs() <= within)
                            });
                            // The thin operand itself, where the result is it,
                            // reads to `check` as enclosing no volume.
                            let flat =
                                w <= SUMMED && diagnosis.to_string().contains("encloses no volume");
                            if !diagnosis.is_valid() && !flat {
                                Err(format!("invalid, of volume {got:.12e}: {diagnosis}"))
                            } else if !recorded && (got - want).abs() > within {
                                Err(format!(
                                    "a volume of {got:.12e}, where {want:.12e} is exact"
                                ))
                            } else {
                                Ok(())
                            }
                        }
                    };
                    let what = match what {
                        Ok(()) if !known.is_empty() && !recorded => Err(format!(
                            "the outcome recorded for it no longer occurs: {outcome}"
                        )),
                        other => other,
                    };
                    if let Err(e) = what {
                        failed.push(format!(
                            "{}, width {w:e}, swapped {swap}: {name}: {e}",
                            place.name
                        ));
                    }
                }
            }
        }
    }
    failed
}

#[test]
fn a_slot_through_a_block_is_kept_at_every_width() {
    // A block 0.6 by 0.6 by 2 and a slot `w` wide and 0.2 long through its
    // whole height, its top and bottom on the block's.
    let failed = every_way_in(
        placements(),
        &WIDTHS,
        |_, _| false,
        |model, place, w| {
            (
                place.block(model, (0.2, -0.3, -1.0), (0.6, 0.6, 2.0)),
                place.block(model, (0.5, -0.1, -1.0), (w, 0.2, 2.0)),
            )
        },
        |w| Volumes {
            a: 0.72,
            b: 0.4 * w,
            common: 0.4 * w,
        },
        |w| 0.4 * w,
        // Within what the faces state together the cut is still refused,
        // by no name, but at 2e-7 in the world frame.
        |place, w, _, name, swap| match name {
            _ if place.name == "world" && w == 2e-7 => Vec::new(),
            "cut" if w <= SUMMED => vec![Known::Refused("arrangement left no piece of the face")],
            "cut" if place.far() && !swap && (w == 4e-6 || w == 1e-5) => {
                vec![Known::Refused(UNBUILT)]
            }
            _ => Vec::new(),
        },
    );
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_slab_on_one_side_of_a_block_is_kept_at_every_width() {
    // A unit block, and a box two on a side covering all of it but a slab
    // `w` thick along its face x = 0. No face of either lies on the
    // other's planes but the box's face across from that one.
    let failed = every_way_in(
        placements(),
        &WIDTHS,
        |_, _| false,
        |model, place, w| {
            (
                place.block(model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0)),
                place.block(model, (w, -0.5, -0.5), (2.0, 2.0, 2.0)),
            )
        },
        |w| Volumes {
            a: 1.0,
            b: 8.0,
            common: 1.0 - w,
        },
        |w| w,
        |place, w, _, name, swap| {
            let far: &[(f64, &str, bool, f64)] = &[
                (1.5e-7, "fuse", false, 8.000_000_349_768),
                (2e-7, "fuse", false, 8.000_000_466_631),
                (4e-7, "fuse", false, 8.000_000_933_141),
                (4e-7, "common", false, 0.999_999_999_986_5),
                (4e-7, "fuse", true, 8.000_000_000_117),
                (1e-6, "fuse", false, 8.000_002_333_189),
                (1e-6, "common", false, 0.999_999_999_986_5),
                (1e-6, "fuse", true, 8.000_000_000_106),
            ];
            far.iter()
                .filter(|&&(at, op, turn, _)| place.far() && at == w && op == name && turn == swap)
                .map(|&(.., v)| Known::Volume(v))
                .collect()
        },
    );
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_box_poking_a_layer_through_another_s_floor_is_kept_at_every_width() {
    // A unit block, and a box 0.6 by 0.6 by 0.5 inside it whose bottom
    // stands `w` under the block's floor: a bump `w` thick on the fuse and
    // on the box less the block.
    let failed = every_way_in(
        placements(),
        &WIDTHS,
        |_, _| false,
        |model, place, w| {
            (
                place.block(model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0)),
                place.block(model, (0.2, 0.2, -w), (0.6, 0.6, 0.5)),
            )
        },
        |w| Volumes {
            a: 1.0,
            b: 0.18,
            common: 0.36 * (0.5 - w),
        },
        |w| 0.36 * w,
        // Still wrong turned and moved far off: the bump is lost from the
        // fuse with the block first, the fuse the other way is too big, and
        // the common is the whole box.
        |place, w, local, name, swap| match (name, swap) {
            _ if place.name != "turned and far" || !(SUMMED < w && w < KEPT_FROM) => Vec::new(),
            ("fuse", false) => vec![Known::Volume(1.0)],
            ("fuse", true) => vec![Known::Volume(1.0 + 0.6533 * local)],
            ("common", true) => vec![Known::Volume(0.18)],
            _ => Vec::new(),
        },
    );
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The edges of `shape` whose two ends both stand where `pick` says, read
/// in `place`'s own frame.
fn edges_where(
    model: &Model,
    shape: &Shape,
    place: &Placement,
    pick: impl Fn(Point) -> bool,
) -> Vec<Shape> {
    explore_unique(model, shape, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|edge| {
            explore_unique(model, edge, ShapeType::Vertex)
                .unwrap()
                .iter()
                .all(|v| {
                    let at = model.node(v).unwrap().data().as_vertex().unwrap().point;
                    let at = v.transform(model.datums()).unwrap().apply(at);
                    pick(place.frame.to_local(at))
                })
        })
        .collect()
}

#[test]
fn a_loose_edge_away_from_a_layer_leaves_it_as_it_is() {
    // The poking box of the test above, and a box 0.4 by 0.4 by 0.5 turned
    // thirty degrees standing as far under the block's floor, each with
    // one set of edges widened to `loose`: the poking box's top edges, half
    // a unit over the layer; the turned box's top edges; the block's floor
    // edge along its far side, away from the box; the block's top edges.
    // None of them bounds the layer, which is kept as it is without them,
    // turned and turned far off, at widths past what the faces state
    // together.
    let turned = || {
        placements()
            .into_iter()
            .filter(|p| p.name.starts_with("turned"))
            .collect::<Vec<_>>()
    };
    let widen = |model: &mut Model, edges: Vec<Shape>, loose: f64| {
        assert!(!edges.is_empty());
        for edge in edges {
            model
                .widen(&edge, ogeom_core::Tolerance::new_in(loose, T).unwrap())
                .unwrap();
        }
    };
    let diamond = |model: &mut Model, place: &Placement, w: f64| {
        let (c, s) = (30_f64.to_radians().cos(), 30_f64.to_radians().sin());
        let x = place.frame.to_world(Point::new(c, s, 0.0)) - place.frame.origin();
        let at = Frame::new(
            place.point((0.5, 0.15, -w)),
            place.frame.z(),
            Direction::new(x, T).unwrap(),
            T,
        )
        .unwrap();
        make_box(model, at, (0.4, 0.4, 0.5), T).unwrap().shape
    };
    let mut failed = Vec::new();
    for loose in [6e-7, 3e-6] {
        for which in [
            "poke, its top",
            "turned, its top",
            "turned, far floor",
            "turned, block's top",
        ] {
            let poke = which.starts_with("poke");
            let (side, area) = if poke { (0.18, 0.36) } else { (0.08, 0.16) };
            failed.extend(
                every_way_in(
                    turned(),
                    &[4e-7, 1e-6],
                    |_, _| false,
                    |model, place, w| {
                        let block = place.block(model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
                        let other = if poke {
                            place.block(model, (0.2, 0.2, -w), (0.6, 0.6, 0.5))
                        } else {
                            diamond(model, place, w)
                        };
                        let on = match which {
                            "turned, far floor" | "turned, block's top" => &block,
                            _ => &other,
                        };
                        let edges = edges_where(model, on, place, |p| match which {
                            "turned, far floor" => p.z.abs() < 1e-3 && (p.y - 1.0).abs() < 1e-3,
                            "turned, block's top" => (p.z - 1.0).abs() < 1e-3,
                            _ => (p.z - (0.5 - w)).abs() < 1e-3,
                        });
                        widen(model, edges, loose);
                        (block, other)
                    },
                    |w| Volumes {
                        a: 1.0,
                        b: side,
                        common: area * (0.5 - w),
                    },
                    |w| area * w,
                    // Turned and far, as on main, the layer is lost from the
                    // fuse and kept whole in the common with the box first.
                    |place, w, _, name, swap| {
                        if !place.far() {
                            return Vec::new();
                        }
                        let far: &[f64] = match (poke, w == 1e-6, name, swap) {
                            (true, false, "fuse", false) => &[0.999_999_999_980_3],
                            (true, true, "fuse", false) => &[0.999_999_999_981_6],
                            (true, false, "fuse", true) => &[1.000_000_261_325],
                            (true, true, "fuse", true) => &[1.000_000_653_317],
                            (true, _, "common", true) => &[0.180_000_000_036_6],
                            (false, false, "fuse", false) => &[0.999_999_999_983_2],
                            (false, true, "fuse", false) => &[0.999_999_999_980_1],
                            (false, false, "fuse", true) => &[1.000_000_227_514],
                            (false, true, "fuse", true) => &[1.000_000_568_79],
                            (false, false, "common", true) => &[0.080_000_000_014_59],
                            (false, true, "common", true) => {
                                &[0.080_000_000_014_59, 0.079_999_986_678_28]
                            }
                            _ => &[],
                        };
                        far.iter().map(|&v| Known::Volume(v)).collect()
                    },
                )
                .into_iter()
                .map(|f| format!("{which} loose {loose:e}: {f}")),
            );
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_slot_beside_a_loose_edge_is_cut_or_refused() {
    // A slot 1e-5 wide through the top half of a unit block, one of whose
    // top edges, square to the slot, states 1e-4. The last run, made
    // where every other refuses, may take a weld the loose edge allows
    // for one it does not: each operation is right, or refused.
    let mut failed = Vec::new();
    let w = 1e-5;
    for place in placements()
        .into_iter()
        .filter(|p| matches!(p.name, "world" | "turned" | "turned and far"))
    {
        for (op, swap) in [
            ("fuse", false),
            ("common", false),
            ("cut", false),
            ("fuse", true),
            ("common", true),
            ("cut", true),
        ] {
            let mut model = Model::new();
            let block = place.block(&mut model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
            let slot = place.block(&mut model, (0.5, -0.5, 0.5), (w, 2.0, 1.0));
            let edges = edges_where(&model, &block, &place, |p| {
                (p.z - 1.0).abs() < 1e-3 && p.y.abs() < 1e-3
            });
            assert_eq!(edges.len(), 1);
            model
                .widen(&edges[0], ogeom_core::Tolerance::new_in(1e-4, T).unwrap())
                .unwrap();
            let (a, b) = if swap {
                (&slot, &block)
            } else {
                (&block, &slot)
            };
            let want = match (op, swap) {
                ("fuse", _) => 1.0 + 1.5 * w,
                ("common", _) => 0.5 * w,
                (_, false) => 1.0 - 0.5 * w,
                (_, true) => 1.5 * w,
            };
            let made = match op {
                "fuse" => ogeom_bool::fuse(&mut model, a, b, T),
                "common" => ogeom_bool::common(&mut model, a, b, T),
                _ => ogeom_bool::cut(&mut model, a, b, T),
            };
            if let Ok(built) = made {
                let diagnosis = check(&model, &built.shape, T).unwrap();
                let got = volume_properties(&model, &built.shape, Deflection::default(), T)
                    .map_or(0.0, |p| p.mass);
                if !diagnosis.is_valid() || (got - want).abs() > 1e-9 {
                    failed.push(format!(
                        "{}, {op} swapped {swap}: a volume of {got:.12e} where {want:.12e} \
                         is exact, valid {}",
                        place.name,
                        diagnosis.is_valid()
                    ));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_pocket_leaving_a_layer_of_floor_keeps_it_at_every_width() {
    // A unit block, and a box 0.6 by 0.6 through its top whose bottom
    // stands `w` over the block's floor: the block less the box is a
    // pocket with a floor `w` thick.
    let failed = every_way_in(
        placements(),
        &WIDTHS,
        |_, _| false,
        |model, place, w| {
            (
                place.block(model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0)),
                place.block(model, (0.2, 0.2, w), (0.6, 0.6, 1.5)),
            )
        },
        |w| Volumes {
            a: 1.0,
            b: 0.54,
            common: 0.36 * (1.0 - w),
        },
        |w| 0.36 * w,
        |_, _, _, _, _| Vec::new(),
    );
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn two_blocks_standing_apart_by_a_layer_stay_apart() {
    // A unit block and a smaller one beside it, `w` off its face x = 1:
    // they share no volume, and their fuse is the two of them.
    let failed = every_way(
        &WIDTHS,
        |_, _| false,
        |model, place, w| {
            (
                place.block(model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0)),
                place.block(model, (1.0 + w, 0.25, 0.25), (1.0, 0.5, 0.5)),
            )
        },
        |_| Volumes {
            a: 1.0,
            b: 0.25,
            common: 0.0,
        },
        |w| 0.25 * w,
        |_, _, _, _| Vec::new(),
    );
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A prism two high over the unit square whose side x = 1 holds a notch
/// `d` deep and 0.2 wide up its whole height.
fn notched(model: &mut Model, place: &Placement, d: f64) -> Shape {
    let profile = [
        (0.0, 0.0),
        (1.0, 0.0),
        (1.0, 0.4),
        (1.0 - d, 0.4),
        (1.0 - d, 0.6),
        (1.0, 0.6),
        (1.0, 1.0),
        (0.0, 1.0),
    ];
    let n = profile.len();
    let points: Vec<Point> = [0.0, 2.0]
        .iter()
        .flat_map(|&z| profile.iter().map(move |&(x, y)| (x, y, z)))
        .map(|p| place.point(p))
        .collect();
    let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    for i in 0..n {
        let j = (i + 1) % n;
        rings.push(vec![i, j, j + n, i + n]);
    }
    make_faceted_solid(model, &points, &rings, &[], T)
        .unwrap()
        .0
        .shape
}

#[test]
fn a_box_standing_a_layer_off_a_notch_s_floor_fills_it_at_every_width() {
    // The notched prism, and a box whose face x = 1 stands the notch's
    // depth off its floor, filling the notch over a height of one. The
    // fuse fills that much of the notch; the box less the prism is that
    // much of it. A notch no deeper than the faces either side state
    // together is not built: its faces' normals are not read.
    let failed = every_way_in(
        placements(),
        &WIDTHS,
        |_, d| d <= SUMMED,
        |model, place, d| {
            (
                notched(model, place, d),
                place.block(model, (0.5, 0.2, 0.5), (0.5, 0.6, 1.0)),
            )
        },
        |d| Volumes {
            a: 2.0 - 0.4 * d,
            b: 0.3,
            common: 0.3 - 0.2 * d,
        },
        |d| 0.2 * d,
        // Still wrong: under two microns the gap is filled in the fuse and
        // the common, and the cut is refused by no name, but at 1e-6
        // unturned and unscaled, or a tenth the size.
        |place, w, d, name, _| match name {
            _ if w >= KEPT_FROM => Vec::new(),
            _ if w == 1e-6 && matches!(place.name, "world" | "moved" | "a tenth") => Vec::new(),
            "fuse" => vec![Known::Volume(2.0 - 0.4 * d)],
            "common" => vec![Known::Volume(0.3)],
            _ => vec![Known::Refused("arrangement left no piece of the face")],
        },
    );
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn the_volumes_of_union_and_intersection_add_up_to_the_operands() {
    // vol(A) + vol(B) = vol(A or B) + vol(A and B), read off the results
    // alone, for a block and a box tilted a little against it whose faces
    // pass a layer `w` from the block's at one corner and further off
    // elsewhere.
    let mut failed = Vec::new();
    for w in WIDTHS {
        let mut model = Model::new();
        let place = &placements()[0];
        let a = place.block(&mut model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let lean = Direction::new(Vector::new(1.0, 1e-3, 0.0), T).unwrap();
        let at = Frame::new(Point::new(w, -0.5, -0.5), Direction::Z, lean, T).unwrap();
        let b = make_box(&mut model, at, (2.0, 2.0, 2.0), T).unwrap().shape;
        let volume = |model: &Model, s: &Shape| {
            volume_properties(model, s, Deflection::default(), T)
                .unwrap()
                .mass
        };
        let (va, vb) = (volume(&model, &a), volume(&model, &b));
        let union = ogeom_bool::fuse(&mut model, &a, &b, T);
        let inter = ogeom_bool::common(&mut model, &a, &b, T);
        match (union, inter) {
            (Ok(u), Ok(i)) => {
                let (vu, vi) = (volume(&model, &u.shape), volume(&model, &i.shape));
                if ((va + vb) - (vu + vi)).abs() > w * 1e-2 {
                    failed.push(format!(
                        "width {w:e}: {va} + {vb} against {vu} + {vi}, off by {:e}",
                        (va + vb) - (vu + vi)
                    ));
                }
            }
            (u, i) => {
                let refused = |r: &Result<_, ogeom_core::OgeomError>| {
                    r.as_ref().err().is_some_and(|e| named(&e.to_string()))
                };
                let unnamed = |r: &Result<_, ogeom_core::OgeomError>| r.is_err() && !refused(r);
                if w >= KEPT_FROM || unnamed(&u) || unnamed(&i) {
                    failed.push(format!(
                        "width {w:e}: fuse {:?}, common {:?}",
                        u.map(|_| ()),
                        i.map(|_| ())
                    ));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Each operation on `a` and `b` both ways round, against the volumes of
/// `a`, `b` and what they share, read at `deflection`, and where given,
/// the areas of the fuse, the common and the cuts either way, to within
/// what moving a surface a hundredth of the layer moves them: what fails.
/// A refusal is taken for a layer thinner than [`KEPT_FROM`].
fn both_ways(
    model: &mut Model,
    (a, b): (&Shape, &Shape),
    (w, layer): (f64, f64),
    v: &Volumes,
    areas: Option<[f64; 4]>,
    deflection: Deflection,
) -> Vec<String> {
    let mut failed = Vec::new();
    let areas = areas.map_or([None; 4], |a| a.map(Some));
    for ((name, made, want), area) in [
        (
            "fuse",
            ogeom_bool::fuse(model, a, b, T),
            v.a + v.b - v.common,
        ),
        ("common", ogeom_bool::common(model, a, b, T), v.common),
        ("cut", ogeom_bool::cut(model, a, b, T), v.a - v.common),
        (
            "cut swapped",
            ogeom_bool::cut(model, b, a, T),
            v.b - v.common,
        ),
    ]
    .into_iter()
    .zip(areas)
    {
        let built = match made {
            Ok(built) => built,
            Err(e) if w < KEPT_FROM && named(&e.to_string()) => continue,
            Err(e) => {
                failed.push(format!("width {w:e}: {name}: {e}"));
                continue;
            }
        };
        let diagnosis = check(model, &built.shape, T).unwrap();
        let got = volume_properties(model, &built.shape, deflection, T).map_or(0.0, |p| p.mass);
        if !diagnosis.is_valid() {
            failed.push(format!("width {w:e}: {name}: invalid: {diagnosis}"));
        } else if (got - want).abs() > w * 1e-2 + if w <= SUMMED { layer } else { 0.0 } {
            failed.push(format!(
                "width {w:e}: {name}: a volume of {got:.12e}, where {want:.12e} is exact"
            ));
        } else if let Some(area) = area.filter(|_| w > SUMMED) {
            let measured = surface_properties(model, &built.shape, Deflection::default(), T)
                .map_or(0.0, |p| p.mass);
            if (measured - area).abs() > area * w * 1e-2 {
                failed.push(format!(
                    "width {w:e}: {name}: an area of {measured:.12e}, where {area:.12e} is exact"
                ));
            }
        }
    }
    failed
}

#[test]
fn a_slab_of_a_spline_box_is_kept_by_the_fuse() {
    // A unit box made of spline faces, and a box two on a side covering
    // all of it but a slab `w` thick along its face x = 0: the fuse is the
    // big box and the slab. The slab's side faces are strips `w` wide on
    // spline patches, which a run at a wider confusion folds into the big
    // box's edges.
    let mut failed = Vec::new();
    for w in [4e-6, 1e-5] {
        for swap in [false, true] {
            let mut model = Model::new();
            let unit = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T)
                .unwrap()
                .shape;
            let a = to_nurbs(&mut model, &unit, T).unwrap().shape;
            let at = Frame::new(Point::new(w, -0.5, -0.5), Direction::Z, Direction::X, T).unwrap();
            let b = make_box(&mut model, at, (2.0, 2.0, 2.0), T).unwrap().shape;
            let (a, b) = if swap { (b, a) } else { (a, b) };
            let want = 8.0 + w;
            match ogeom_bool::fuse(&mut model, &a, &b, T) {
                Ok(built) => {
                    let diagnosis = check(&model, &built.shape, T).unwrap();
                    let got = volume_properties(&model, &built.shape, Deflection::default(), T)
                        .map_or(0.0, |p| p.mass);
                    if !diagnosis.is_valid() || (got - want).abs() > w * 1e-2 {
                        failed.push(format!(
                            "width {w:e}, swapped {swap}: {got:.12e} where {want:.12e} is exact: {diagnosis}"
                        ));
                    }
                }
                Err(e) => failed.push(format!("width {w:e}, swapped {swap}: {e}")),
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_shell_between_two_coaxial_tori_is_kept_and_measured_at_every_width() {
    // Tori of major radius two and minor radii a half and a half plus
    // `w`: the wider less the narrower is a shell `w` thick, a solid with
    // a void, measured in closed form whatever edges its faces are cut
    // along.
    let pi = core::f64::consts::PI;
    let mut failed = Vec::new();
    for w in [4e-7, 1e-6, 4e-6, 1e-5, 1e-4] {
        let mut model = Model::new();
        let outer = make_torus(&mut model, Frame::WORLD, 2.0, 0.5 + w, T)
            .unwrap()
            .shape;
        let inner = make_torus(&mut model, Frame::WORLD, 2.0, 0.5, T)
            .unwrap()
            .shape;
        let torus = |r: f64| 2.0 * pi * pi * 2.0 * r * r;
        let v = Volumes {
            a: torus(0.5 + w),
            b: torus(0.5),
            common: torus(0.5),
        };
        failed.extend(both_ways(
            &mut model,
            (&outer, &inner),
            (w, v.a - v.b),
            &v,
            None,
            Deflection::default(),
        ));
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_shell_between_two_coaxial_cylinders_is_kept_at_every_width() {
    // Drums two and two plus `w` in radius, four high, their ends in the
    // same planes: the wider less the narrower is a tube `w` thick.
    let pi = core::f64::consts::PI;
    let mut failed = Vec::new();
    for w in WIDTHS {
        let mut model = Model::new();
        let a = make_cylinder(&mut model, Frame::WORLD, 2.0, 4.0, T)
            .unwrap()
            .shape;
        let b = make_cylinder(&mut model, Frame::WORLD, 2.0 + w, 4.0, T)
            .unwrap()
            .shape;
        let volumes = Volumes {
            a: pi * 16.0,
            b: pi * (2.0 + w) * (2.0 + w) * 4.0,
            common: pi * 16.0,
        };
        failed.extend(both_ways(
            &mut model,
            (&a, &b),
            (w, pi * ((2.0 + w) * (2.0 + w) - 4.0) * 4.0),
            &volumes,
            None,
            Deflection::default(),
        ));
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_box_shaving_a_ball_s_pole_leaves_the_cap_or_refuses_by_name() {
    // A unit ball and a box 4 by 4 by 1 whose floor stands `h` under the
    // ball's pole: what they share is the cap, bounded by the ball's cap,
    // of area 2 pi r h, and the disc on the floor, of area pi (2 r h - h^2).
    // A ten-thousandth of the ball's area and less, read against its own,
    // which no unit-area window would tell from nothing, nor from the whole
    // ball. The area, not the volume: the volume of a cap this small moved
    // out to 1e4 or more reads a third short where its area is exact. The
    // cap 1e-6 and 1e-5 high may be refused by the name for a pole beside
    // the other operand; nothing else may.
    let pi = core::f64::consts::PI;
    let mut failed = Vec::new();
    for place in placements() {
        for h in [1e-6, 1e-5, 1e-4] {
            let local = h / place.scale;
            let r = place.scale;
            let want = 2.0 * pi * r * h + pi * (2.0 * r * h - h * h);
            for swap in [false, true] {
                let mut model = Model::new();
                let block = place.block(&mut model, (-2.0, -2.0, 1.0 - local), (4.0, 4.0, 1.0));
                let at = Frame::new(
                    place.point((0.0, 0.0, 0.0)),
                    place.frame.z(),
                    place.frame.x(),
                    T,
                )
                .unwrap();
                let ball = make_sphere(&mut model, at, r, T).unwrap().shape;
                let (a, b) = if swap {
                    (&ball, &block)
                } else {
                    (&block, &ball)
                };
                let what = match ogeom_bool::common(&mut model, a, b, T) {
                    Err(e)
                        if h <= 1e-5
                            && e.to_string().contains("a ball's pole stands on or beside") =>
                    {
                        Ok(())
                    }
                    Err(e) => Err(format!("refused: {e}")),
                    Ok(built) => {
                        let diagnosis = check(&model, &built.shape, T).unwrap();
                        let chord = Deflection::with_chord(1e-4 * r).unwrap();
                        let got = surface_properties(&model, &built.shape, chord, T)
                            .map_or(0.0, |p| p.mass);
                        if !diagnosis.is_valid() {
                            Err(format!("invalid, of area {got:.12e}: {diagnosis}"))
                        } else if (got - want).abs() > 1e-3 * want {
                            Err(format!("an area of {got:.12e}, where {want:.12e} is exact"))
                        } else {
                            Ok(())
                        }
                    }
                };
                if let Err(e) = what {
                    failed.push(format!("{}, cap {h:e}, swapped {swap}: {e}", place.name));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_ball_dipping_into_a_loose_box_by_what_it_states_is_kept_whole() {
    // A unit box whose every face, edge and vertex states `loose`, as an
    // imported part's do, and a ball of radius 0.3 over its top face
    // dipping into it by `loose`. What the box states holds the dip, so
    // the cap of the ball inside the box may be read as a touch and go,
    // and nothing else may: the fuse holds the ball, the ball less the box
    // is the ball less at most its cap, their common at most the cap. Or
    // the boolean refuses by name. In the world frame, turned and moved
    // far off, and at a tenth the size turned and moved off, where the
    // ball's one piece is read at a probe at its pole, beside the box's top
    // face, and its common with the box was the whole ball.
    let pi = core::f64::consts::PI;
    let n = |x: f64, y: f64, z: f64| Direction::from_coords(x, y, z, T).unwrap();
    let mut places: Vec<_> = placements()
        .into_iter()
        .filter(|place| ["world", "turned and far"].contains(&place.name))
        .collect();
    places.push(Placement {
        name: "a tenth, turned and moved",
        frame: Frame::new(
            Point::new(0.1, 0.2, 0.3),
            n(-1.0, 1.0, 2.0),
            n(1.0, 1.0, 0.0),
            T,
        )
        .unwrap(),
        scale: 0.1,
    });
    let mut failed = Vec::new();
    for place in places {
        let looses: &[f64] = if place.scale == 0.1 {
            &[3e-6, 1e-5, 3e-5]
        } else {
            &[3e-6, 3e-5]
        };
        for &loose in looses {
            let s = place.scale;
            let r = 0.3 * s;
            let cap = pi * loose * loose * (3.0 * r - loose) / 3.0;
            let (bx, ball) = (s * s * s, 4.0 / 3.0 * pi * r * r * r);
            for (op, swap) in [
                ("fuse", false),
                ("common", false),
                ("cut", false),
                ("cut", true),
            ] {
                let mut model = Model::new();
                let block = place.block(&mut model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
                for kind in [ShapeType::Face, ShapeType::Edge, ShapeType::Vertex] {
                    for sub in explore_unique(&model, &block, kind).unwrap() {
                        model
                            .widen(&sub, ogeom_core::Tolerance::new_in(loose, T).unwrap())
                            .unwrap();
                    }
                }
                let at = Frame::new(
                    place.point((0.5, 0.5, 1.3 - loose / s)),
                    place.frame.z(),
                    place.frame.x(),
                    T,
                )
                .unwrap();
                let sphere = make_sphere(&mut model, at, r, T).unwrap().shape;
                let (a, b) = if swap {
                    (&sphere, &block)
                } else {
                    (&block, &sphere)
                };
                // The volume with the cap counted once, and with it gone.
                let (with, without) = match (op, swap) {
                    ("fuse", _) => (bx + ball - cap, bx + ball),
                    ("common", _) => (cap, 0.0),
                    (_, false) => (bx - cap, bx),
                    (_, true) => (ball - cap, ball),
                };
                let made = match op {
                    "fuse" => ogeom_bool::fuse(&mut model, a, b, T),
                    "common" => ogeom_bool::common(&mut model, a, b, T),
                    _ => ogeom_bool::cut(&mut model, a, b, T),
                };
                let what = match made {
                    Err(e)
                        if named(&e.to_string())
                            || e.to_string().contains("a ball's pole stands on or beside") =>
                    {
                        Ok(())
                    }
                    Err(e) => Err(format!("refused: {e}")),
                    Ok(built) => {
                        let diagnosis = check(&model, &built.shape, T).unwrap();
                        // Measured off a mesh, which moved far off reads
                        // the ball's trimmed face to 2e-5 of the volume:
                        // the cap is far below that, the ball is not.
                        let chord = Deflection::with_chord(1e-3 * r).unwrap();
                        let got = volume_properties(&model, &built.shape, chord, T)
                            .map_or(0.0, |p| p.mass);
                        let slack = 5e-5 * (bx + ball);
                        if !diagnosis.is_valid() {
                            Err(format!("invalid, of volume {got:.12e}: {diagnosis}"))
                        } else if got < with.min(without) - slack || got > with.max(without) + slack
                        {
                            Err(format!(
                                "a volume of {got:.12e}, where {with:.12e} is exact"
                            ))
                        } else {
                            Ok(())
                        }
                    }
                };
                if let Err(e) = what {
                    failed.push(format!(
                        "{}, loose {loose:e}, {op} swapped {swap}: {e}",
                        place.name
                    ));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_box_a_hair_inside_another_s_void_is_kept_in_their_fuse() {
    // A box 3 on a side less the unit box at (1, 1, 1), and a box standing
    // `e` inside that void from each of its walls: their union is both, of
    // volume 26 + (1 - 2 e)^3. A gap within what the faces state may be
    // filled, which leaves 27; the inner box must not be lost, which leaves
    // 26. The fuse is exact to within the gap's volume, or refused by name.
    let mut failed = Vec::new();
    for place in placements() {
        for e in [1e-7, 1e-6] {
            let local = e / place.scale;
            let want = place.volume(26.0 + (1.0 - 2.0 * local).powi(3));
            let slack = place.volume(6.0 * local);
            for swap in [false, true] {
                let mut model = Model::new();
                let outer = place.block(&mut model, (0.0, 0.0, 0.0), (3.0, 3.0, 3.0));
                let hole = place.block(&mut model, (1.0, 1.0, 1.0), (1.0, 1.0, 1.0));
                let holed = ogeom_bool::cut(&mut model, &outer, &hole, T).unwrap().shape;
                let side = 1.0 - 2.0 * local;
                let inner = place.block(
                    &mut model,
                    (1.0 + local, 1.0 + local, 1.0 + local),
                    (side, side, side),
                );
                let (a, b) = if swap {
                    (&inner, &holed)
                } else {
                    (&holed, &inner)
                };
                let what = match ogeom_bool::fuse(&mut model, a, b, T) {
                    Err(why) if named(&why.to_string()) => Ok(()),
                    Err(why) => Err(format!("refused: {why}")),
                    Ok(built) => {
                        let diagnosis = check(&model, &built.shape, T).unwrap();
                        let got = volume_properties(&model, &built.shape, Deflection::default(), T)
                            .map_or(0.0, |p| p.mass);
                        if !diagnosis.is_valid() {
                            Err(format!("invalid, of volume {got:.12e}: {diagnosis}"))
                        } else if (got - want).abs() > slack {
                            Err(format!(
                                "a volume of {got:.12e}, where {want:.12e} is exact"
                            ))
                        } else {
                            Ok(())
                        }
                    }
                };
                if let Err(why) = what {
                    failed.push(format!("{}, gap {e:e}, swapped {swap}: {why}", place.name));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_shell_between_two_concentric_spheres_is_kept_at_every_width() {
    // Balls one and one plus `w` in radius about one centre: the larger
    // less the smaller is a shell `w` thick. Its volume is read at a chord
    // of 1e-4, within a thousandth of the shell's.
    let pi = core::f64::consts::PI;
    let mut failed = Vec::new();
    for w in WIDTHS {
        let mut model = Model::new();
        let a = make_sphere(&mut model, Frame::WORLD, 1.0, T).unwrap().shape;
        let b = make_sphere(&mut model, Frame::WORLD, 1.0 + w, T)
            .unwrap()
            .shape;
        let volumes = Volumes {
            a: 4.0 / 3.0 * pi,
            b: 4.0 / 3.0 * pi * (1.0 + w).powi(3),
            common: 4.0 / 3.0 * pi,
        };
        let (small, large) = (4.0 * pi, 4.0 * pi * (1.0 + w).powi(2));
        let areas = [large, small, 0.0, small + large];
        let chord = Deflection::with_chord(1e-4).unwrap();
        failed.extend(both_ways(
            &mut model,
            (&a, &b),
            (w, 4.0 / 3.0 * pi * ((1.0 + w).powi(3) - 1.0)),
            &volumes,
            Some(areas),
            chord,
        ));
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_wedge_running_to_nothing_is_kept_at_every_angle() {
    // A unit block, and a box standing on its face x = 1 turned about the
    // face's top edge by `w`, either way: one way its face dips into the
    // block by `w` at the bottom, and they share a wedge of volume `w / 2`;
    // the other way it parts from the block by as much, and they share
    // nothing.
    let mut failed = Vec::new();
    for w in WIDTHS {
        for into in [true, false] {
            let mut model = Model::new();
            let a = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T)
                .unwrap()
                .shape;
            let at =
                Frame::new(Point::new(1.0, -1.0, -1.0), Direction::Z, Direction::X, T).unwrap();
            let b = make_box(&mut model, at, (2.0, 3.0, 2.0), T).unwrap().shape;
            let axis = Axis {
                location: Point::new(1.0, 0.0, 1.0),
                direction: Direction::Y,
            };
            let turn = Transform::rotation(axis, if into { w } else { -w });
            let b = transformed(&mut model, &b, turn).unwrap().shape;
            let volumes = Volumes {
                a: 1.0,
                b: 12.0,
                common: if into { w / 2.0 } else { 0.0 },
            };
            failed.extend(
                both_ways(
                    &mut model,
                    (&a, &b),
                    (w, w / 2.0),
                    &volumes,
                    None,
                    Deflection::default(),
                )
                .into_iter()
                .map(|e| format!("{}: {e}", if into { "into" } else { "apart" })),
            );
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Each operation on the two solids `make` builds at width `w`, either
/// first, at every placement: what fails. Every operation must build a
/// valid result within `layer(w)` of the closed-form volume, the layer
/// lying within what the faces either side of it state together.
fn never_refused(
    w: f64,
    make: impl Fn(&mut Model, &Placement, f64) -> (Shape, Shape),
    volumes: impl Fn(f64) -> Volumes,
    layer: impl Fn(f64) -> f64,
    far: &[(&str, bool, f64)],
) -> Vec<String> {
    let mut failed = Vec::new();
    for place in placements() {
        let local = w / place.scale;
        let v = volumes(local);
        for swap in [false, true] {
            for name in ["fuse", "common", "cut"] {
                let mut model = Model::new();
                let (a, b) = make(&mut model, &place, local);
                let (a, b) = if swap { (b, a) } else { (a, b) };
                let made = match name {
                    "fuse" => ogeom_bool::fuse(&mut model, &a, &b, T),
                    "common" => ogeom_bool::common(&mut model, &a, &b, T),
                    _ => ogeom_bool::cut(&mut model, &a, &b, T),
                };
                let want = place.volume(match name {
                    "fuse" => v.a + v.b - v.common,
                    "common" => v.common,
                    _ if swap => v.b - v.common,
                    _ => v.a - v.common,
                });
                let within = place.volume(layer(local)) * (1.0 + 1e-6) + want.abs() * 1e-12;
                // The volume recorded for this case turned and far, which it
                // must still give there.
                let recorded = far
                    .iter()
                    .find(|&&(op, turn, _)| place.far() && op == name && turn == swap)
                    .map(|&(.., v)| v);
                let what = match made {
                    Err(e) => Err(e.to_string()),
                    Ok(built) => {
                        let diagnosis = check(&model, &built.shape, T).unwrap();
                        let got = volume_properties(&model, &built.shape, Deflection::default(), T)
                            .map_or(0.0, |p| p.mass);
                        if !diagnosis.is_valid() {
                            Err(format!("invalid: {diagnosis}"))
                        } else if let Some(v) = recorded {
                            if (got - v).abs() > within {
                                Err(format!(
                                    "the outcome recorded for it no longer occurs: a volume of \
                                     {got:.12e}, where {v:.12e} is recorded"
                                ))
                            } else {
                                Ok(())
                            }
                        } else if (got - want).abs() > within {
                            Err(format!(
                                "a volume of {got:.12e}, where {want:.12e} is exact"
                            ))
                        } else {
                            Ok(())
                        }
                    }
                };
                if let Err(e) = what {
                    failed.push(format!(
                        "{}, width {w:e}, swapped {swap}: {name}: {e}",
                        place.name
                    ));
                }
            }
        }
    }
    failed
}

#[test]
fn a_box_tilted_into_another_s_face_is_cut_out_or_refused_in_either_order() {
    // A unit block, and a box 0.5 on a side standing inside its top face,
    // turned about its own bottom edge on y = 0.25 so that the far bottom
    // edge dips `w` into the block: the bottom face leans by `2 w` and the
    // two share a wedge 0.5 long, of volume `w / 8`, `w` thick at one end
    // and nothing at the other. A dip of 4e-7 is still not cut out in
    // some placements, in one order or the other.
    let failed = every_way_in(
        placements(),
        &[4e-7, 1e-6, 4e-6, 1e-5, 1e-4],
        |_, _| false,
        |model, place, w| {
            let a = place.block(model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
            let b = place.block(model, (0.25, 0.25, 1.0), (0.5, 0.5, 0.5));
            let axis = Axis {
                location: place.point((0.25, 0.25, 1.0)),
                direction: place.frame.x(),
            };
            let turn = Transform::rotation(axis, -(2.0 * w).atan());
            (a, transformed(model, &b, turn).unwrap().shape)
        },
        |w| Volumes {
            a: 1.0,
            b: 0.125,
            common: w / 8.0,
        },
        |w| w / 8.0,
        |place, w, _, name, swap| {
            let far: &[(f64, &str, bool, Known)] = &[
                (4e-7, "cut", false, Known::Volume(0.999_999_999_858_4)),
                (4e-7, "fuse", true, Known::Volume(1.124_999_883_316)),
                (4e-7, "cut", true, Known::Volume(0.125_000_000_031_6)),
                (1e-6, "cut", false, Known::Volume(0.999_999_999_937_4)),
                (1e-6, "fuse", true, Known::Volume(1.124_999_666_661)),
                (1e-6, "cut", true, Known::Volume(0.125_000_000_034)),
                (4e-6, "fuse", false, Known::Volume(1.124_999_317_709)),
                (4e-6, "common", false, Known::Refused(UNBUILT)),
                (4e-6, "cut", false, Known::Volume(0.999_999_756_919_5)),
            ];
            match (place.name, swap) {
                _ if place.far() => far
                    .iter()
                    .filter(|(at, op, turn, _)| *at == w && *op == name && *turn == swap)
                    .map(|(.., k)| match k {
                        Known::Volume(v) => Known::Volume(*v),
                        Known::Refused(m) => Known::Refused(m),
                    })
                    .collect(),
                ("turned", false) | ("a tenth", true) | ("ten times", _)
                    if name == "cut" && w < 1e-6 =>
                {
                    vec![Known::Volume(if swap { 0.125 } else { 1.0 })]
                }
                _ => Vec::new(),
            }
        },
    );
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_layer_within_what_its_faces_state_together_is_never_refused() {
    // Two faces each stating the confusion distance are one surface within
    // twice that: a layer no thicker between them may go whole, and the
    // boolean answers. Boxes overlapping by `w` and stacked on each other,
    // a block less a box leaving a slab `w` on one side, a drum dipping
    // `w` into a block's face, and a spline drum a block shaves `w` off.
    let pi = core::f64::consts::PI;
    // The circular segment `h` deep of a circle of radius `r`.
    let segment =
        |r: f64, h: f64| r * r * ((r - h) / r).acos() - (r - h) * (2.0 * r * h - h * h).sqrt();
    let mut failed = Vec::new();
    for w in [1.1e-7, 1.5e-7, SUMMED] {
        // What the stacked boxes, the slab and the spline drum give turned
        // and far, at each width.
        let (stacked, slab) = match w {
            1.1e-7 => ((1.249_999_963_322, 0.250_000_027_531_7), 8.000_000_256_502),
            1.5e-7 => ((1.249_999_950_007, 0.250_000_037_511_3), 8.000_000_349_768),
            _ => ((1.249_999_933_355, 0.250_000_050_006_6), 8.000_000_466_631),
        };
        failed.extend(never_refused(
            w,
            |model, place, w| {
                (
                    place.block(model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0)),
                    place.block(model, (1.0 - w, 0.0, 0.0), (1.0, 1.0, 1.0)),
                )
            },
            |w| Volumes {
                a: 1.0,
                b: 1.0,
                common: w,
            },
            |w| w,
            &[],
        ));
        failed.extend(never_refused(
            w,
            |model, place, w| {
                (
                    place.block(model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0)),
                    place.block(model, (0.25, 0.25, 1.0 - w), (0.5, 0.5, 1.0 + w)),
                )
            },
            |w| Volumes {
                a: 1.0,
                b: 0.25 * (1.0 + w),
                common: 0.25 * w,
            },
            |w| 0.25 * w,
            &[("fuse", true, stacked.0), ("cut", true, stacked.1)],
        ));
        failed.extend(never_refused(
            w,
            |model, place, w| {
                (
                    place.block(model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0)),
                    place.block(model, (w, -0.5, -0.5), (2.0, 2.0, 2.0)),
                )
            },
            |w| Volumes {
                a: 1.0,
                b: 8.0,
                common: 1.0 - w,
            },
            |w| w,
            &[("fuse", false, slab)],
        ));
        let r = 0.3;
        failed.extend(never_refused(
            w,
            |model, place, w| {
                let at = Frame::new(
                    place.point((0.5, 1.0 + r - w, -0.5)),
                    place.frame.z(),
                    place.frame.x(),
                    T,
                )
                .unwrap();
                let s = place.scale;
                (
                    place.block(model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0)),
                    make_cylinder(model, at, r * s, 2.0 * s, T).unwrap().shape,
                )
            },
            |w| Volumes {
                a: 1.0,
                b: pi * r * r * 2.0,
                common: segment(r, w),
            },
            |w| segment(r, w),
            &[],
        ));
        failed.extend(never_refused(
            w,
            |model, place, w| {
                let at = Frame::new(
                    place.point((0.0, 0.0, 0.0)),
                    place.frame.z(),
                    place.frame.x(),
                    T,
                )
                .unwrap();
                let s = place.scale;
                let drum = make_cylinder(model, at, s, 2.0 * s, T).unwrap().shape;
                (
                    to_nurbs(model, &drum, T).unwrap().shape,
                    place.block(model, (1.0 - w, -2.0, -1.0), (2.0, 4.0, 4.0)),
                )
            },
            |w| Volumes {
                a: 2.0 * pi,
                b: 32.0,
                common: 2.0 * segment(1.0, w),
            },
            |w| 2.0 * segment(1.0, w),
            &[
                ("fuse", false, 38.283_185_035_45),
                ("cut", false, 6.283_185_035_601),
                ("fuse", true, 38.283_185_035_45),
            ],
        ));
    }
    assert!(failed.is_empty(), "{} failed: {failed:#?}", failed.len());
}

#[test]
fn a_block_standing_a_micron_off_another_stays_whole_at_every_placement() {
    // A block 6e-3 by 6e-3 by 2e-2, and a second 4e-6 thick, 2e-3 wide and
    // as tall, standing 1e-6 clear of the first's face, both turned 0.3
    // about the upright, tilted to the normal (0.2, -0.3, 1), both or
    // neither, at the origin and moved to (1e3, -2e3, 500) and (1e5, 1e5,
    // -1e5). They share no volume: the fuse is both blocks, either first,
    // and each less the other is itself.
    let k = 1e-2;
    let (va, vb) = (0.6 * 0.6 * 2.0 * k * k * k, 0.0004 * 0.2 * 2.0 * k * k * k);
    let mut failed = Vec::new();
    for at in [
        Point::ORIGIN,
        Point::new(1e3, -2e3, 500.0),
        Point::new(1e5, 1e5, -1e5),
    ] {
        for (turn, tilt) in [(false, false), (true, false), (false, true), (true, true)] {
            let z = if tilt {
                Direction::from_coords(0.2, -0.3, 1.0, T).unwrap()
            } else {
                Direction::Z
            };
            let x = if tilt {
                Direction::from_coords(1.0, 0.0, -0.2, T).unwrap()
            } else {
                Direction::X
            };
            let base = Frame::new(at, z, x, T).unwrap();
            let frame = if turn {
                transform_frame(&base, Transform::rotation(Axis::new(at, z), 0.3))
            } else {
                base
            };
            let block = |model: &mut Model, corner: (f64, f64, f64), size: (f64, f64, f64)| {
                let o = frame.to_world(Point::new(corner.0 * k, corner.1 * k, corner.2 * k));
                let f = Frame::new(o, frame.z(), frame.x(), T).unwrap();
                make_box(model, f, (size.0 * k, size.1 * k, size.2 * k), T)
                    .unwrap()
                    .shape
            };
            for (name, swap) in [
                ("fuse", false),
                ("fuse", true),
                ("cut", false),
                ("cut", true),
            ] {
                let mut model = Model::new();
                let a = block(&mut model, (0.2, -0.3, -1.0), (0.6, 0.6, 2.0));
                let b = block(&mut model, (0.1995, -0.1, -1.0), (0.0004, 0.2, 2.0));
                let (a, b, want) = match (name, swap) {
                    ("fuse", _) => (a, b, va + vb),
                    (_, false) => (a, b, va),
                    _ => (b, a, vb),
                };
                let (a, b) = if swap && name == "fuse" {
                    (b, a)
                } else {
                    (a, b)
                };
                let made = if name == "fuse" {
                    ogeom_bool::fuse(&mut model, &a, &b, T)
                } else {
                    ogeom_bool::cut(&mut model, &a, &b, T)
                };
                let what = match made {
                    Err(e) => format!("refused: {e}"),
                    Ok(built) => {
                        let diagnosis = check(&model, &built.shape, T).unwrap();
                        let got = volume_properties(&model, &built.shape, Deflection::default(), T)
                            .map_or(0.0, |p| p.mass);
                        if !diagnosis.is_valid() {
                            format!("invalid: {diagnosis}")
                        } else if (got - want).abs() > vb * 1e-2 {
                            format!("a volume of {got:.12e}, where {want:.12e} is exact")
                        } else {
                            continue;
                        }
                    }
                };
                failed.push(format!(
                    "at {at:?}, turned {turn}, tilted {tilt}: {name}, swapped {swap}: {what}"
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{} failed: {failed:#?}", failed.len());
}

/// `frame` carried by `t`.
fn transform_frame(frame: &Frame, t: Transform) -> Frame {
    let z = t.apply_vector(frame.z().into());
    let x = t.apply_vector(frame.x().into());
    Frame::new(
        t.apply(frame.origin()),
        Direction::new(z, T).unwrap(),
        Direction::new(x, T).unwrap(),
        T,
    )
    .unwrap()
}

impl Placement {
    /// The square face through the four `corners`, in the case's lengths.
    fn square(&self, model: &mut Model, corners: [(f64, f64, f64); 4]) -> Shape {
        let corners = corners.map(|c| self.point(c));
        let wire = make_polygon(model, &corners, true, T).unwrap().shape;
        let plane = Plane::through_points(corners[0], corners[1], corners[2], T).unwrap();
        make_face(model, PlaneSurface::new(plane).into(), &[wire], T)
            .unwrap()
            .shape
    }

    /// An area in the case's own lengths, at this placement's scale.
    fn area(&self, a: f64) -> f64 {
        a * self.scale.powi(2)
    }
}

/// The area of `shape`'s faces, and how many there are.
fn faces_and_area(model: &Model, shape: &Shape) -> (usize, f64) {
    let faces = ogeom_topo::explore_unique(model, shape, ogeom_topo::ShapeType::Face).unwrap();
    let area = surface_properties(model, shape, Deflection::default(), T).map_or(0.0, |p| p.mass);
    (faces.len(), area)
}

#[test]
fn a_sheet_a_layer_off_a_solid_s_face_is_trimmed_on_its_side() {
    // A square sheet two on a side over a unit block, `w` under its top
    // face or `w` over it: the common holds the unit square under the face
    // and nothing over it, and the cut the rest. A layer within what the
    // faces state together may go either way; a thicker one never.
    let mut failed = Vec::new();
    for place in placements() {
        for w in WIDTHS {
            let local = w / place.scale;
            for under in [true, false] {
                let z = if under { 1.0 - local } else { 1.0 + local };
                for inside in [true, false] {
                    let mut model = Model::new();
                    let block = place.block(&mut model, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
                    let sheet = place.square(
                        &mut model,
                        [
                            (-0.5, -0.5, z),
                            (1.5, -0.5, z),
                            (1.5, 1.5, z),
                            (-0.5, 1.5, z),
                        ],
                    );
                    let made = if inside {
                        ogeom_bool::common(&mut model, &sheet, &block, T)
                    } else {
                        ogeom_bool::cut(&mut model, &sheet, &block, T)
                    };
                    let held = if under { 1.0 } else { 0.0 };
                    let want = place.area(if inside { held } else { 4.0 - held });
                    let other = place.area(if inside { 1.0 - held } else { 3.0 + held });
                    let what = format!(
                        "{}, width {w:e}, {}, {}",
                        place.name,
                        if under { "under" } else { "over" },
                        if inside { "common" } else { "cut" }
                    );
                    match made {
                        Ok(built) => {
                            let (_, area) = faces_and_area(&model, &built.shape);
                            let near = |a: f64| (area - a).abs() < place.area(1e-8);
                            if !(near(want) || w <= SUMMED && near(other)) {
                                failed.push(format!(
                                    "{what}: an area of {area:.12e}, where {want:.12e} is exact"
                                ));
                            }
                        }
                        Err(e) if w < KEPT_FROM && named(&e.to_string()) => {}
                        Err(e) => failed.push(format!("{what}: {e}")),
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_sheet_split_a_layer_from_its_edge_keeps_the_strip() {
    // The unit square split by an upright sheet `w` in from its edge
    // x = 1: two faces, of 1 - w and w. A strip within what the two edges
    // state together may go whole into its neighbour. One from 1e-6 to
    // 1e-5 wide is still dropped or goes whole into its neighbour,
    // leaving one face.
    let mut failed = Vec::new();
    for place in placements() {
        for w in WIDTHS {
            let local = w / place.scale;
            let mut model = Model::new();
            let sheet = place.square(
                &mut model,
                [
                    (0.0, 0.0, 0.0),
                    (1.0, 0.0, 0.0),
                    (1.0, 1.0, 0.0),
                    (0.0, 1.0, 0.0),
                ],
            );
            let x = 1.0 - local;
            let by = place.square(
                &mut model,
                [
                    (x, -1.0, -1.0),
                    (x, 2.0, -1.0),
                    (x, 2.0, 1.0),
                    (x, -1.0, 1.0),
                ],
            );
            let what = format!("{}, width {w:e}", place.name);
            match ogeom_bool::split_sheet(&mut model, &sheet, &by, T) {
                Ok(built) => {
                    let (count, area) = faces_and_area(&model, &built.shape);
                    let faces = ogeom_topo::explore_unique(
                        &model,
                        &built.shape,
                        ogeom_topo::ShapeType::Face,
                    )
                    .unwrap();
                    let strip = faces
                        .iter()
                        .map(|f| {
                            surface_properties(&model, f, Deflection::default(), T)
                                .map_or(0.0, |p| p.mass)
                        })
                        .fold(f64::INFINITY, f64::min);
                    let near = |a: f64| (area - place.area(a)).abs() <= place.area(1e-8);
                    let recorded = (SUMMED..2e-5).contains(&w)
                        && count == 1
                        && (near(1.0 - local) || near(1.0));
                    if recorded {
                        // The strip lost, as recorded above.
                    } else if (area - place.area(1.0)).abs() > place.area(1e-8) {
                        failed.push(format!("{what}: an area of {area:.12e}"));
                    } else if !(count == 2
                        && (strip - place.area(local)).abs() < place.area(local * 1e-3)
                        || w <= SUMMED && count == 1)
                    {
                        failed.push(format!("{what}: {count} faces, the least of {strip:.6e}"));
                    }
                }
                Err(e) if w < KEPT_FROM && named(&e.to_string()) => {}
                Err(e) => failed.push(format!("{what}: {e}")),
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_kept_slot_s_walls_trace_to_the_tool_s_faces() {
    // The block less the slot of the first test, from the thinnest width
    // every operation builds: each of the slot box's four side walls
    // becomes one face of the result, of its own area, and so does each
    // of the block's six faces, its top and bottom holed by the slot. No
    // face of the result comes from nowhere.
    let mut failed = Vec::new();
    // Turned and far the cut is refused at some widths and the walls come
    // out a few billionths off their areas, as on main; the slot's volume
    // test records what it gives there.
    for place in placements().into_iter().filter(|place| !place.far()) {
        for w in WIDTHS.into_iter().filter(|&w| w >= KEPT_FROM) {
            let local = w / place.scale;
            let mut model = Model::new();
            let block = place.block(&mut model, (0.2, -0.3, -1.0), (0.6, 0.6, 2.0));
            let slot = place.block(&mut model, (0.5, -0.1, -1.0), (local, 0.2, 2.0));
            let what = format!("{}, width {w:e}", place.name);
            let built = match ogeom_bool::cut(&mut model, &block, &slot, T) {
                Ok(built) => built,
                Err(e) => {
                    failed.push(format!("{what}: {e}"));
                    continue;
                }
            };
            let faces = |s: &Shape| {
                ogeom_topo::explore_unique(&model, s, ogeom_topo::ShapeType::Face).unwrap()
            };
            let area = |f: &Shape| {
                surface_properties(&model, f, Deflection::default(), T).map_or(0.0, |p| p.mass)
            };
            let mut traced = Vec::new();
            for (from, input) in [("block", &block), ("slot", &slot)] {
                for face in faces(input) {
                    let images = built.history.trace(&face);
                    let up = ogeom_algo::face_normal(&model, &face, T).unwrap().1;
                    let side = place.frame.vector_to_local(up);
                    let upright = side.z.abs() < 0.5;
                    if from == "slot" && !upright {
                        if !images.is_empty() {
                            failed.push(format!(
                                "{what}: the slot's end traces to {} faces",
                                images.len()
                            ));
                        }
                        continue;
                    }
                    let want = place.area(match (from, upright) {
                        ("block", false) => 0.36 - 0.2 * local,
                        ("block", true) => 1.2,
                        _ if side.x.abs() > 0.5 => 0.4,
                        _ => 2.0 * local,
                    });
                    match images {
                        [image] if (area(image) - want).abs() < place.area(1e-9) => {
                            traced.push(image.clone())
                        }
                        _ => failed.push(format!(
                            "{what}: a face of the {from} of {want:.6e} traces to {:?}",
                            images.iter().map(area).collect::<Vec<_>>()
                        )),
                    }
                }
            }
            let result = faces(&built.shape);
            if result.len() != 10 || result.iter().any(|f| !traced.contains(f)) {
                failed.push(format!(
                    "{what}: {} faces, {} traced",
                    result.len(),
                    traced.len()
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}
