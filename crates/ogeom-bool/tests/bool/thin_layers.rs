//! Layers between parallel plane faces, from a few confusion distances to a
//! centimetre thick: a slot through a block, a slab left on one side of a
//! block, a notch a box fills part of, and two blocks standing apart. Each
//! runs in the world, turned about a skew axis, moved out to 1e4, and scaled
//! by ten and by a tenth, with either operand first. Every face states the
//! confusion distance, so a layer thicker than that is material or space of
//! its own: the result is valid and of the closed-form volume, or, for a
//! layer thinner than [`KEPT_FROM`], refused by name. A layer is never lost
//! or welded over part of its extent.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{
    check, make_box, make_cylinder, make_faceted_solid, make_sphere, surface_properties,
    transformed, volume_properties,
};
use ogeom_core::Tolerances;
use ogeom_math::{Axis, Direction, Frame, Point, Transform, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// The layer widths each case runs at.
const WIDTHS: [f64; 8] = [2e-7, 4e-7, 1e-6, 4e-6, 1e-5, 2e-5, 1e-4, 1e-2];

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
    ]
}

impl Placement {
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

/// Each operation on the two solids `make` builds, either first, at every
/// placement and width: what fails, case by case.
fn every_way(
    widths: &[f64],
    left_out: impl Fn(&Placement, f64) -> bool,
    make: impl Fn(&mut Model, &Placement, f64) -> (Shape, Shape),
    volumes: impl Fn(f64) -> Volumes,
) -> Vec<String> {
    let mut failed = Vec::new();
    for place in placements() {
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
                    // A tenth of the thinnest layer's own volume, which a
                    // layer lost or half welded moves the result by.
                    let within = place.volume(local * 1e-2);
                    let what = match made {
                        Err(_) if w < KEPT_FROM => continue,
                        Err(e) => Err(e.to_string()),
                        Ok(built) => {
                            let diagnosis = check(&model, &built.shape, T).unwrap();
                            let got =
                                volume_properties(&model, &built.shape, Deflection::default(), T)
                                    .map_or(0.0, |p| p.mass);
                            if !diagnosis.is_valid() {
                                Err(format!("invalid, of volume {got:.12e}: {diagnosis}"))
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
    }
    failed
}

#[test]
fn a_slot_through_a_block_is_kept_at_every_width() {
    // A block 0.6 by 0.6 by 2 and a slot `w` wide and 0.2 long through its
    // whole height, its top and bottom on the block's. A slot 2e-7 wide
    // is itself a solid `check` reads as enclosing nothing, and turned off
    // the axes, one 4e-6 wide is lost from the cut: both left out.
    let failed = every_way(
        &WIDTHS,
        |place, w| w < 4e-7 || (place.name == "turned" && w == 4e-6),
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
    );
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_slab_on_one_side_of_a_block_is_kept_at_every_width() {
    // A unit block, and a box two on a side covering all of it but a slab
    // `w` thick along its face x = 0. No face of either lies on the
    // other's planes but the box's face across from that one.
    let failed = every_way(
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
    // much of it. A gap thinner than [`KEPT_FROM`] between the box and the
    // floor is welded shut in the fuse: left out.
    let failed = every_way(
        &WIDTHS,
        |_, d| d < KEPT_FROM,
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
            (u, i) if w >= KEPT_FROM => failed.push(format!(
                "width {w:e}: fuse {:?}, common {:?}",
                u.map(|_| ()),
                i.map(|_| ())
            )),
            _ => {}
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
    w: f64,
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
            Err(_) if w < KEPT_FROM => continue,
            Err(e) => {
                failed.push(format!("width {w:e}: {name}: {e}"));
                continue;
            }
        };
        let diagnosis = check(model, &built.shape, T).unwrap();
        let got = volume_properties(model, &built.shape, deflection, T).map_or(0.0, |p| p.mass);
        if !diagnosis.is_valid() {
            failed.push(format!("width {w:e}: {name}: invalid: {diagnosis}"));
        } else if (got - want).abs() > w * 1e-2 {
            failed.push(format!(
                "width {w:e}: {name}: a volume of {got:.12e}, where {want:.12e} is exact"
            ));
        } else if let Some(area) = area {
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
            w,
            &volumes,
            None,
            Deflection::default(),
        ));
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
            w,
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
                    w,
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
