//! A box whose every edge is rounded, and a slab over it whose floor
//! stands a layer under the box's top: what they share is that layer,
//! flat over the top face and running out along the rounds. It is kept
//! exactly or the common is refused by name, never a solid enclosing no
//! volume.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{check, make_box, volume_properties};
use ogeom::core::Tolerances;
use ogeom::math::{Direction, Frame, Point};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The box's side and the radius every edge is rounded to.
const SIDE: f64 = 10.0;
const RADIUS: f64 = 1.0;

/// The names the common may be refused by.
const NAMED: [&str; 3] = [
    "thinner than the boolean builds",
    "welded shut every piece",
    "encloses no volume",
];

/// The volume of the rounded box above `SIDE - depth`, `depth` no more
/// than the radius. At height `RADIUS - u` under the top, `u` from 0 to
/// `RADIUS`, the section is the flat square of side `SIDE - 2 RADIUS`, a
/// strip of width `s` along each of its four sides and a quarter disc of
/// radius `s` at each corner, `s = sqrt(RADIUS^2 - (RADIUS - u)^2)`: of
/// area `f^2 + 4 f s + pi s^2`, `f = SIDE - 2 RADIUS`. Integrated in
/// closed form over `w = RADIUS - u` from `RADIUS - depth` to `RADIUS`,
/// the strips' `acos` taken as `2 asin` of the half chord, so a depth a
/// millionth of the radius keeps its digits.
fn top_layer(depth: f64) -> f64 {
    let (r, f) = (RADIUS, SIDE - 2.0 * RADIUS);
    let a = r - depth;
    // The integral of sqrt(r^2 - w^2) over [a, r]: the circular segment's
    // area over two.
    let angle = 2.0 * (depth / (2.0 * r)).sqrt().asin();
    let strips = (r * r * angle - a * (r * r - a * a).sqrt()) / 2.0;
    // The integral of r^2 - w^2 over [a, r].
    let discs = r * depth * depth - depth * depth * depth / 3.0;
    f * f * depth + 4.0 * f * strips + core::f64::consts::PI * discs
}

#[test]
fn a_slab_a_layer_into_a_rounded_box_s_top_is_kept_or_refused() {
    let n = |x: f64, y: f64, z: f64| Direction::from_coords(x, y, z, T).unwrap();
    let frames = [
        ("world", Frame::WORLD),
        (
            "turned",
            Frame::new(Point::ORIGIN, n(1.0, 2.0, 3.0), n(2.0, -1.0, 0.0), T).unwrap(),
        ),
    ];
    let mut failed = Vec::new();
    for (name, frame) in frames {
        for depth in [1e-6, 1e-5] {
            for swap in [false, true] {
                let mut model = Model::new();
                let block = make_box(&mut model, frame, (SIDE, SIDE, SIDE), T)
                    .unwrap()
                    .shape;
                let edges = explore_unique(&model, &block, ShapeType::Edge).unwrap();
                let rounded = ogeom::fillet::BlendRequest::new()
                    .round(edges, RADIUS)
                    .build(&mut model, &block, T)
                    .unwrap()
                    .shape;
                let at = Frame::new(
                    frame.to_world(Point::new(-1.0, -1.0, SIDE - depth)),
                    frame.z(),
                    frame.x(),
                    T,
                )
                .unwrap();
                let slab = make_box(&mut model, at, (SIDE + 2.0, SIDE + 2.0, 2.0), T)
                    .unwrap()
                    .shape;
                let (a, b) = if swap {
                    (&slab, &rounded)
                } else {
                    (&rounded, &slab)
                };
                let want = top_layer(depth);
                let what = match ogeom::boolean::common(&mut model, a, b, T) {
                    Err(e) if NAMED.iter().any(|named| e.to_string().contains(named)) => Ok(()),
                    Err(e) => Err(format!("refused: {e}")),
                    Ok(built) => {
                        let diagnosis = check(&model, &built.shape, T).unwrap();
                        let got = volume_properties(&model, &built.shape, Deflection::default(), T)
                            .map_or(f64::NAN, |p| p.mass);
                        if !diagnosis.is_valid() {
                            Err(format!("invalid, of volume {got:.12e}: {diagnosis}"))
                        } else if (got - want).abs() > 1e-6 * want {
                            Err(format!(
                                "a volume of {got:.12e}, where {want:.12e} is exact"
                            ))
                        } else {
                            Ok(())
                        }
                    }
                };
                if let Err(e) = what {
                    failed.push(format!("{name}, {depth:e} deep, swapped {swap}: {e}"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}
