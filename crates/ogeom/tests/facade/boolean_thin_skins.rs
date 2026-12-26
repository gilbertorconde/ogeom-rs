//! A pad less blocks drafted in under it, whose lid states a tolerance:
//! each of the pad's side walls stands off the block's wall below the lid
//! by a skin running from nothing at the lid to the draft's gap at the
//! pad's floor. A skin within the lid's tolerance may be dropped whole; one
//! thicker is kept exactly or the cut is refused by name. No skin is welded
//! shut over part of its length, and no result is a solid enclosing no
//! volume.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{
    check, face_normal, make_box, make_edge, make_prism, make_prism_tapered, volume_properties,
};
use ogeom::core::{Tolerance, Tolerances};
use ogeom::geom::LineCurve;
use ogeom::heal::{Projection, split_face};
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// How far the drafted walls stand in at the pad's floor, three below the
/// lid: drafts from 1e-8 to 1e-3, and two gaps between.
const GAPS: [f64; 7] = [3e-8, 3e-7, 3e-6, 1e-5, 4e-5, 3e-4, 3e-3];

/// The tolerances the lid states.
const LIDS: [f64; 3] = [1e-7, 1e-6, 2e-5];

/// How deep the pad reaches below the lid.
const DEPTH: f64 = 3.0;

fn frames() -> [(&'static str, Frame); 3] {
    let n = |x: f64, y: f64, z: f64| Direction::from_coords(x, y, z, T).unwrap();
    let at = Point::new(0.0, 0.0, 0.0);
    [
        ("world", Frame::WORLD),
        (
            "turned",
            Frame::new(at, Direction::Z, n(3.0_f64.sqrt(), 1.0, 0.0), T).unwrap(),
        ),
        (
            "moved",
            Frame::new(Point::new(1e3, -2e3, 5e2), Direction::Z, Direction::X, T).unwrap(),
        ),
    ]
}

/// The faces of `solid` lying in the plane `height` up `frame`'s upright,
/// facing up or down.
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

/// A block ten on a side, `x` along `frame`, drafted in from its top so its
/// walls stand `gap` in at the pad's floor, and its top, the lid, stating
/// `lid`.
fn drafted(model: &mut Model, frame: &Frame, x: f64, gap: f64, lid: f64) -> (Shape, Shape) {
    let at = Frame::new(
        frame.to_world(Point::new(x, 0.0, 0.0)),
        frame.z(),
        frame.x(),
        T,
    )
    .unwrap();
    let block = make_box(model, at, (10.0, 10.0, 10.0), T).unwrap().shape;
    let [top] = faces_at(model, &block, frame, 10.0, true)
        .try_into()
        .unwrap();
    let lean = (gap / DEPTH).atan();
    let down = frame.vector_to_world(Vector::new(0.0, 0.0, -10.0));
    let drafted = make_prism_tapered(model, &top, down, -lean, T)
        .unwrap()
        .shape;
    let [cap] = faces_at(model, &drafted, frame, 10.0, true)
        .try_into()
        .unwrap();
    if lid > T.confusion() {
        model
            .widen(&cap, Tolerance::new_in(lid, T).unwrap())
            .unwrap();
    }
    (drafted, cap)
}

/// The volume a block drafted to `gap` takes out of a pad over its lid:
/// its cross-section, the side `10 - 2 k h` at `h` below the lid with
/// `k = gap / DEPTH`, integrated down to the pad's floor.
fn taken(gap: f64) -> f64 {
    let k = gap / DEPTH;
    let up_to = |h: f64| 100.0 * h - 20.0 * k * h * h + 4.0 * k * k * h * h * h / 3.0;
    up_to(DEPTH)
}

/// One skin's volume: a wedge ten long, `DEPTH` deep and `gap` across at
/// its foot.
fn skin(gap: f64) -> f64 {
    10.0 * DEPTH * gap / 2.0
}

/// The three cases: the pad less one block, less two blocks a unit apart,
/// and with its floor split in two, less one block. Each gives the cut, its
/// closed-form volume and how many skins it leaves.
fn cases(
    model: &mut Model,
    frame: &Frame,
    gap: f64,
    lid: f64,
) -> Vec<(&'static str, Result<Shape, String>, f64, u32)> {
    let mut out = Vec::new();
    let (block, cap) = drafted(model, frame, 0.0, gap, lid);
    let down = frame.vector_to_world(Vector::new(0.0, 0.0, -DEPTH));
    let pad = make_prism(model, &cap, down, T).unwrap().shape;
    let made = ogeom::boolean::cut(model, &pad, &block, T);
    out.push((
        "one",
        made.map(|b| b.shape).map_err(|e| e.to_string()),
        100.0 * DEPTH - taken(gap),
        4,
    ));

    let (first, _) = drafted(model, frame, 0.0, gap, lid);
    let (second, _) = drafted(model, frame, 11.0, gap, lid);
    let at = Frame::new(
        frame.to_world(Point::new(0.0, 0.0, 10.0 - DEPTH)),
        frame.z(),
        frame.x(),
        T,
    )
    .unwrap();
    let pad = make_box(model, at, (21.0, 10.0, DEPTH), T).unwrap().shape;
    let [top] = faces_at(model, &pad, frame, 10.0, true).try_into().unwrap();
    if lid > T.confusion() {
        model
            .widen(&top, Tolerance::new_in(lid, T).unwrap())
            .unwrap();
    }
    let both = model.add_compound(&[first, second]).unwrap();
    let made = ogeom::boolean::cut(model, &pad, &both, T);
    out.push((
        "two",
        made.map(|b| b.shape).map_err(|e| e.to_string()),
        210.0 * DEPTH - 2.0 * taken(gap),
        6,
    ));

    let (block, cap) = drafted(model, frame, 0.0, gap, lid);
    let pad = make_prism(model, &cap, down, T).unwrap().shape;
    let [floor] = faces_at(model, &pad, frame, 10.0 - DEPTH, false)
        .try_into()
        .unwrap();
    let (p, q) = (
        frame.to_world(Point::new(5.0, -1.0, 10.0 - DEPTH)),
        frame.to_world(Point::new(5.0, 11.0, 10.0 - DEPTH)),
    );
    let line = LineCurve::segment(p, q, T).unwrap();
    let edge = make_edge(model, line.into(), (0.0, p.distance(q)), T)
        .unwrap()
        .shape;
    let pad = split_face(model, &pad, &floor, &[edge], Projection::OnFace, T)
        .unwrap()
        .shape;
    let made = ogeom::boolean::cut(model, &pad, &block, T);
    out.push((
        "split",
        made.map(|b| b.shape).map_err(|e| e.to_string()),
        100.0 * DEPTH - taken(gap),
        4,
    ));
    out
}

/// Every case at every lid, gap and frame: a valid result of the
/// closed-form volume, less whole skins where the gap is within the lid's
/// tolerance. A refusal is taken only where the gap is past that tolerance
/// and under 3e-4, and, in the world frame, under 1e-6. Two blocks drafted
/// to a gap of 3e-8 lose the pad's bridge between them, and two blocks
/// under a lid of 1e-7 drafted to a gap of 3e-7 lose skins: both left out.
#[test]
fn a_pad_less_drafted_blocks_with_a_loose_lid_is_exact_or_refused() {
    let mut failed = Vec::new();
    for (name, frame) in frames() {
        for lid in LIDS {
            let within = lid.max(T.confusion());
            for gap in GAPS {
                let mut model = Model::new();
                for (case, made, want, skins) in cases(&mut model, &frame, gap, lid) {
                    if case == "two" && (gap < 1e-7 || (gap > within && gap < 1e-6)) {
                        continue;
                    }
                    let what = format!("{name}, lid {lid:e}, gap {gap:e}, {case}");
                    let shape = match made {
                        Ok(shape) => shape,
                        Err(e) => {
                            let plain =
                                gap >= 3e-4 || gap <= within || (name == "world" && gap >= 1e-6);
                            if plain {
                                failed.push(format!("{what}: {e}"));
                            }
                            continue;
                        }
                    };
                    let diagnosis = check(&model, &shape, T).unwrap();
                    if !diagnosis.is_valid() {
                        failed.push(format!("{what}: {diagnosis}"));
                        continue;
                    }
                    let got =
                        volume_properties(&model, &shape, Deflection::with_chord(1e-3).unwrap(), T)
                            .unwrap()
                            .mass;
                    let dropped = if gap <= within { skins } else { 0 };
                    let exact = (0..=dropped)
                        .any(|k| (got - (want - f64::from(k) * skin(gap))).abs() < 1e-6);
                    if !exact {
                        failed.push(format!(
                            "{what}: a volume {:.3e} off the closed form",
                            got - want
                        ));
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}
