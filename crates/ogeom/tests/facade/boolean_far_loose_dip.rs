//! A cylinder with loose edges dipping into a box, and into a coaxial drum
//! whose edges are loose too, the pair a million from the origin: placed
//! there by a turn and a move, or built there in the turned frame. Every
//! boolean of either pair, with either solid first, answers as the pair
//! does at the origin: the closed-form volume, counts and vertices, or the
//! same refusal. Measuring how far the pcurves a sew carries stand off
//! their survivor reads at most a couple of thousand spans.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;
use ogeom::algo::{Built, check, make_box, make_cylinder, transformed, volume_properties};
use ogeom::core::{OgeomError, OgeomResult, Tolerance, Tolerances};
use ogeom::math::{Direction, Frame, Point, Transform, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The cylinder's radius and height.
const RADIUS: f64 = 0.03;
const HEIGHT: f64 = 0.1;
/// How far the cylinder's bottom stands below the top it dips into.
const DIP: f64 = 1e-2;
/// The tolerance the loose solids' edges and vertices state.
const LOOSE: f64 = 1e-2;
/// The drum's radius; its height is 1.
const DRUM: f64 = 0.5;

/// Spans the gaps of the pcurves a sew carries may be read in, over one
/// boolean: each gap is bounded in the thirty-two spans it starts with and
/// a few halved, under eight hundred over each of these booleans. Where a
/// gap's reading cannot settle below the rounding of its points, its spans
/// are halved down to the parameter's resolution, and a boolean reads tens
/// of millions.
const SPANS: usize = 2_048;

/// The frame the pair is placed or built in.
fn far_frame() -> Frame {
    Frame::new(
        Point::new(1e6, 2e5, -1e6),
        Direction::new(Vector::new(1.0, 2.0, 3.0), T).unwrap(),
        Direction::new(Vector::new(2.0, -1.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap()
}

fn far() -> Transform {
    Transform::from_frame(&far_frame())
}

/// Every edge and vertex of `shape` widened to `LOOSE`.
fn loosen(model: &mut Model, shape: &Shape) {
    for kind in [ShapeType::Edge, ShapeType::Vertex] {
        for sub in explore_unique(model, shape, kind).unwrap() {
            model.widen(&sub, Tolerance::new(LOOSE).unwrap()).unwrap();
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Host {
    /// The unit box, left as made.
    Box,
    /// A drum of radius `DRUM` and height 1 about the cylinder's axis,
    /// loose as the cylinder is.
    Drum,
}

/// Where the pair stands.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Where {
    /// At the origin.
    Origin,
    /// Built at the origin and placed in [`far_frame`].
    Placed,
    /// Built in [`far_frame`].
    Built,
}

/// The host and the cylinder dipping into its top, `at` where they stand.
fn pair(model: &mut Model, host: Host, at: Where) -> (Shape, Shape) {
    let into = if at == Where::Built {
        far()
    } else {
        Transform::IDENTITY
    };
    let frame = |origin: Point| {
        let z = Direction::new(into.apply_vector(Vector::new(0.0, 0.0, 1.0)), T).unwrap();
        let x = Direction::new(into.apply_vector(Vector::new(1.0, 0.0, 0.0)), T).unwrap();
        Frame::new(into.apply(origin), z, x, T).unwrap()
    };
    let axis = |z: f64| frame(Point::new(0.5, 0.5, z));
    let host = match host {
        Host::Box => {
            make_box(model, frame(Point::ORIGIN), (1.0, 1.0, 1.0), T)
                .unwrap()
                .shape
        }
        Host::Drum => {
            let drum = make_cylinder(model, axis(0.0), DRUM, 1.0, T).unwrap().shape;
            loosen(model, &drum);
            drum
        }
    };
    let cylinder = make_cylinder(model, axis(1.0 - DIP), RADIUS, HEIGHT, T)
        .unwrap()
        .shape;
    loosen(model, &cylinder);
    if at == Where::Placed {
        (
            transformed(model, &host, far()).unwrap().shape,
            transformed(model, &cylinder, far()).unwrap().shape,
        )
    } else {
        (host, cylinder)
    }
}

#[derive(Clone, Copy, Debug)]
enum Op {
    Fuse,
    Common,
    Cut,
}

/// `op` on the pair, the host first or the cylinder, with the spans the
/// sews' gap bounds read.
fn run(host: Host, at: Where, op: Op, host_first: bool) -> (Model, OgeomResult<Built>, usize) {
    let mut model = Model::new();
    let (h, c) = pair(&mut model, host, at);
    let (a, b) = if host_first { (h, c) } else { (c, h) };
    let (out, spans) = ogeom_algo::refined_spans_counted(|| match op {
        Op::Fuse => ogeom::boolean::fuse(&mut model, &a, &b, T),
        Op::Common => ogeom::boolean::common(&mut model, &a, &b, T),
        Op::Cut => ogeom::boolean::cut(&mut model, &a, &b, T),
    });
    (model, out, spans)
}

/// Where a vertex of a result may stand, in the world before placing.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Seat {
    /// A corner of the unit box, as made.
    Corner,
    /// On the circle of `radius` about the axis, between the heights
    /// `low` and `high`, stating from `LOOSE` to `widest`.
    Rim {
        radius: f64,
        low: f64,
        high: f64,
        widest: f64,
    },
}

impl Seat {
    /// A loose rim at height `z`, whose vertices state their own.
    fn rim(radius: f64, z: f64) -> Self {
        Self::Rim {
            radius,
            low: z,
            high: z,
            widest: LOOSE + 1e-4,
        }
    }

    fn off(self, p: Point) -> f64 {
        match self {
            Self::Corner => [p.x, p.y, p.z]
                .iter()
                .map(|c| c.abs().min((c - 1.0).abs()))
                .fold(0.0, f64::max),
            Self::Rim {
                radius, low, high, ..
            } => ((p.x - 0.5).hypot(p.y - 0.5) - radius)
                .abs()
                .max(low - p.z)
                .max(p.z - high),
        }
    }

    fn tolerances(self) -> core::ops::RangeInclusive<f64> {
        match self {
            Self::Corner => 0.0..=T.confusion() * 1.001,
            Self::Rim { widest, .. } => LOOSE..=widest,
        }
    }
}

/// What a result must be: its volume, its vertices, edges and faces, and
/// how many vertices sit on each seat.
struct Expected {
    volume: f64,
    counts: (usize, usize, usize),
    seats: Vec<(Seat, usize)>,
}

/// What `op` makes of the pair standing `at`, as it does at the origin;
/// `None` where it is refused there. Each solid has two vertices on each
/// rim. A cut keeps two on the cylinder's bottom rim, one of them the
/// section of the top the cylinder dips through welded onto the rim: on it
/// where the pair stands at the origin or is placed, stating the dip more
/// than the rim; built far off, the weld lands it between the rim and the
/// top, stating at most the dip and twice the rim's.
fn expected(host: Host, at: Where, op: Op, host_first: bool) -> Option<Expected> {
    let cylinder_out = PI * RADIUS * RADIUS * (HEIGHT - DIP);
    let cylinder_in = PI * RADIUS * RADIUS * DIP;
    let bottom = Seat::Rim {
        radius: RADIUS,
        low: 1.0 - DIP,
        high: if at == Where::Built { 1.0 } else { 1.0 - DIP },
        widest: if at == Where::Built {
            DIP + 2.0 * LOOSE
        } else {
            DIP + LOOSE + 1e-4
        },
    };
    let (bottom, top) = ((bottom, 2), (Seat::rim(RADIUS, 1.0 - DIP + HEIGHT), 2));
    let (host_volume, mut seats) = match host {
        Host::Box => (1.0, vec![(Seat::Corner, 8)]),
        Host::Drum => (
            PI * DRUM * DRUM,
            vec![(Seat::rim(DRUM, 0.0), 2), (Seat::rim(DRUM, 1.0), 2)],
        ),
    };
    let (volume, counts) = match (op, host_first) {
        (Op::Common, _) => return None,
        (Op::Cut, false) => {
            seats = vec![bottom, top];
            (cylinder_out, (4, 5, 3))
        }
        (Op::Fuse, _) => {
            seats.extend([bottom, top]);
            let counts = if host == Host::Box {
                (12, 17, 8)
            } else {
                (8, 10, 5)
            };
            (host_volume + cylinder_out, counts)
        }
        (Op::Cut, true) => {
            seats.push(bottom);
            let counts = if host == Host::Box {
                (10, 14, 7)
            } else {
                (6, 7, 4)
            };
            (host_volume - cylinder_in, counts)
        }
    };
    Some(Expected {
        volume,
        counts,
        seats,
    })
}

/// The points and tolerances of `shape`'s vertices, taken back by `back`
/// to the origin.
fn vertices(model: &Model, shape: &Shape, back: Transform) -> Vec<(Point, f64)> {
    explore_unique(model, shape, ShapeType::Vertex)
        .unwrap()
        .iter()
        .map(|v| {
            let data = model.node(v).unwrap().data().as_vertex().unwrap();
            let placed = v.transform(model.datums()).unwrap().apply(data.point);
            (back.apply(placed), data.tolerance.get())
        })
        .collect()
}

fn count(model: &Model, shape: &Shape, kind: ShapeType) -> usize {
    explore_unique(model, shape, kind).unwrap().len()
}

/// `op` on the pair placed and built far off, both ways round: the closed
/// form where the pair at the origin is built, the same refusal where it
/// is refused, and the gap bounds within `SPANS`.
fn answers_as_at_the_origin(host: Host, op: Op) {
    for (at, host_first) in [
        (Where::Placed, true),
        (Where::Placed, false),
        (Where::Built, true),
        (Where::Built, false),
    ] {
        let case = format!(
            "{op:?} {at:?}, host {}",
            if host_first { "first" } else { "second" }
        );
        let (mut model, out, spans) = run(host, at, op, host_first);
        assert!(
            spans > 0 && spans <= SPANS,
            "{case}: the gap bounds read {spans} spans, past {SPANS}"
        );
        let Some(want) = expected(host, at, op, host_first) else {
            let err = out.expect_err(&case);
            let (_, there, _) = run(host, Where::Origin, op, host_first);
            let there = there.expect_err(&case);
            assert!(
                matches!(err, OgeomError::NotDone(_)) && err.to_string() == there.to_string(),
                "{case}: {err}, at the origin {there}"
            );
            continue;
        };
        let shape = out.unwrap_or_else(|e| panic!("{case}: {e}")).shape;
        assert!(check(&model, &shape, T).unwrap().is_valid(), "{case}");
        let counts = (
            count(&model, &shape, ShapeType::Vertex),
            count(&model, &shape, ShapeType::Edge),
            count(&model, &shape, ShapeType::Face),
        );
        assert_eq!(counts, want.counts, "{case}: vertices, edges, faces");
        // Measured at the origin: a million off, the measure reads the
        // welded pocket's floor wide of its place.
        let back = far().inverse().unwrap();
        let home = transformed(&mut model, &shape, back).unwrap().shape;
        let volume = volume_properties(&model, &home, Deflection::with_chord(1e-4).unwrap(), T)
            .unwrap()
            .mass;
        assert!(
            (volume - want.volume).abs() <= 1e-9,
            "{case}: volume {volume} against {}",
            want.volume
        );
        let mut seated = vec![0; want.seats.len()];
        for (p, tolerance) in vertices(&model, &shape, back) {
            let (k, (seat, _)) = want
                .seats
                .iter()
                .enumerate()
                .min_by(|x, y| x.1.0.off(p).total_cmp(&y.1.0.off(p)))
                .unwrap();
            assert!(
                seat.off(p) <= 1e-8,
                "{case}: a vertex at {p:?}, off every seat"
            );
            assert!(
                seat.tolerances().contains(&tolerance),
                "{case}: the vertex at {p:?} on {seat:?} states {tolerance:e}"
            );
            seated[k] += 1;
        }
        let wanted: Vec<usize> = want.seats.iter().map(|(_, n)| *n).collect();
        assert_eq!(seated, wanted, "{case}: vertices on each seat");
    }
}

#[test]
fn a_far_loose_cylinder_fuses_into_a_box() {
    answers_as_at_the_origin(Host::Box, Op::Fuse);
}

#[test]
fn a_far_loose_cylinder_and_a_box_have_no_common_but_a_welded_layer() {
    answers_as_at_the_origin(Host::Box, Op::Common);
}

#[test]
fn a_far_loose_cylinder_and_a_box_cut_each_other() {
    answers_as_at_the_origin(Host::Box, Op::Cut);
}

#[test]
fn a_far_loose_cylinder_fuses_into_a_loose_drum() {
    answers_as_at_the_origin(Host::Drum, Op::Fuse);
}

#[test]
fn a_far_loose_cylinder_and_a_loose_drum_have_no_common_but_a_welded_layer() {
    answers_as_at_the_origin(Host::Drum, Op::Common);
}

#[test]
fn a_far_loose_cylinder_and_a_loose_drum_cut_each_other() {
    answers_as_at_the_origin(Host::Drum, Op::Cut);
}
