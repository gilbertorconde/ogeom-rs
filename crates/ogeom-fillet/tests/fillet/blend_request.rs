//! `BlendRequest` through each row of its dispatch: every row builds a
//! valid solid or refuses as the geometry says, its readings agree with
//! each other, and each combination no route builds is refused by name
//! (docs/design/1265-fillet-request.md).
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::Built;
use ogeom_core::{OgeomResult, Tolerances};
use ogeom_fillet::{
    BlendRefusal, BlendRequest, BlendSection, Chamfer, ChamferCorner, FilletCorner, LawStation,
    Overflow, RadiusLaw, RoundProfile, Setbacks, Vary,
};
use ogeom_geom::{Continuity, Curve3d as _};
use ogeom_math::{Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The block 20 by 20 by 10 from the origin.
fn block() -> (Model, Shape) {
    let mut m = Model::new();
    let s = ogeom_algo::make_box(&mut m, Frame::WORLD, (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    (m, s)
}

/// The block 30 by 20 by 15 under `z = 0`, a pocket of radius 5 and depth
/// 8 sunk into its top about `(15, 7)`: a round of 4 on the front top edge
/// rolls over the pocket's rim, which hold edge keeps and which, with hold
/// edge and trim through off, is refused.
fn pocketed() -> (Model, Shape) {
    let mut m = Model::new();
    let at = |x: f64, y: f64, z: f64| {
        Frame::new(
            Point::new(x, y, z),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap()
    };
    let block = ogeom_algo::make_box(&mut m, at(0.0, 0.0, -15.0), (30.0, 20.0, 15.0), T)
        .unwrap()
        .shape;
    let pocket = ogeom_algo::make_cylinder(&mut m, at(15.0, 7.0, -8.0), 5.0, 9.0, T)
        .unwrap()
        .shape;
    let s = ogeom_bool::cut(&mut m, &block, &pocket, T).unwrap().shape;
    (m, s)
}

/// The pocketed block's front top edge, alone in a one-edge list.
fn foot(m: &Model, s: &Shape) -> Vec<Shape> {
    let found = edges_where(m, s, |p| p.y.abs() < 1e-9 && p.z.abs() < 1e-9);
    assert_eq!(found.len(), 1, "the front top edge");
    found
}

fn edges_where(m: &Model, s: &Shape, on: impl Fn(Point) -> bool) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
            [0.0, 0.3, 0.7, 1.0]
                .iter()
                .all(|t| on(c.point_at(a + (b - a) * t, T).unwrap()))
        })
        .collect()
}

/// The block's edge through `p`.
fn edge(m: &Model, s: &Shape, p: [f64; 3]) -> Shape {
    let q = Point::new(p[0], p[1], p[2]);
    let through: Vec<Shape> = explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
            (0..=16).any(|i| {
                c.point_at(a + (b - a) * f64::from(i) / 16.0, T)
                    .unwrap()
                    .distance(q)
                    < 1e-9
            })
        })
        .collect();
    assert_eq!(through.len(), 1, "one edge through {p:?}");
    through[0].clone()
}

/// The three edges leaving the block's top corner `(0, 0, 10)`: along `x`,
/// along `y`, and down `z`.
fn corner(m: &Model, s: &Shape) -> Vec<Shape> {
    [[10.0, 0.0, 10.0], [0.0, 10.0, 10.0], [0.0, 0.0, 5.0]]
        .iter()
        .map(|p| edge(m, s, *p))
        .collect()
}

fn corner_vertex(m: &Model, s: &Shape) -> Shape {
    explore_unique(m, s, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| {
            m.node(v)
                .and_then(|n| n.data().as_vertex().map(|d| d.point))
                .is_some_and(|x| x.distance(Point::new(0.0, 0.0, 10.0)) < 1e-9)
        })
        .expect("the corner vertex")
}

/// The front face `y = 0`, one of the upright edge's two faces.
fn front(m: &Model, s: &Shape, e: &Shape) -> Shape {
    ogeom_topo::ancestors_of(m, s, e, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let probe = edges_where(m, f, |p| p.y.abs() < 1e-9);
            probe.len() == 4
        })
        .expect("the front face")
}

type Call<'a, R> = &'a dyn Fn(&mut Model, &Shape) -> R;

/// `call` on a fresh `part`: it builds a valid solid where `built`, and is
/// refused otherwise; the refusal's text returned.
fn builds(part: fn() -> (Model, Shape), built: bool, call: Call<'_, OgeomResult<Built>>) -> String {
    let (mut m, s) = part();
    match call(&mut m, &s) {
        Ok(b) => {
            assert!(built, "builds where it should be refused");
            let diagnosis = ogeom_algo::check(&m, &b.shape, T).unwrap();
            assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
            String::new()
        }
        Err(e) => {
            assert!(!built, "refused: {e}");
            e.to_string()
        }
    }
}

/// As [`builds`] for the checked reading: a refusal names its culprits.
fn builds_checked(
    part: fn() -> (Model, Shape),
    built: bool,
    call: Call<'_, Result<Built, BlendRefusal>>,
) {
    let (mut m, s) = part();
    match call(&mut m, &s) {
        Ok(b) => {
            assert!(built, "builds where it should be refused");
            assert!(ogeom_algo::check(&m, &b.shape, T).unwrap().is_valid());
        }
        Err(refusal) => {
            assert!(!built, "refused: {refusal}");
            assert!(!refusal.culprits.is_empty(), "{refusal}");
        }
    }
}

fn with(f: impl FnOnce(&mut Overflow)) -> Overflow {
    let mut o = Overflow::default();
    f(&mut o);
    o
}

fn no_hold_edge() -> Overflow {
    with(|o| {
        o.hold_edge = false;
        o.trim_through = false;
    })
}

fn hump() -> RadiusLaw {
    RadiusLaw::Points(vec![(0.0, 1.0), (0.5, 2.0), (1.0, 1.0)])
}

fn linear(start: f64, end: f64) -> RadiusLaw {
    RadiusLaw::Linear { start, end }
}

fn even(setback: f64) -> Setbacks {
    Setbacks {
        per_edge: Vec::new(),
        default: setback,
        continuity: Continuity::G1,
    }
}

// Rounds.

#[test]
fn rounds_of_one_radius_build_under_their_options() {
    builds(block, true, &|m, s| {
        BlendRequest::new().round(corner(m, s), 2.0).build(m, s, T)
    });
    for (overflow, built) in [(Overflow::default(), true), (no_hold_edge(), false)] {
        builds(pocketed, built, &|m, s| {
            BlendRequest::new()
                .round(foot(m, s), 4.0)
                .overflow(overflow)
                .build(m, s, T)
        });
    }
}

#[test]
fn rolling_rounds_build_under_their_options() {
    for overflow in [Overflow::default(), Overflow::none()] {
        builds(block, true, &|m, s| {
            BlendRequest::new()
                .round(corner(m, s), 2.0)
                .round_corner(FilletCorner::Rolling)
                .overflow(overflow)
                .build(m, s, T)
        });
    }
}

#[test]
fn rounds_with_setbacks_build() {
    builds(block, true, &|m, s| {
        BlendRequest::new()
            .round(corner(m, s), 2.0)
            .setback(corner_vertex(m, s), even(4.0))
            .build(m, s, T)
    });
}

#[test]
fn rounds_of_several_radii_build_under_their_options() {
    let radii = [1.0, 2.0, 1.5];
    let request = |m: &Model, s: &Shape| {
        corner(m, s)
            .into_iter()
            .zip(radii)
            .fold(BlendRequest::new(), |r, (e, radius)| {
                r.edge(e, BlendSection::Round(radius))
            })
    };
    builds(block, true, &|m, s| request(m, s).build(m, s, T));
    builds(block, true, &|m, s| {
        request(m, s).overflow(Overflow::none()).build(m, s, T)
    });
}

/// A request's empty calls, a radius that rounds nothing and an edge asked
/// twice are refused by name.
#[test]
fn empty_and_doubled_requests_are_refused() {
    let cases: [(Call<'_, OgeomResult<Built>>, &str); 6] = [
        (
            &|m, s| BlendRequest::new().build(m, s, T),
            "construction failed: a chain of no edges rounds nothing",
        ),
        (
            &|m, s| BlendRequest::new().round([], 2.0).build(m, s, T),
            "construction failed: a chain of no edges rounds nothing",
        ),
        (
            &|m, s| BlendRequest::new().chamfer([], 1.0).build(m, s, T),
            "construction failed: a chain of no edges bevels nothing",
        ),
        (
            &|m, s| {
                BlendRequest::new()
                    .chain([], BlendSection::RoundLaw(hump()))
                    .build(m, s, T)
            },
            "construction failed: a variable radius over no edges rounds nothing",
        ),
        (
            &|m, s| BlendRequest::new().round(corner(m, s), 0.0).build(m, s, T),
            "construction failed: a fillet of radius 0 rounds nothing",
        ),
        (
            &|m, s| {
                let e = corner(m, s)[0].clone();
                BlendRequest::new()
                    .chamfer([e.clone(), e], 1.0)
                    .build(m, s, T)
            },
            "construction failed: an edge is asked to be chamfered twice",
        ),
    ];
    for (call, text) in cases {
        assert_eq!(builds(block, false, call), text);
    }
}

// Laws and distances.

#[test]
fn a_round_law_builds_under_its_options() {
    for overflow in [Overflow::default(), Overflow::none()] {
        builds(block, true, &|m, s| {
            let e = corner(m, s)[2].clone();
            BlendRequest::new()
                .chain([e], BlendSection::RoundLaw(hump()))
                .overflow(overflow)
                .build(m, s, T)
        });
    }
}

#[test]
fn a_round_of_two_distances_builds_in_each_profile() {
    for profile in [RoundProfile::Elliptical, RoundProfile::Conic(0.6)] {
        builds(block, true, &|m, s| {
            let e = corner(m, s)[2].clone();
            let face = front(m, s, &e);
            BlendRequest::new()
                .edge(
                    e,
                    BlendSection::RoundDistances {
                        face,
                        on_face: 1.0,
                        on_other: 2.0,
                        profile,
                    },
                )
                .build(m, s, T)
        });
    }
}

#[test]
fn distance_laws_build() {
    builds(block, true, &|m, s| {
        let e = corner(m, s)[2].clone();
        let face = front(m, s, &e);
        BlendRequest::new()
            .chain(
                [e],
                BlendSection::DistanceLaws {
                    face,
                    on_face: linear(1.0, 2.0),
                    on_other: linear(1.5, 1.0),
                    profile: RoundProfile::Elliptical,
                },
            )
            .build(m, s, T)
    });
}

// Chamfers and mixed requests.

fn specs(m: &Model, s: &Shape) -> Vec<(Shape, Chamfer)> {
    let edges = corner(m, s);
    let face = front(m, s, &edges[2]);
    vec![
        (edges[0].clone(), Chamfer::Symmetric(1.0)),
        (edges[1].clone(), Chamfer::Symmetric(1.5)),
        (
            edges[2].clone(),
            Chamfer::Distances {
                face,
                on_face: 1.0,
                on_other: 2.0,
            },
        ),
    ]
}

fn bevels(m: &Model, s: &Shape) -> BlendRequest {
    specs(m, s)
        .into_iter()
        .fold(BlendRequest::new(), |r, (e, c)| r.edge(e, c))
}

#[test]
fn bevels_build_at_the_defaults() {
    builds(block, true, &|m, s| bevels(m, s).build(m, s, T));
    builds(block, true, &|m, s| {
        BlendRequest::new()
            .chamfer(corner(m, s), 1.0)
            .build(m, s, T)
    });
}

#[test]
fn bevels_build_under_other_options() {
    for (corner_kind, overflow) in [
        (ChamferCorner::Point, Overflow::default()),
        (ChamferCorner::Point, Overflow::none()),
        (ChamferCorner::Facet, Overflow::none()),
    ] {
        builds(block, true, &|m, s| {
            bevels(m, s)
                .chamfer_corner(corner_kind)
                .overflow(overflow)
                .build(m, s, T)
        });
    }
}

fn mixed(m: &Model, s: &Shape) -> Vec<(Shape, BlendSection)> {
    let edges = corner(m, s);
    let face = front(m, s, &edges[2]);
    vec![
        (edges[0].clone(), BlendSection::Round(2.0)),
        (
            edges[1].clone(),
            BlendSection::Chamfer(Chamfer::Symmetric(1.5)),
        ),
        (
            edges[2].clone(),
            BlendSection::RoundDistances {
                face,
                on_face: 1.0,
                on_other: 2.0,
                profile: RoundProfile::Elliptical,
            },
        ),
    ]
}

#[test]
fn blends_of_several_kinds_build() {
    let request = |m: &Model, s: &Shape| {
        mixed(m, s)
            .into_iter()
            .fold(BlendRequest::new(), |r, (e, b)| r.edge(e, b))
    };
    for corner_kind in [ChamferCorner::Facet, ChamferCorner::Point] {
        builds(block, true, &|m, s| {
            request(m, s).chamfer_corner(corner_kind).build(m, s, T)
        });
    }
    builds(block, true, &|m, s| {
        mixed(m, s)[..2]
            .iter()
            .cloned()
            .fold(BlendRequest::new(), |r, (e, b)| r.edge(e, b))
            .overflow(Overflow::none())
            .build(m, s, T)
    });
}

// Checked and partial readings.

#[test]
fn checked_rounds_and_bevels_name_their_culprits() {
    for (radius, built) in [(2.0, true), (12.0, false)] {
        for corner_kind in [FilletCorner::Setback, FilletCorner::Rolling] {
            builds_checked(block, built, &|m, s| {
                BlendRequest::new()
                    .round(corner(m, s), radius)
                    .round_corner(corner_kind)
                    .build_checked(m, s, T)
            });
        }
    }
    for overflow in [Overflow::default(), no_hold_edge()] {
        builds_checked(pocketed, overflow == Overflow::default(), &|m, s| {
            BlendRequest::new()
                .round(foot(m, s), 4.0)
                .overflow(overflow)
                .build_checked(m, s, T)
        });
    }
    for (d, built) in [(1.0, true), (12.0, false)] {
        builds_checked(block, built, &|m, s| {
            BlendRequest::new()
                .chamfer(corner(m, s), d)
                .chamfer_corner(ChamferCorner::Point)
                .overflow(Overflow::none())
                .build_checked(m, s, T)
        });
    }
}

/// Rounds on the corner's three edges and the far top edge, in that
/// order: at 2 all four build; at 12 the three top edges are refused,
/// their side faces only 10 tall, and the upright, between faces 20 wide,
/// still builds. The bevels all build.
#[test]
fn partial_rounds_and_bevels_build_what_they_can() {
    let edges = |m: &Model, s: &Shape| {
        let mut e = corner(m, s);
        e.push(edge(m, s, [20.0, 10.0, 10.0]));
        e
    };
    for (radius, refused) in [(2.0, vec![]), (12.0, vec![0, 1, 3])] {
        let (mut m, s) = block();
        let (built, refusals) = BlendRequest::new()
            .round(edges(&m, &s), radius)
            .build_partial(&mut m, &s, T)
            .unwrap();
        assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
        let named: Vec<usize> = refusals.iter().map(|r| r.edges[0]).collect();
        assert_eq!(named, refused, "{radius}: {refusals:?}");
    }
    let (mut m, s) = block();
    let (built, refusals) = bevels(&m, &s).build_partial(&mut m, &s, T).unwrap();
    assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
    assert!(refusals.is_empty(), "{refusals:?}");
}

// Largest-size readings.

/// `request`'s readings under `vary` agree: the limit's size is the
/// largest, at most the bound, and its seat is the seat read alone; the
/// size returned.
fn read(m: &Model, s: &Shape, request: &BlendRequest, vary: Vary, up_to: f64) -> f64 {
    let found = request.limit(m, s, vary, up_to, T).unwrap();
    let size = found.size.expect("a size builds");
    assert!(size > 0.0 && size <= up_to, "{found:?}");
    let largest = request.largest(m, s, vary, up_to, T).unwrap();
    assert_eq!(largest.map(f64::to_bits), Some(size.to_bits()), "{found:?}");
    let seat = request.seat(m, s, vary, up_to, T).unwrap();
    assert_eq!(
        seat.map(f64::to_bits),
        found.seat.map(f64::to_bits),
        "{found:?}"
    );
    size
}

#[test]
fn round_readings_read_their_factor() {
    let up_to = 10.0;
    let (m, s) = block();
    let r = read(
        &m,
        &s,
        &BlendRequest::new().round(corner(&m, &s), 1.0),
        Vary::Scale,
        up_to,
    );
    // A request at radius 2 reads the factor: the radius halved.
    let half = BlendRequest::new()
        .round(corner(&m, &s), 2.0)
        .largest(&m, &s, Vary::Scale, up_to / 2.0, T)
        .unwrap();
    assert_eq!(half, Some(r / 2.0));
    let overflow = Overflow::none();
    read(
        &m,
        &s,
        &BlendRequest::new()
            .round(corner(&m, &s), 1.0)
            .overflow(overflow),
        Vary::Scale,
        up_to,
    );
    read(
        &m,
        &s,
        &BlendRequest::new()
            .round(corner(&m, &s), 1.0)
            .round_corner(FilletCorner::Rolling)
            .overflow(overflow),
        Vary::Scale,
        up_to,
    );
}

#[test]
fn distance_and_bevel_readings_read_their_factor() {
    let up_to = 8.0;
    let (m, s) = block();
    let e = corner(&m, &s)[2].clone();
    let face = front(&m, &s, &e);
    read(
        &m,
        &s,
        &BlendRequest::new().edge(
            e.clone(),
            BlendSection::RoundDistances {
                face: face.clone(),
                on_face: 1.0,
                on_other: 2.0,
                profile: RoundProfile::Elliptical,
            },
        ),
        Vary::Scale,
        up_to,
    );
    for spec in [
        Chamfer::Symmetric(1.0),
        Chamfer::Angle {
            face: face.clone(),
            distance: 1.0,
            angle: 0.5,
        },
        Chamfer::Distances {
            face: face.clone(),
            on_face: 1.0,
            on_other: 2.0,
        },
    ] {
        read(
            &m,
            &s,
            &BlendRequest::new().edge(e.clone(), spec),
            Vary::Scale,
            up_to,
        );
    }
    read(
        &m,
        &s,
        &BlendRequest::new().chamfer(corner(&m, &s), 1.0),
        Vary::Scale,
        up_to,
    );
    read(
        &m,
        &s,
        &BlendRequest::new()
            .chamfer(corner(&m, &s), 1.0)
            .chamfer_corner(ChamferCorner::Point)
            .overflow(Overflow::none()),
        Vary::Scale,
        up_to,
    );
}

#[test]
fn law_readings_read_their_station_or_factor() {
    let up_to = 8.0;
    let (m, s) = block();
    let e = corner(&m, &s)[2].clone();
    let face = front(&m, &s, &e);
    let law = || BlendRequest::new().chain([e.clone()], BlendSection::RoundLaw(hump()));
    read(&m, &s, &law(), Vary::Law(LawStation::Point(1)), up_to);
    read(&m, &s, &law(), Vary::Scale, up_to);
    read(
        &m,
        &s,
        &law().overflow(Overflow::none()),
        Vary::Scale,
        up_to,
    );
    for vary in [
        Vary::OnFace(LawStation::Start),
        Vary::OnOther(LawStation::End),
        Vary::Scale,
    ] {
        let request = BlendRequest::new().edge(
            e.clone(),
            BlendSection::DistanceLaws {
                face: face.clone(),
                on_face: linear(1.0, 2.0),
                on_other: linear(1.5, 1.0),
                profile: RoundProfile::Elliptical,
            },
        );
        read(&m, &s, &request, vary, up_to);
    }
}

// Combinations no route builds, each refused by name.

fn refusal(r: OgeomResult<impl core::fmt::Debug>) -> String {
    r.unwrap_err().to_string()
}

#[test]
fn combinations_no_call_builds_are_refused_by_name() {
    let (m, s) = block();
    let edges = corner(&m, &s);
    let v = corner_vertex(&m, &s);
    let e = edges[2].clone();
    let face = front(&m, &s, &e);
    let law = BlendSection::RoundLaw(hump());
    let distances = BlendSection::RoundDistances {
        face: face.clone(),
        on_face: 1.0,
        on_other: 2.0,
        profile: RoundProfile::Elliptical,
    };
    let distance_laws = BlendSection::DistanceLaws {
        face,
        on_face: linear(1.0, 2.0),
        on_other: linear(1.5, 1.0),
        profile: RoundProfile::Elliptical,
    };
    let several = BlendRequest::new()
        .edge(edges[0].clone(), BlendSection::Round(1.0))
        .edge(edges[1].clone(), BlendSection::Round(2.0));
    let mix = BlendRequest::new()
        .round([edges[0].clone()], 1.0)
        .chamfer([edges[1].clone()], 1.0);
    let rolling = |r: BlendRequest| r.round_corner(FilletCorner::Rolling);
    let build = |r: &BlendRequest| {
        let mut m = m.clone();
        refusal(r.build(&mut m, &s, T))
    };
    let checked = |r: &BlendRequest| {
        let mut m = m.clone();
        let refused = r.build_checked(&mut m, &s, T).unwrap_err();
        assert!(refused.edges.is_empty(), "{refused}");
        refused.error.to_string()
    };
    let partial = |r: &BlendRequest| {
        let mut m = m.clone();
        refusal(r.build_partial(&mut m, &s, T))
    };
    let reading = |r: &BlendRequest, vary: Vary| refusal(r.limit(&m, &s, vary, 8.0, T));
    let refused = |text: &str| format!("construction failed: {text}");

    let cases: Vec<(String, &str)> = vec![
        (
            build(
                &BlendRequest::new()
                    .round([edges[0].clone()], 1.0)
                    .chain([e.clone()], law.clone()),
            ),
            "a law with other blends in one request is not built",
        ),
        (
            build(
                &BlendRequest::new()
                    .chain([e.clone()], law.clone())
                    .chain([edges[0].clone()], law.clone()),
            ),
            "a law with other blends in one request is not built",
        ),
        (
            build(&rolling(
                BlendRequest::new().chain([e.clone()], law.clone()),
            )),
            "rolling corners on a round law are not built",
        ),
        (
            build(&rolling(several.clone())),
            "rolling corners on rounds of several radii are not built",
        ),
        (
            build(&rolling(
                BlendRequest::new().edge(e.clone(), distances.clone()),
            )),
            "rolling corners on a round of two distances are not built",
        ),
        (
            build(&rolling(mix.clone())),
            "rolling corners on blends of several kinds are not built",
        ),
        (
            build(&rolling(
                BlendRequest::new().chain([e.clone()], distance_laws.clone()),
            )),
            "rolling corners on distance laws are not built",
        ),
        (
            build(
                &BlendRequest::new()
                    .chamfer(edges.clone(), 1.0)
                    .setback(v.clone(), even(4.0)),
            ),
            "setback corners at vertices on bevels are not built",
        ),
        (
            build(&several.clone().setback(v.clone(), even(4.0))),
            "setback corners at vertices on rounds of several radii are not built",
        ),
        (
            build(
                &rolling(BlendRequest::new().round(edges.clone(), 2.0))
                    .setback(v.clone(), even(4.0)),
            ),
            "setback corners at vertices with rolling corners are not built",
        ),
        (
            build(
                &BlendRequest::new()
                    .round(edges.clone(), 2.0)
                    .setback(v.clone(), even(4.0))
                    .overflow(Overflow::none()),
            ),
            "setback corners at vertices under overflow options are not built",
        ),
        (
            build(
                &BlendRequest::new()
                    .chain([e.clone()], distance_laws.clone())
                    .overflow(Overflow::none()),
            ),
            "distance laws under overflow options are not built",
        ),
        (
            build(&BlendRequest::new().chain([], distances.clone())),
            "a round of two distances on no edge rounds nothing",
        ),
        (
            checked(&several),
            "a checked reading of rounds of several radii is not built",
        ),
        (
            checked(&mix),
            "a checked reading of blends of several kinds is not built",
        ),
        (
            checked(&BlendRequest::new().chain([e.clone()], law.clone())),
            "a checked reading of a round law is not built",
        ),
        (
            checked(
                &BlendRequest::new()
                    .round(edges.clone(), 2.0)
                    .setback(v.clone(), even(4.0)),
            ),
            "a checked reading with setback corners at vertices is not built",
        ),
        (
            partial(&several),
            "a partial reading of rounds of several radii is not built",
        ),
        (
            partial(
                &BlendRequest::new()
                    .round(edges.clone(), 2.0)
                    .overflow(Overflow::none()),
            ),
            "a partial reading under overflow options is not built",
        ),
        (
            partial(&rolling(BlendRequest::new().round(edges.clone(), 2.0))),
            "a partial reading with rolling corners is not built",
        ),
        (
            partial(
                &BlendRequest::new()
                    .chamfer(edges.clone(), 1.0)
                    .chamfer_corner(ChamferCorner::Point),
            ),
            "a partial reading with point corners is not built",
        ),
        (
            partial(
                &BlendRequest::new()
                    .round(edges.clone(), 2.0)
                    .setback(v.clone(), even(4.0)),
            ),
            "a partial reading with setback corners at vertices is not built",
        ),
        (
            reading(&several, Vary::Scale),
            "a reading of rounds of several radii is not read",
        ),
        (
            reading(&mix, Vary::Scale),
            "a reading of blends of several kinds is not read",
        ),
        (
            reading(
                &BlendRequest::new()
                    .round(edges.clone(), 1.0)
                    .setback(v.clone(), even(4.0)),
                Vary::Scale,
            ),
            "a reading of rounds with setback corners at vertices is not read",
        ),
        (
            reading(
                &BlendRequest::new().round(edges.clone(), 1.0),
                Vary::Law(LawStation::Start),
            ),
            "a law reading of rounds, a request with no law, is not read",
        ),
        (
            reading(
                &BlendRequest::new().chain([e.clone()], law.clone()),
                Vary::OnFace(LawStation::Start),
            ),
            "a distance-law reading of a round law is not read",
        ),
        (
            reading(
                &BlendRequest::new().chain([e.clone()], distance_laws.clone()),
                Vary::Law(LawStation::Start),
            ),
            "a round-law reading of distance laws is not read",
        ),
        (
            reading(
                &BlendRequest::new().chain(edges[..2].to_vec(), distance_laws.clone()),
                Vary::Scale,
            ),
            "a reading of distance laws over a chain of 2 edges is not read",
        ),
        (
            reading(
                &BlendRequest::new()
                    .chain([e.clone()], distance_laws.clone())
                    .overflow(Overflow::none()),
                Vary::Scale,
            ),
            "a reading of distance laws under overflow options is not read",
        ),
        (
            reading(
                &rolling(BlendRequest::new().edge(e.clone(), distances.clone())),
                Vary::Scale,
            ),
            "a reading of a round of two distances with rolling corners is not read",
        ),
        (
            reading(
                &rolling(BlendRequest::new().chain([e.clone()], law.clone())),
                Vary::Scale,
            ),
            "a reading of a round law with rolling corners is not read",
        ),
        (
            reading(
                &BlendRequest::new()
                    .chamfer([edges[0].clone()], 1.0)
                    .chamfer([edges[1].clone()], 2.0),
                Vary::Scale,
            ),
            "a scale reading of bevels of different measures is not read",
        ),
        (
            reading(&BlendRequest::new().round(edges.clone(), 0.0), Vary::Scale),
            "a scale reading of rounds of radius 0 reads nothing",
        ),
    ];
    for (got, text) in &cases {
        assert_eq!(got, &refused(text));
    }
}

/// A chamfer converts to its section, and the request's corners default
/// as documented.
#[test]
fn sections_and_defaults() {
    assert_eq!(ChamferCorner::default(), ChamferCorner::Facet);
    assert_eq!(Vary::default(), Vary::Scale);
    assert!(matches!(
        BlendSection::from(Chamfer::Symmetric(1.0)),
        BlendSection::Chamfer(Chamfer::Symmetric(d)) if d == 1.0
    ));
}
