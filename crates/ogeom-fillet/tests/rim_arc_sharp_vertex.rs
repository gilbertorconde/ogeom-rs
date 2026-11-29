//! A round on a rim's arc beside another blended edge at a vertex whose
//! third edge is left sharp, where the face following the rim there is a
//! plane parallel to the rim's axis but off it: a drum cut by a flat.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::FRAC_1_SQRT_2;

use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, BlendSection, Chamfer, RoundProfile};
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The drum's radius and height.
const R: f64 = 5.0;
const H: f64 = 4.0;

fn fine() -> ogeom_mesh::Deflection {
    ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    }
}

/// The face of `s` holding `p` inside it.
fn face_at(m: &Model, s: &Shape, p: Point) -> Shape {
    explore_unique(m, s, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            ogeom_algo::classify_on_face(m, f, p, fine(), T)
                .is_ok_and(|c| c == ogeom_algo::Containment::In)
        })
        .expect("the face")
}

/// The edge of `s` whose curve's middle is `p`.
fn edge_through(m: &Model, s: &Shape, p: Point) -> Shape {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            ogeom_algo::placed_edge_curve(m, e, T)
                .unwrap()
                .is_some_and(|(c, (lo, hi))| {
                    c.point_at(f64::midpoint(lo, hi), T).unwrap().distance(p) < 1e-6
                })
        })
        .expect("the edge")
}

/// The drum of radius 5 and height 4 on the z axis with all of it before
/// `x = c` cut away, its seam behind the axis so its top rim is one arc:
/// the solid, the top's arc and straight edges, and the top, flat and
/// drum faces.
fn cut_drum(m: &mut Model, c: f64) -> (Shape, Shape, Shape, [Shape; 3]) {
    let back = Frame::new(
        Point::new(0.0, 0.0, 0.0),
        Direction::Z,
        Direction::new(Vector::new(-1.0, 0.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    let drum = ogeom_algo::make_cylinder(m, back, R, H, T).unwrap().shape;
    let at = Frame::new(Point::new(-6.0, -6.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let away = ogeom_algo::make_box(m, at, (6.0 + c, 12.0, 6.0), T)
        .unwrap()
        .shape;
    let d = ogeom_bool::cut(m, &drum, &away, T).unwrap().shape;
    let arc = edge_through(m, &d, Point::new(R, 0.0, H));
    let straight = edge_through(m, &d, Point::new(c, 0.0, H));
    let top = face_at(m, &d, Point::new(f64::midpoint(c, R), 0.0, H));
    let flat = face_at(m, &d, Point::new(c, 0.0, H * 0.5));
    let wall = face_at(m, &d, Point::new(R, 0.0, H * 0.5));
    (d, arc, straight, [top, flat, wall])
}

/// The conic profile's weight for `rho`.
fn conic(rho: f64) -> f64 {
    rho / (1.0 - rho)
}

/// How deep below the face the conic section of weight `w` between legs
/// `a` (along the face) and `b` (down the other, square to it) stands at
/// `u` from the edge: the rational quadratic of control points `(a, 0)`,
/// the corner and `(0, b)`, solved for `u` by bisection.
fn conic_depth(a: f64, b: f64, w: f64, u: f64) -> f64 {
    if u >= a {
        return 0.0;
    }
    if u <= 0.0 {
        return b;
    }
    let at = |t: f64| {
        let (p, q, r) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t);
        let sum = p + q + r;
        (p * a / sum, r * b / sum)
    };
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if at(mid).0 > u {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    at(0.5 * (lo + hi)).1
}

/// Gauss-Legendre over `[lo, hi]` in 100 pieces, the variable laid on a
/// smoothstep so square-root ends integrate smooth.
fn integrate_between(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    let nodes = [
        (-0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
        (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    ];
    if hi <= lo {
        return 0.0;
    }
    let mut sum = 0.0;
    for k in 0..100 {
        let (a, b) = (f64::from(k) / 100.0, f64::from(k + 1) / 100.0);
        for (x, wt) in nodes {
            let s = (b - a).mul_add(x, a + b) * 0.5;
            let t = s * s * 2.0f64.mul_add(-s, 3.0);
            let jacobian = 6.0 * s * (1.0 - s);
            sum += wt * (b - a) * 0.5 * f((hi - lo).mul_add(t, lo)) * (hi - lo) * jacobian;
        }
    }
    sum
}

/// Both bands hang from the top, so the cut drum loses under each point
/// of its top the deeper of their two depths there: the straight band's
/// at the point's distance from the flat (reaching `reach` along the top),
/// the arc's at its distance in from the rim (reaching `cap`). Integrated
/// over the top, the half-disc segment past `x = c`, split where either
/// band's contact or their crossing runs: the volume and first moment in
/// x of what is taken.
fn taken(
    c: f64,
    straight: &dyn Fn(f64) -> f64,
    reach: f64,
    arc: &dyn Fn(f64) -> f64,
    cap: f64,
) -> (f64, f64) {
    let across = |x: f64| {
        let top = x.mul_add(-x, R * R).max(0.0).sqrt();
        let h = straight(x - c);
        let depth = |y: f64| h.max(arc(R - x.hypot(y).min(R)));
        let mut cuts = vec![0.0, top];
        let inner = R - cap;
        if x < inner {
            cuts.push(inner.mul_add(inner, -x * x).sqrt());
        }
        let gap = |y: f64| arc(R - x.hypot(y).min(R)) - h;
        if h > 0.0 && gap(0.0) < 0.0 && gap(top) > 0.0 {
            let (mut lo, mut hi) = (0.0, top);
            for _ in 0..80 {
                let mid = f64::midpoint(lo, hi);
                if gap(mid) > 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            cuts.push(f64::midpoint(lo, hi));
        }
        cuts.sort_by(f64::total_cmp);
        cuts.windows(2)
            .map(|p| integrate_between(p[0], p[1], depth))
            .sum::<f64>()
    };
    let mut xs = vec![c, (c + reach).min(R), R];
    if R - cap > c {
        xs.push(R - cap);
    }
    xs.sort_by(f64::total_cmp);
    let mut volume = 0.0;
    let mut moment = 0.0;
    for p in xs.windows(2) {
        volume += 2.0 * integrate_between(p[0], p[1], across);
        moment += 2.0 * integrate_between(p[0], p[1], |x| x * across(x));
    }
    (volume, moment)
}

/// The cut drum's own volume and first moment in x: the circular
/// segment past `x = c` times the height.
fn whole(c: f64) -> (f64, f64) {
    let half = c.mul_add(-c, R * R).sqrt();
    let area = (R * R).mul_add((c / R).acos(), -c * half);
    (area * H, H * 2.0 / 3.0 * half.powi(3))
}

/// Builds `request` (each edge and its section) in its order and reversed:
/// each valid, every edge generating its band, the same solid either way;
/// its volume and centre's x.
fn either_order(m: &mut Model, s: &Shape, request: &[(Shape, BlendSection)]) -> (f64, f64) {
    let mut found = Vec::new();
    let mut reversed = request.to_vec();
    reversed.reverse();
    for asked in [request.to_vec(), reversed] {
        let built = asked
            .iter()
            .fold(BlendRequest::new(), |r, (e, section)| {
                r.edge(e.clone(), section.clone())
            })
            .build(m, s, T)
            .unwrap();
        let check = ogeom_algo::check(m, &built.shape, T).unwrap();
        assert!(check.is_valid(), "{:?}", check.problems);
        for (e, _) in &asked {
            assert!(!built.history.generated(e).is_empty(), "each band");
        }
        let props = ogeom_algo::volume_properties(m, &built.shape, fine(), T).unwrap();
        found.push((props.mass, props.centre.x));
    }
    assert!(
        (found[0].0 - found[1].0).abs() <= 1e-9 * found[0].0,
        "either order: {found:?}"
    );
    found[0]
}

fn asym(face: &Shape, a: f64, b: f64) -> BlendSection {
    BlendSection::RoundDistances {
        face: face.clone(),
        on_face: a,
        on_other: b,
        profile: RoundProfile::Conic(0.4),
    }
}

/// Measured against the integral: the volume within `1e-8` and the
/// centre's x within `1e-10`.
fn holds(found: (f64, f64), c: f64, removed: (f64, f64), what: &str) {
    let (v0, m0) = whole(c);
    let volume = v0 - removed.0;
    let centre = (m0 - removed.1) / volume;
    assert!(
        (found.0 - volume).abs() <= 1e-8,
        "{what}: volume {} against {volume}",
        found.0
    );
    assert!(
        (found.1 - centre).abs() <= 1e-10,
        "{what}: centre x {} against {centre}",
        found.1
    );
}

/// The flat past the axis at `x = 1.5`: the rim's arc runs less than a
/// half turn and the flat leaves it at an acute corner of the top, turning
/// into the arc's own turn. The arc's band, its section revolved over the
/// arc's turn and capped in the meridians at its ends, takes every bit of
/// the drum near the ends, which lies inside those meridians; the
/// straight band's prism, stopped square at the vertex, holds every bit
/// near its ends, where the drum curves back inside it. The two bands
/// meet by intersection. An asymmetric arc beside a round and beside an
/// asymmetric straight band, and a circular arc beside an asymmetric
/// straight band, each in either order, against the integral of the
/// deeper depth.
#[test]
fn a_rim_s_arc_ending_in_a_flat_off_the_axis_meets_the_other_band_by_intersection() {
    let c = 1.5;
    let w = conic(0.4);
    let (cap, rim_wall) = (1.0, 0.6);
    let arc_depth = |u: f64| conic_depth(cap, rim_wall, w, u);

    let mut m = Model::new();
    let (d, arc, straight, [top, flat, wall]) = cut_drum(&mut m, c);
    let round = |u: f64| conic_depth(0.8, 0.8, FRAC_1_SQRT_2, u);
    let found = either_order(
        &mut m,
        &d,
        &[
            (arc.clone(), asym(&top, cap, rim_wall)),
            (straight.clone(), BlendSection::Round(0.8)),
        ],
    );
    holds(found, c, taken(c, &round, 0.8, &arc_depth, cap), "round");
    let named_wall = either_order(
        &mut m,
        &d,
        &[
            (arc.clone(), asym(&wall, rim_wall, cap)),
            (straight.clone(), BlendSection::Round(0.8)),
        ],
    );
    assert_eq!(named_wall.0.to_bits(), found.0.to_bits(), "naming the wall");

    let straight_asym = |u: f64| conic_depth(0.9, 0.5, w, u);
    let found = either_order(
        &mut m,
        &d,
        &[
            (arc.clone(), asym(&top, cap, rim_wall)),
            (straight.clone(), asym(&flat, 0.5, 0.9)),
        ],
    );
    holds(
        found,
        c,
        taken(c, &straight_asym, 0.9, &arc_depth, cap),
        "asymmetric",
    );

    let round_arc = |u: f64| conic_depth(0.8, 0.8, FRAC_1_SQRT_2, u);
    let found = either_order(
        &mut m,
        &d,
        &[
            (arc, BlendSection::Round(0.8)),
            (straight, asym(&top, 0.9, 0.5)),
        ],
    );
    holds(
        found,
        c,
        taken(c, &straight_asym, 0.9, &round_arc, 0.8),
        "round arc",
    );
}

/// The refusal text of `request` on `s`.
fn refusal(m: &mut Model, s: &Shape, request: &[(Shape, BlendSection)]) -> String {
    request
        .iter()
        .fold(BlendRequest::new(), |r, (e, section)| {
            r.edge(e.clone(), section.clone())
        })
        .build(m, s, T)
        .expect_err("refused")
        .to_string()
}

/// The words every refusal of two bands beside an edge left sharp names.
const BESIDE_SHARP: &str = "a round on a rim's arc ending there in a plane through the rim's axis \
                            or, cutting, in a plane parallel to the axis that turns into the \
                            arc's own turn";

/// What the arc's band over its own turn does not take stays refused by
/// name, each beside a round of the other edge, the arc's band asymmetric
/// and circular:
/// - the flat short of the axis (`x = -1.5`), turning away from the arc:
///   the drum by the ends stands past the meridians, and past the straight
///   band's square ends;
/// - the flat leaning from the axis, a tenth of a radian;
/// - the cut drum standing on a plate, its foot's arc and straight edge
///   filled: past the flat off the axis there is no wall to fill against;
/// - the cut drum's top cut on a slant, its rim an ellipse;
/// - a bevel of the straight edge beside the arc: its prism stops square
///   at the drum.
#[test]
fn what_the_arc_s_own_turn_does_not_take_is_refused_by_name() {
    let both_ways = |m: &mut Model, s: &Shape, curved: &Shape, straight: &Shape, face: &Shape| {
        for request in [
            [
                (curved.clone(), asym(face, 1.0, 0.6)),
                (straight.clone(), BlendSection::Round(0.8)),
            ],
            [
                (curved.clone(), BlendSection::Round(0.8)),
                (straight.clone(), asym(face, 1.0, 0.6)),
            ],
        ] {
            let message = refusal(m, s, &request);
            assert!(message.contains(BESIDE_SHARP), "{message}");
        }
    };

    let mut m = Model::new();
    let (d, arc, straight, [top, ..]) = cut_drum(&mut m, -1.5);
    both_ways(&mut m, &d, &arc, &straight, &top);

    // The half-space behind the plane through (1.5, 0, 0) leaning a tenth
    // of a radian from the axis, cut away.
    let mut m = Model::new();
    let back = Frame::new(
        Point::new(0.0, 0.0, 0.0),
        Direction::Z,
        Direction::new(Vector::new(-1.0, 0.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    let drum = ogeom_algo::make_cylinder(&mut m, back, R, H, T)
        .unwrap()
        .shape;
    let lean = 0.1_f64;
    let up = Vector::new(lean.sin(), 0.0, lean.cos());
    let out = Vector::new(lean.cos(), 0.0, -lean.sin());
    let corner = Point::new(1.5, 0.0, 0.0) - out * 8.0 - Vector::new(0.0, 6.0, 0.0) - up * 3.0;
    let at = Frame::new(
        corner,
        Direction::new(up, T).unwrap(),
        Direction::new(out, T).unwrap(),
        T,
    )
    .unwrap();
    let away = ogeom_algo::make_box(&mut m, at, (8.0, 12.0, 12.0), T)
        .unwrap()
        .shape;
    let s = ogeom_bool::cut(&mut m, &drum, &away, T).unwrap().shape;
    let arc = edge_through(&m, &s, Point::new(R, 0.0, H));
    let straight = edge_through(&m, &s, Point::new(H.mul_add(lean.tan(), 1.5), 0.0, H));
    let top = face_at(&m, &s, Point::new(3.5, 0.0, H));
    both_ways(&mut m, &s, &arc, &straight, &top);

    let mut m = Model::new();
    let (d, ..) = cut_drum(&mut m, 1.5);
    let at = Frame::new(Point::new(-8.0, -8.0, -2.0), Direction::Z, Direction::X, T).unwrap();
    let plate = ogeom_algo::make_box(&mut m, at, (16.0, 16.0, 2.0), T)
        .unwrap()
        .shape;
    let s = ogeom_bool::fuse(&mut m, &d, &plate, T).unwrap().shape;
    let arc = edge_through(&m, &s, Point::new(R, 0.0, 0.0));
    let straight = edge_through(&m, &s, Point::new(1.5, 0.0, 0.0));
    let floor = face_at(&m, &s, Point::new(7.0, 0.0, 0.0));
    both_ways(&mut m, &s, &arc, &straight, &floor);

    // The half drum's top cut away above the plane through (0, 0, 3)
    // falling 0.2 along x.
    let mut m = Model::new();
    let (d, ..) = cut_drum(&mut m, 0.0);
    let tilt = Direction::new(Vector::new(0.2, 0.0, 1.0), T).unwrap();
    let plane = Frame::new(Point::new(0.0, 0.0, 3.0), tilt, Direction::Y, T).unwrap();
    let at = Frame::new(
        plane.to_world(Point::new(-10.0, -10.0, 0.0)),
        tilt,
        Direction::Y,
        T,
    )
    .unwrap();
    let lid = ogeom_algo::make_box(&mut m, at, (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let s = ogeom_bool::cut(&mut m, &d, &lid, T).unwrap().shape;
    let ellipse = edge_through(&m, &s, Point::new(R, 0.0, 2.0));
    let straight = edge_through(&m, &s, Point::new(0.0, 0.0, 3.0));
    let slant = face_at(&m, &s, Point::new(2.5, 0.0, 2.5));
    both_ways(&mut m, &s, &ellipse, &straight, &slant);

    let mut m = Model::new();
    let (d, arc, straight, [top, flat, _]) = cut_drum(&mut m, 1.5);
    let bevel = BlendSection::Chamfer(Chamfer::Distances {
        face: flat,
        on_face: 0.5,
        on_other: 0.9,
    });
    let message = refusal(
        &mut m,
        &d,
        &[(arc, asym(&top, 1.0, 0.6)), (straight, bevel)],
    );
    assert!(
        message.contains("its prism stops square there"),
        "{message}"
    );
}
