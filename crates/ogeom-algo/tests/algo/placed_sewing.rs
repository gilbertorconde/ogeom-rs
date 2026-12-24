//! Sewing faces where they stand: loose faces under a move, a turn, a
//! mirror, a scale or a chain of placements, all under one location,
//! each under datums of its own holding the same transforms, or half
//! under one and half under another, alone or beside unplaced faces they
//! join. Each closes into one shell facing out, of the closed-form volume
//! the placement gives, centred where it puts the shape's middle.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use std::f64::consts::{PI, TAU};

use ogeom_core::Tolerances;
use ogeom_geom::{CircleCurve, ConeSurface, CylinderSurface, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Axis, Circle, Cone, Cylinder, Direction, Frame, Plane, Point, Transform, Vector};
use ogeom_topo::{Location, Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn frame(z: f64, angle: f64) -> Frame {
    let x = Direction::new(Vector::new(angle.cos(), angle.sin(), 0.0), T).unwrap();
    Frame::new(Point::new(0.0, 0.0, z), Direction::Z, x, T).unwrap()
}

/// A whole circle about the z axis at height `z`, its curve starting at
/// `angle`.
fn ring(m: &mut Model, r: f64, z: f64, angle: f64) -> Shape {
    let c = Circle::new(frame(z, angle), r, T).unwrap();
    ogeom_algo::make_edge(m, CircleCurve::new(c).into(), (0.0, TAU), T)
        .unwrap()
        .shape
}

/// A seamless band from radius `ra` at z = 0 to `rb` at z = `h`, bounded
/// by its own two rims.
fn band(m: &mut Model, ra: f64, rb: f64, h: f64, low: &Shape, high: &Shape) -> Shape {
    let surface: SurfaceGeometry = if (ra - rb).abs() == 0.0 {
        CylinderSurface::new(Cylinder::new(frame(0.0, 0.0), ra, T).unwrap(), (0.0, h))
            .unwrap()
            .into()
    } else {
        ConeSurface::new(
            Cone::new(frame(0.0, 0.0), ra, (rb - ra).atan2(h), T).unwrap(),
            (0.0, h),
        )
        .unwrap()
        .into()
    };
    ogeom_algo::make_face_with_pcurves(m, surface, &[vec![low.clone()], vec![high.reversed()]], T)
        .unwrap()
        .shape
}

/// A flat cap on its own copy of a rim, facing up or down as asked.
fn cap(m: &mut Model, r: f64, z: f64, angle: f64, up: bool) -> Shape {
    let rim = ring(m, r, z, angle);
    let plane = PlaneSurface::new(Plane::new(frame(z, 0.0)));
    let face = ogeom_algo::make_face_with_pcurves(m, plane.into(), &[vec![rim]], T)
        .unwrap()
        .shape;
    if up { face } else { face.reversed() }
}

/// The loose faces of a body, its volume and its middle. A drum's and a
/// frustum's top rim starts half way round, where its band's top rim
/// does; `inward` turns both caps to face in.
fn body(m: &mut Model, kind: &str, inward: bool) -> (Vec<Shape>, f64, Point) {
    let (ra, rb, h) = match kind {
        "drum" => (2.0, 2.0, 3.0),
        "frustum" => (2.0, 1.0, 3.0),
        _ => return boxed(m),
    };
    let low = ring(m, ra, 0.0, 0.0);
    let high = ring(m, rb, h, PI);
    let wall = band(m, ra, rb, h, &low, &high);
    let faces = vec![
        cap(m, ra, 0.0, 0.0, inward),
        wall,
        cap(m, rb, h, PI, !inward),
    ];
    let volume = PI * h / 3.0 * (ra * ra + ra * rb + rb * rb);
    let middle =
        h * (ra * ra + 2.0 * ra * rb + 3.0 * rb * rb) / (4.0 * (ra * ra + ra * rb + rb * rb));
    (faces, volume, Point::new(0.0, 0.0, middle))
}

/// The six loose faces of a 2 by 3 by 4 box, each trimmed.
fn boxed(m: &mut Model) -> (Vec<Shape>, f64, Point) {
    let p = Point::new;
    let quads = [
        [p(0., 0., 0.), p(0., 3., 0.), p(2., 3., 0.), p(2., 0., 0.)],
        [p(0., 0., 4.), p(2., 0., 4.), p(2., 3., 4.), p(0., 3., 4.)],
        [p(0., 0., 0.), p(2., 0., 0.), p(2., 0., 4.), p(0., 0., 4.)],
        [p(0., 3., 0.), p(0., 3., 4.), p(2., 3., 4.), p(2., 3., 0.)],
        [p(0., 0., 0.), p(0., 0., 4.), p(0., 3., 4.), p(0., 3., 0.)],
        [p(2., 0., 0.), p(2., 3., 0.), p(2., 3., 4.), p(2., 0., 4.)],
    ];
    let faces = quads.iter().map(|q| plane_face(m, q)).collect();
    (faces, 24.0, Point::new(1.0, 1.5, 2.0))
}

fn plane_face(m: &mut Model, q: &[Point]) -> Shape {
    let (along, next) = (q[1] - q[0], q[2] - q[1]);
    let z = Direction::new(along.cross(next), T).unwrap();
    let x = Direction::new(along, T).unwrap();
    let plane = PlaneSurface::new(Plane::new(Frame::new(q[0], z, x, T).unwrap()));
    let wire = ogeom_algo::make_polygon(m, q, true, T).unwrap().shape;
    let edges = m.ordered_children_of(&wire).unwrap();
    ogeom_algo::make_face_with_pcurves(m, plane.into(), &[edges], T)
        .unwrap()
        .shape
}

/// Each kind of placement, as a chain of transforms, outermost first.
fn placements() -> Vec<(&'static str, Vec<Transform>)> {
    let turn = Transform::translation(Vector::new(10.0, -5.0, 3.0))
        * Transform::rotation(
            Axis::new(
                Point::ORIGIN,
                Direction::new(Vector::new(1.0, 2.0, 3.0), T).unwrap(),
            ),
            1.1,
        );
    let mirror = Transform::plane_mirror(Point::new(1.0, 0.0, 0.0), Direction::X);
    vec![
        (
            "move",
            vec![Transform::translation(Vector::new(7.0, -5.0, 3.0))],
        ),
        ("turn", vec![turn]),
        ("mirror", vec![mirror]),
        (
            "point mirror",
            vec![Transform::point_mirror(Point::new(2.0, -1.0, 0.5))],
        ),
        (
            "scale",
            vec![Transform::scaling(Point::new(1.0, 2.0, 3.0), 2.5, T).unwrap()],
        ),
        ("chain", vec![mirror, turn]),
    ]
}

/// One datum per transform of the chain, the first outermost.
fn location_of(m: &mut Model, chain: &[Transform]) -> Location {
    chain.iter().rev().fold(Location::identity(), |inner, t| {
        Location::of(m.add_datum(*t)).then(&inner)
    })
}

/// The faces placed by `chain`: all under one location (`"one"`), each
/// under datums of its own (`"own"`), or alternately under two (`"two"`);
/// with `beside`, the last face is an unplaced copy standing where it
/// would stand placed.
fn placed(
    m: &mut Model,
    faces: &[Shape],
    chain: &[Transform],
    how: &str,
    beside: bool,
) -> Vec<Shape> {
    let one = location_of(m, chain);
    let other = location_of(m, chain);
    let mut out = Vec::with_capacity(faces.len());
    for (i, face) in faces.iter().enumerate() {
        let at = match how {
            "one" => one.clone(),
            "own" => location_of(m, chain),
            _ if i % 2 == 0 => one.clone(),
            _ => other.clone(),
        };
        out.push(face.moved(&at));
    }
    if beside {
        let last = out.len() - 1;
        out[last] = ogeom_algo::baked_shape(m, &out[last], T).unwrap().shape;
    }
    out
}

/// The sewing closed one shell, valid, facing out, of `volume` within
/// `within` of it, its middle at `middle` within `within` of its size.
fn assert_sewn(
    m: &Model,
    sewn: &ogeom_algo::Sewn,
    volume: f64,
    middle: Point,
    within: f64,
    label: &str,
) {
    assert_eq!(sewn.shells.len(), 1, "{label}");
    assert!(
        sewn.free_edges.is_empty(),
        "{label}: {} free",
        sewn.free_edges.len()
    );
    assert_closed(m, &sewn.shells[0], volume, middle, within, label);
}

/// The shell is valid, faces out, and holds `volume` within `within` of
/// it, its middle at `middle` within `within` of its size.
fn assert_closed(m: &Model, shell: &Shape, volume: f64, middle: Point, within: f64, label: &str) {
    let diagnosis = ogeom_algo::check(m, shell, T).unwrap();
    assert!(diagnosis.is_valid(), "{label}: {diagnosis}");
    let fine = ogeom_mesh::Deflection {
        chord: 1e-3,
        ..ogeom_mesh::Deflection::default()
    };
    // Inward-facing is refused by name.
    let measured = ogeom_algo::volume_as_flagged(m, shell, fine, None, T)
        .unwrap_or_else(|e| panic!("{label}: {e}"));
    assert!(
        (measured.mass - volume).abs() <= within * volume,
        "{label}: volume {} for {volume}",
        measured.mass
    );
    assert!(
        measured.centre.distance(middle) <= within * volume.cbrt(),
        "{label}: centred at {:?} for {middle:?}",
        measured.centre
    );
}

/// Sew the body placed every way, by `sew` and by `sew_measured`.
fn sew_every_way(kind: &str, inward: bool, hows: &[&str], within: f64) {
    for (name, chain) in placements() {
        let t = chain.iter().fold(Transform::IDENTITY, |a, b| a * *b);
        let scale = t.scale_factor().abs();
        for how in hows {
            for beside in [false, true] {
                for measured in [false, true] {
                    let mut m = Model::new();
                    let (faces, volume, middle) = body(&mut m, kind, inward);
                    let faces = placed(&mut m, &faces, &chain, how, beside);
                    let label = format!("{kind} {name} {how} beside={beside} measured={measured}");
                    let sewn = if measured {
                        ogeom_algo::sew_measured(&mut m, &faces, T)
                    } else {
                        ogeom_algo::sew(&mut m, &faces, T)
                    }
                    .unwrap_or_else(|e| panic!("{label}: {e}"));
                    assert_sewn(
                        &m,
                        &sewn,
                        volume * scale.powi(3),
                        t.apply(middle),
                        within,
                        &label,
                    );
                }
            }
        }
    }
}

#[test]
fn a_placed_box_sews_where_it_stands() {
    // Planar faces: the volume and the middle are in closed form.
    sew_every_way("box", false, &["one", "own", "two"], 1e-9);
}

/// Drums and frustums, caps facing out and in, under every placement and
/// arrangement of datums, alone and beside an unplaced cap. A top rim
/// starts half way round: baked under a mirror, its trim once started at
/// the chart's first column, a diameter off its vertex, and the shell came
/// back facing in. The bands have no seam, so the volume is the mesh's,
/// within its chords.
#[test]
fn placed_drums_and_frustums_sew_where_they_stand() {
    for kind in ["drum", "frustum"] {
        for inward in [false, true] {
            sew_every_way(kind, inward, &["one", "own", "two"], 2e-3);
        }
    }
}

/// Two squares meeting along y = 0, the second's bottom split at (1, 0):
/// sewn across a gap, the first's top edge is split at that vertex and
/// joins both pieces, wherever the two stand.
#[test]
fn a_placed_edge_is_split_where_a_vertex_meets_it() {
    for (name, chain) in placements() {
        let mut m = Model::new();
        let p = |x: f64, y: f64| Point::new(x, y, 0.0);
        let a = plane_face(&mut m, &[p(0., -2.), p(2., -2.), p(2., 0.), p(0., 0.)]);
        let b = plane_face(
            &mut m,
            &[p(2., 0.), p(2., 2.), p(0., 2.), p(0., 0.), p(1., 0.)],
        );
        let at = location_of(&mut m, &chain);
        let sewn = ogeom_algo::sew_within(&mut m, &[a.moved(&at), b.moved(&at)], 1e-3, T).unwrap();
        assert_eq!(sewn.shells.len(), 1, "{name}");
        assert_eq!(sewn.joined, 2, "{name}");
        assert_eq!(sewn.free_edges.len(), 6, "{name}");
    }
}

/// A box's faces, three under one datum and three under another holding
/// the same move, or the second also through a datum holding the identity:
/// the two put the faces in one place, and the measured sewing closes the
/// box there.
#[test]
fn equal_placements_are_one_place() {
    for through_identity in [false, true] {
        let mut m = Model::new();
        let solid = ogeom_algo::make_box(&mut m, Frame::WORLD, (2.0, 3.0, 4.0), T)
            .unwrap()
            .shape;
        let t = Transform::translation(Vector::new(7.0, 0.0, 0.0));
        let a = Location::of(m.add_datum(t));
        let b = if through_identity {
            a.then(&Location::of(m.add_datum(Transform::IDENTITY)))
        } else {
            Location::of(m.add_datum(t))
        };
        let faces: Vec<Shape> = explore_unique(&m, &solid, ShapeType::Face)
            .unwrap()
            .iter()
            .enumerate()
            .map(|(i, f)| f.moved(if i < 3 { &a } else { &b }))
            .collect();
        let sewn = ogeom_algo::sew_measured(&mut m, &faces, T).unwrap();
        let label = format!("through identity: {through_identity}");
        assert_sewn(&m, &sewn, 24.0, Point::new(8.0, 1.5, 2.0), 1e-9, &label);
    }
}

/// A loose box whose world size is 2 by 3 by 4 under a scale of `s`, its
/// lid lifted by `lift` where it stands: stored at a size of `1 / |s|`.
fn box_lifted(m: &mut Model, s: f64, lift: f64) -> Vec<Shape> {
    let k = 1.0 / s.abs();
    let p = |x: f64, y: f64, z: f64| Point::new(x * k, y * k, z * k);
    let top = 4.0 + lift;
    let quads = [
        [p(0., 0., 0.), p(0., 3., 0.), p(2., 3., 0.), p(2., 0., 0.)],
        [
            p(0., 0., top),
            p(2., 0., top),
            p(2., 3., top),
            p(0., 3., top),
        ],
        [p(0., 0., 0.), p(2., 0., 0.), p(2., 0., 4.), p(0., 0., 4.)],
        [p(0., 3., 0.), p(0., 3., 4.), p(2., 3., 4.), p(2., 3., 0.)],
        [p(0., 0., 0.), p(0., 0., 4.), p(0., 3., 4.), p(0., 3., 0.)],
        [p(2., 0., 0.), p(2., 3., 0.), p(2., 3., 4.), p(2., 0., 4.)],
    ];
    quads.iter().map(|q| plane_face(m, q)).collect()
}

/// The widest tolerance a vertex of `shape` states.
fn widest_vertex(m: &Model, shape: &Shape) -> f64 {
    explore_unique(m, shape, ShapeType::Vertex)
        .unwrap()
        .iter()
        .filter_map(|v| m.node(v).and_then(|n| n.data().as_vertex()))
        .map(|v| v.tolerance.get())
        .fold(0.0, f64::max)
}

/// A box under a uniform scale, all its faces under one location, its lid
/// a world distance off. The gap asked for and the confusion distance are
/// distances where the box stands, and so is every tolerance the sewing
/// states: a lid within either joins and the shell checks clean, one
/// outside both stays apart. Two lids side by side, which nothing joins,
/// come back as given, still the stored faces under the scale. Sewn in the stored frame, a scale of 1000 once
/// joined a lid 5e-6 off at confusion and stated tolerances a thousandth of
/// the gaps they cover, and a scale of 1e-3 left a lid 5e-8 off open.
#[test]
fn a_scaled_box_sews_by_distances_where_it_stands() {
    let conf = T.confusion();
    for s in [1000.0, 1e-3, -2.0, 1.0 + 1e-9] {
        // (lift where it stands, gap asked for, whether it joins)
        for (lift, gap, joins) in [
            (conf * 0.5, 0.0, true),
            (conf * 50.0, 0.0, false),
            (5e-4, 1e-3, true),
            (2e-3, 1e-3, false),
        ] {
            for how in ["sew", "measured", "within"] {
                if (how == "within") != (gap > 0.0) {
                    continue;
                }
                let mut m = Model::new();
                let faces = box_lifted(&mut m, s, lift);
                let scale = Transform::scaling(Point::new(1.0, -2.0, 0.5), s, T).unwrap();
                let at = Location::of(m.add_datum(scale));
                let placed: Vec<Shape> = faces.iter().map(|f| f.moved(&at)).collect();
                let label = format!("scale {s} lift {lift:e} gap {gap:e} {how}");
                let sewn = match how {
                    "sew" => ogeom_algo::sew(&mut m, &placed, T),
                    "measured" => ogeom_algo::sew_measured(&mut m, &placed, T),
                    _ => ogeom_algo::sew_within(&mut m, &placed, gap, T),
                }
                .unwrap_or_else(|e| panic!("{label}: {e}"));
                if !joins {
                    assert!(!sewn.free_edges.is_empty(), "{label}: joined");
                    continue;
                }
                let k = 1.0 / s.abs();
                let middle = scale.apply(Point::new(k, 1.5 * k, 2.0 * k));
                assert_sewn(&m, &sewn, 24.0, middle, 2e-4, &label);
                let widest = widest_vertex(&m, &sewn.shells[0]);
                assert!(
                    widest >= lift && widest <= lift + 1e-6,
                    "{label}: a vertex states {widest:e} for a gap of {lift:e}"
                );
            }
        }
        let mut m = Model::new();
        let lid = box_lifted(&mut m, s, 0.0).swap_remove(1);
        let beside = box_lifted(&mut m, s, 1.0).swap_remove(1);
        let scale = Transform::scaling(Point::new(1.0, -2.0, 0.5), s, T).unwrap();
        let at = Location::of(m.add_datum(scale));
        let given = [lid.moved(&at), beside.moved(&at)];
        let sewn = ogeom_algo::sew(&mut m, &given, T).unwrap();
        assert_eq!(sewn.joined, 0, "scale {s}");
        let back: Vec<Shape> = sewn
            .shells
            .iter()
            .flat_map(|shell| explore_unique(&m, shell, ShapeType::Face).unwrap())
            .collect();
        assert_eq!(back.len(), 2, "scale {s}");
        for face in &given {
            assert!(back.contains(face), "scale {s}: a face came back rebuilt");
        }
    }
}

/// Whether two shells share an edge node.
fn share_an_edge(m: &Model, a: &Shape, b: &Shape) -> bool {
    let of = |s: &Shape| -> Vec<_> {
        explore_unique(m, s, ShapeType::Edge)
            .unwrap()
            .iter()
            .map(Shape::node)
            .collect()
    };
    let theirs = of(b);
    of(a).iter().any(|e| theirs.contains(e))
}

/// Copies of one closed box shell put in one place: under two datums
/// holding the same move, under one placement given twice, under a datum
/// holding the identity beside none, and three under equal datums. Each
/// copy is an instance of its own and comes back a shell of its own,
/// closed, of the box's volume, sharing no edge with another: joined by
/// where they stood, two copies once came back one shell of twelve faces,
/// every edge walked four times. Faces of one box under the two datums,
/// each given once, are one box.
#[test]
fn copies_of_a_shell_in_one_place_stay_apart() {
    let t = Transform::translation(Vector::new(7.0, 0.0, 0.0));
    for case in [
        "equal datums",
        "one placement twice",
        "identity beside none",
        "three",
    ] {
        for measured in [false, true] {
            let mut m = Model::new();
            let (faces, _, _) = boxed(&mut m);
            let shell = ogeom_algo::sew(&mut m, &faces, T).unwrap().shells[0].clone();
            let a = Location::of(m.add_datum(t));
            let copies: Vec<Location> = match case {
                "equal datums" => vec![a.clone(), Location::of(m.add_datum(t))],
                "one placement twice" => vec![a.clone(), a.clone()],
                "identity beside none" => vec![
                    Location::identity(),
                    Location::of(m.add_datum(Transform::IDENTITY)),
                ],
                _ => vec![
                    a.clone(),
                    Location::of(m.add_datum(t)),
                    Location::of(m.add_datum(t)),
                ],
            };
            let mut given = Vec::new();
            for at in &copies {
                given.extend(
                    ogeom_topo::explore(
                        &m,
                        &shell.moved(at),
                        ogeom_topo::Filter::OfType(ShapeType::Face),
                    )
                    .unwrap(),
                );
            }
            let sewn = if measured {
                ogeom_algo::sew_measured(&mut m, &given, T)
            } else {
                ogeom_algo::sew(&mut m, &given, T)
            }
            .unwrap();
            let label = format!("{case} measured={measured}");
            assert_eq!(sewn.shells.len(), copies.len(), "{label}");
            assert_eq!(sewn.joined, 0, "{label}");
            let middle = copies[0]
                .composed(m.datums())
                .unwrap()
                .apply(Point::new(1.0, 1.5, 2.0));
            for (i, shell) in sewn.shells.iter().enumerate() {
                assert_closed(&m, shell, 24.0, middle, 1e-9, &label);
                for other in &sewn.shells[i + 1..] {
                    assert!(
                        !share_an_edge(&m, shell, other),
                        "{label}: copies share an edge"
                    );
                }
            }
        }
    }
}

/// Two copies of an open box, its lid missing, under two datums holding
/// one move, beside the lid unplaced where they put it. The lid closes
/// one copy; the other stays open by its rim, and the two share nothing.
#[test]
fn open_copies_beside_a_loose_face_stay_apart() {
    let t = Transform::translation(Vector::new(7.0, 0.0, 0.0));
    let mut m = Model::new();
    let (mut faces, _, _) = boxed(&mut m);
    let lid = faces.remove(1);
    let open = ogeom_algo::sew(&mut m, &faces, T).unwrap().shells[0].clone();
    let a = Location::of(m.add_datum(t));
    let b = Location::of(m.add_datum(t));
    let mut given = Vec::new();
    for at in [&a, &b] {
        given.extend(
            ogeom_topo::explore(
                &m,
                &open.moved(at),
                ogeom_topo::Filter::OfType(ShapeType::Face),
            )
            .unwrap(),
        );
    }
    given.push(
        ogeom_algo::baked_shape(&mut m, &lid.moved(&a), T)
            .unwrap()
            .shape,
    );
    for measured in [false, true] {
        let mut m = m.clone();
        let sewn = if measured {
            ogeom_algo::sew_measured(&mut m, &given, T)
        } else {
            ogeom_algo::sew(&mut m, &given, T)
        }
        .unwrap();
        assert_eq!(sewn.shells.len(), 2, "measured={measured}");
        assert_eq!(sewn.joined, 4, "measured={measured}");
        assert_eq!(sewn.free_edges.len(), 4, "measured={measured}");
        let closed: Vec<&Shape> = sewn
            .shells
            .iter()
            .filter(|s| explore_unique(&m, s, ShapeType::Face).unwrap().len() == 6)
            .collect();
        assert_eq!(closed.len(), 1, "measured={measured}");
        assert_closed(
            &m,
            closed[0],
            24.0,
            Point::new(8.0, 1.5, 2.0),
            1e-9,
            "the closed copy",
        );
        assert!(!share_an_edge(&m, &sewn.shells[0], &sewn.shells[1]));
    }
}

/// The six loose walls of a 2 by 3 by 4 box with its low corner at `x` on
/// the x axis.
fn box_at(m: &mut Model, x: f64) -> Vec<Shape> {
    let p = |a: f64, b: f64, c: f64| Point::new(a + x, b, c);
    let quads = [
        [p(0., 0., 0.), p(0., 3., 0.), p(2., 3., 0.), p(2., 0., 0.)],
        [p(0., 0., 4.), p(2., 0., 4.), p(2., 3., 4.), p(0., 3., 4.)],
        [p(0., 0., 0.), p(2., 0., 0.), p(2., 0., 4.), p(0., 0., 4.)],
        [p(0., 3., 0.), p(0., 3., 4.), p(2., 3., 4.), p(2., 3., 0.)],
        [p(0., 0., 0.), p(0., 0., 4.), p(0., 3., 4.), p(0., 3., 0.)],
        [p(2., 0., 0.), p(2., 3., 0.), p(2., 3., 4.), p(2., 0., 4.)],
    ];
    quads.iter().map(|q| plane_face(m, q)).collect()
}

/// Two loose boxes side by side, the second given its five other walls
/// and the first's wall between them again, reversed: one wall seen from
/// both cells. Either box first, by `sew` and `sew_measured`, unplaced,
/// under one move, or under one move beside a copy of the first box
/// elsewhere, which has them baked: the twelve faces close one shell
/// holding both cells.
fn sew_a_wall_given_both_ways_round(how: &str) {
    let up = Transform::translation(Vector::new(0.0, 9.0, 0.0));
    let down = Transform::translation(Vector::new(0.0, -9.0, 0.0));
    for first_box_first in [true, false] {
        for measured in [false, true] {
            let mut m = Model::new();
            let a = box_at(&mut m, 0.0);
            let mut b = box_at(&mut m, 2.0);
            b.remove(4);
            b.push(a[5].reversed());
            let (first, second) = if first_box_first { (&a, &b) } else { (&b, &a) };
            let mut given: Vec<Shape> = first.iter().chain(second.iter()).cloned().collect();
            let mut shift = Vector::new(0.0, 0.0, 0.0);
            if how != "unplaced" {
                let at = Location::of(m.add_datum(up));
                given = given.iter().map(|f| f.moved(&at)).collect();
                shift = Vector::new(0.0, 9.0, 0.0);
            }
            if how == "moved beside a copy" {
                let at = Location::of(m.add_datum(down));
                given.extend(a.iter().map(|f| f.moved(&at)));
            }
            let sewn = if measured {
                ogeom_algo::sew_measured(&mut m, &given, T)
            } else {
                ogeom_algo::sew(&mut m, &given, T)
            }
            .unwrap();
            let label = format!("{how} first_box_first={first_box_first} measured={measured}");
            assert!(sewn.free_edges.is_empty(), "{label}");
            let cells: Vec<&Shape> = sewn
                .shells
                .iter()
                .filter(|s| explore_unique(&m, s, ShapeType::Face).unwrap().len() == 12)
                .collect();
            assert_eq!(cells.len(), 1, "{label}");
            assert_eq!(
                sewn.shells.len(),
                if how == "moved beside a copy" { 2 } else { 1 },
                "{label}"
            );
            assert_closed(
                &m,
                cells[0],
                48.0,
                Point::new(2.0, 1.5, 2.0) + shift,
                1e-9,
                &label,
            );
        }
    }
}

/// Counted as a second copy of the wall, the reversed face was sewn to
/// nothing and both cells stayed open.
#[test]
fn a_wall_given_both_ways_round_closes_both_cells() {
    sew_a_wall_given_both_ways_round("unplaced");
}

/// Placed, the faces came back with the wall where it stood and the rest
/// where they were stored; baked, the reversed face came back facing as
/// the first, and the shell held 64.
#[test]
fn a_placed_wall_given_both_ways_round_closes_both_cells() {
    sew_a_wall_given_both_ways_round("moved");
    sew_a_wall_given_both_ways_round("moved beside a copy");
}
