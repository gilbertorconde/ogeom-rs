//! Healing shapes that stand under placements: loose bodies under every
//! kind of placement heal where they stand, and a compound keeps its
//! solids as they are, placed where they stand, while its loose faces and
//! shells are sewn.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use std::f64::consts::{PI, TAU};

use ogeom_core::Tolerances;
use ogeom_doc::{Colour, Document};
use ogeom_geom::{CircleCurve, ConeSurface, CylinderSurface, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Axis, Circle, Cone, Cylinder, Direction, Frame, Plane, Point, Transform, Vector};
use ogeom_topo::{Filter, Location, Model, Shape, ShapeType, explore, explore_unique};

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

/// The loose faces of a drum or a frustum whose top rims start half way
/// round, its caps facing in where `inward`, or of a 2 by 3 by 4 box; with
/// the volume and middle each has unplaced.
fn body(m: &mut Model, kind: &str, inward: bool) -> (Vec<Shape>, f64, Point) {
    let (ra, rb, h): (f64, f64, f64) = match kind {
        "drum" => (2.0, 2.0, 3.0),
        "frustum" => (2.0, 1.0, 3.0),
        _ => {
            let faces = loose_box(m, Vector::new(0.0, 0.0, 0.0));
            return (faces, 24.0, Point::new(1.0, 1.5, 2.0));
        }
    };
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
    let low = ring(m, ra, 0.0, 0.0);
    let high = ring(m, rb, h, PI);
    let wall =
        ogeom_algo::make_face_with_pcurves(m, surface, &[vec![low], vec![high.reversed()]], T)
            .unwrap()
            .shape;
    let mut cap = |r: f64, z: f64, angle: f64, up: bool| {
        let rim = ring(m, r, z, angle);
        let plane = PlaneSurface::new(Plane::new(frame(z, 0.0)));
        let face = ogeom_algo::make_face_with_pcurves(m, plane.into(), &[vec![rim]], T)
            .unwrap()
            .shape;
        if up { face } else { face.reversed() }
    };
    let faces = vec![cap(ra, 0.0, 0.0, inward), wall, cap(rb, h, PI, !inward)];
    let volume = PI * h / 3.0 * (ra * ra + ra * rb + rb * rb);
    let middle =
        h * (ra * ra + 2.0 * ra * rb + 3.0 * rb * rb) / (4.0 * (ra * ra + ra * rb + rb * rb));
    (faces, volume, Point::new(0.0, 0.0, middle))
}

/// The six loose faces of a 2 by 3 by 4 box with a corner at `corner`.
fn loose_box(m: &mut Model, corner: Vector) -> Vec<Shape> {
    let p = |x: f64, y: f64, z: f64| Point::new(x, y, z) + corner;
    let quads = [
        [p(0., 0., 0.), p(0., 3., 0.), p(2., 3., 0.), p(2., 0., 0.)],
        [p(0., 0., 4.), p(2., 0., 4.), p(2., 3., 4.), p(0., 3., 4.)],
        [p(0., 0., 0.), p(2., 0., 0.), p(2., 0., 4.), p(0., 0., 4.)],
        [p(0., 3., 0.), p(0., 3., 4.), p(2., 3., 4.), p(2., 3., 0.)],
        [p(0., 0., 0.), p(0., 0., 4.), p(0., 3., 4.), p(0., 3., 0.)],
        [p(2., 0., 0.), p(2., 3., 0.), p(2., 3., 4.), p(2., 0., 4.)],
    ];
    quads
        .iter()
        .map(|q| {
            let (along, next) = (q[1] - q[0], q[2] - q[1]);
            let z = Direction::new(along.cross(next), T).unwrap();
            let x = Direction::new(along, T).unwrap();
            let plane = PlaneSurface::new(Plane::new(Frame::new(q[0], z, x, T).unwrap()));
            let wire = ogeom_algo::make_polygon(m, q, true, T).unwrap().shape;
            let edges = m.ordered_children_of(&wire).unwrap();
            ogeom_algo::make_face_with_pcurves(m, plane.into(), &[edges], T)
                .unwrap()
                .shape
        })
        .collect()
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

fn composed(chain: &[Transform]) -> Transform {
    chain.iter().fold(Transform::IDENTITY, |a, b| a * *b)
}

/// The body's faces placed by `chain`, as one shell placed whole
/// (`"whole"`), as a shell of faces each under datums of their own
/// (`"own"`), or as a compound of faces alternately under two locations
/// (`"two"`); with `beside`, the last face an unplaced copy standing where
/// it would stand placed.
fn placed_body(
    m: &mut Model,
    faces: &[Shape],
    chain: &[Transform],
    how: &str,
    beside: bool,
) -> Shape {
    if how == "whole" && !beside {
        let at = location_of(m, chain);
        return m.add_shell(faces).unwrap().moved(&at);
    }
    let one = location_of(m, chain);
    let other = location_of(m, chain);
    let mut each = Vec::with_capacity(faces.len());
    for (i, face) in faces.iter().enumerate() {
        let at = match how {
            "own" => location_of(m, chain),
            "two" if i % 2 == 1 => other.clone(),
            _ => one.clone(),
        };
        each.push(face.moved(&at));
    }
    if beside {
        let last = each.len() - 1;
        each[last] = ogeom_algo::baked_shape(m, &each[last], T).unwrap().shape;
    }
    if how == "two" {
        m.add_compound(&each).unwrap()
    } else {
        m.add_shell(&each).unwrap()
    }
}

/// Healed, the body is one closed shell, valid, facing out of its
/// closed-form volume and centred at `middle`.
fn assert_healed(m: &mut Model, shape: &Shape, volume: f64, middle: Point, label: &str) {
    let fixed = ogeom_heal::fix_shape(m, shape, T).unwrap_or_else(|e| panic!("{label}: {e}"));
    assert!(
        fixed.report.after.is_valid(),
        "{label}: {}",
        fixed.report.after
    );
    assert!(fixed.report.free_bounds.is_empty(), "{label}");
    let shells = explore_unique(m, &fixed.shape, ShapeType::Shell).unwrap();
    assert_eq!(shells.len(), 1, "{label}");
    // Closed form over analytic faces and circular trims; facing in is
    // refused by name.
    let measured = ogeom_algo::volume_as_flagged(m, &fixed.shape, Default::default(), None, T)
        .unwrap_or_else(|e| panic!("{label}: {e}"));
    approx::assert_relative_eq!(measured.mass, volume, max_relative = 1e-9);
    assert!(
        measured.centre.distance(middle) <= 1e-9 * volume.cbrt(),
        "{label}: centred at {:?} for {middle:?}",
        measured.centre
    );
}

fn heal_every_way(kinds: &[&str], hows: &[&str]) {
    for kind in kinds {
        for inward in [false, true] {
            if *kind == "box" && inward {
                continue;
            }
            for (name, chain) in placements() {
                let t = composed(&chain);
                let scale = t.scale_factor().abs();
                for how in hows {
                    for beside in [false, true] {
                        let mut m = Model::new();
                        let (faces, volume, middle) = body(&mut m, kind, inward);
                        let shape = placed_body(&mut m, &faces, &chain, how, beside);
                        let label = format!("{kind} inward={inward} {name} {how} beside={beside}");
                        assert_healed(
                            &mut m,
                            &shape,
                            volume * scale.powi(3),
                            t.apply(middle),
                            &label,
                        );
                    }
                }
            }
        }
    }
}

/// Drums, frustums and boxes under every placement and every arrangement
/// of datums, alone and beside an unplaced face.
#[test]
fn placed_bodies_heal_where_they_stand() {
    heal_every_way(&["drum", "frustum", "box"], &["whole", "own", "two"]);
}

fn solids(m: &Model, shape: &Shape) -> Vec<Shape> {
    explore(m, shape, Filter::OfType(ShapeType::Solid)).unwrap()
}

fn volume_of(m: &Model, shapes: &[Shape]) -> f64 {
    shapes
        .iter()
        .map(|s| {
            ogeom_algo::volume_as_flagged(m, s, Default::default(), None, T)
                .unwrap()
                .mass
        })
        .sum()
}

/// One box solid placed twice in a compound, alone, beside a loose shell
/// and beside loose faces: the two solids come back as they were, the same
/// nodes where they stood, of twice the box's volume, and the loose shell
/// or faces are sewn closed beside them.
#[test]
fn a_compound_keeps_its_solids_and_sews_the_rest() {
    for (name, chain) in placements() {
        for extra in ["nothing", "a shell", "faces"] {
            let mut m = Model::new();
            let solid = ogeom_algo::make_box(&mut m, Frame::WORLD, (2.0, 3.0, 4.0), T)
                .unwrap()
                .shape;
            let scale = composed(&chain).scale_factor().abs();
            let a = location_of(&mut m, &chain);
            let up = Location::of(m.add_datum(Transform::translation(Vector::new(0.0, 20.0, 0.0))));
            let b = up.then(&a);
            let mut members = vec![solid.moved(&a), solid.moved(&b)];
            let faces = loose_box(&mut m, Vector::new(-30.0, 0.0, 0.0));
            match extra {
                "a shell" => members.push(m.add_shell(&faces).unwrap()),
                "faces" => members.extend(faces),
                _ => {}
            }
            let root = m.add_compound(&members).unwrap();
            let label = format!("{name} beside {extra}");
            let fixed =
                ogeom_heal::fix_shape(&mut m, &root, T).unwrap_or_else(|e| panic!("{label}: {e}"));
            assert!(
                fixed.report.after.is_valid(),
                "{label}: {}",
                fixed.report.after
            );
            let kept = solids(&m, &fixed.shape);
            assert_eq!(kept, members[..2].to_vec(), "{label}");
            approx::assert_relative_eq!(
                volume_of(&m, &kept),
                48.0 * scale.powi(3),
                max_relative = 1e-9
            );
            let shells: Vec<Shape> = m
                .children_of(&fixed.shape)
                .unwrap()
                .into_iter()
                .filter(|s| m.kind_of(s).unwrap() == ShapeType::Shell)
                .collect();
            if extra == "nothing" {
                assert!(shells.is_empty(), "{label}");
            } else {
                assert_eq!(shells.len(), 1, "{label}");
                assert!(
                    ogeom_algo::is_shell_closed(&m, &shells[0]).unwrap(),
                    "{label}"
                );
                approx::assert_relative_eq!(volume_of(&m, &shells), 24.0, max_relative = 1e-9);
            }
        }
    }
}

const RED: Colour = Colour::rgb(1.0, 0.0, 0.0);

/// A red box placed twice, once turned, and a cylinder placed once: as
/// an assembly of instances, or, `flat`, as one part holding the three
/// placed solids, the way IGES writes them.
fn assembly(flat: bool) -> Document {
    let mut document = Document::new();
    let model = document.model_mut();
    let block = ogeom_algo::make_box(model, Frame::WORLD, (2.0, 3.0, 4.0), T)
        .unwrap()
        .shape;
    let pin = ogeom_algo::make_cylinder(model, Frame::WORLD, 1.0, 5.0, T)
        .unwrap()
        .shape;
    let turn = Transform::translation(Vector::new(0.0, 10.0, 0.0))
        * Transform::rotation(Axis::new(Point::ORIGIN, Direction::Z), 0.5);
    let placed = [
        (block.clone(), Transform::IDENTITY, "a"),
        (block.clone(), turn, "b"),
        (
            pin.clone(),
            Transform::translation(Vector::new(10.0, 0.0, 0.0)),
            "c",
        ),
    ];
    if flat {
        let model = document.model_mut();
        let members: Vec<Shape> = placed
            .iter()
            .map(|(shape, at, _)| shape.moved(&Location::of(model.add_datum(*at))))
            .collect();
        let all = model.add_compound(&members).unwrap();
        document.set_colour(&block, RED);
        document.add_part("top", all);
        return document;
    }
    let block = document.add_part("block", block);
    let pin = document.add_part("pin", pin);
    document.set_product_colour(block, RED).unwrap();
    let top = document.add_assembly("top");
    for ((_, at, name), product) in placed.into_iter().zip([block, block, pin]) {
        document
            .add_instance(top, product, at, Some(name.into()))
            .unwrap();
    }
    document
}

/// The assembly written to STEP and to IGES and read back, healed as one
/// compound of its occurrences: every solid comes back as it stood, the
/// same node under the same placement, so it keeps the colour and name
/// keyed to it, and the volumes are the parts' closed forms.
#[test]
fn an_assembly_read_back_keeps_its_solids() {
    for format in ["step", "iges"] {
        let mut back = if format == "step" {
            let text = ogeom_io::write_step(&assembly(false), T).unwrap();
            ogeom_io::read_step(&text, T).unwrap().document
        } else {
            let text = ogeom_io::write_iges(&assembly(true), T).unwrap();
            ogeom_io::read_iges(&text, T).unwrap().document
        };
        let mut shapes = Vec::new();
        let mut coloured = Vec::new();
        for root in back.roots() {
            for o in back.occurrences_of(root).unwrap() {
                for solid in solids(back.model(), &o.shape) {
                    let colour = back.resolved_occurrence_colour(&o, &solid);
                    coloured.push((solid, colour));
                }
                shapes.push(o.shape);
            }
        }
        let before: Vec<Shape> = coloured.iter().map(|(s, _)| s.clone()).collect();
        assert_eq!(before.len(), 3, "{format}");
        let red = coloured.iter().filter(|(_, c)| *c == Some(RED)).count();
        assert_eq!(red, 2, "{format}");
        let named: Vec<Option<String>> = before
            .iter()
            .map(|s| back.name_of(s).map(str::to_owned))
            .collect();
        let model = back.model_mut();
        let root = model.add_compound(&shapes).unwrap();
        let fixed =
            ogeom_heal::fix_shape(model, &root, T).unwrap_or_else(|e| panic!("{format}: {e}"));
        assert!(
            fixed.report.after.is_valid(),
            "{format}: {}",
            fixed.report.after
        );
        let after = solids(back.model(), &fixed.shape);
        assert_eq!(after, before, "{format}");
        let names: Vec<Option<String>> = after
            .iter()
            .map(|s| back.name_of(s).map(str::to_owned))
            .collect();
        assert_eq!(names, named, "{format}");
        approx::assert_relative_eq!(
            volume_of(back.model(), &after),
            48.0 + 5.0 * PI,
            max_relative = 1e-9
        );
    }
}

/// A box under a datum holding the identity, and one also placed by such
/// a datum inside: the report counts each placement dropped.
#[test]
fn placements_that_move_nothing_are_counted_as_dropped() {
    for inner in [false, true] {
        let mut m = Model::new();
        let solid = ogeom_algo::make_box(&mut m, Frame::WORLD, (2.0, 3.0, 4.0), T)
            .unwrap()
            .shape;
        let still = Location::of(m.add_datum(Transform::IDENTITY));
        let shape = if inner {
            let again = Location::of(m.add_datum(Transform::IDENTITY));
            let held = m.add_compound(&[solid.moved(&again)]).unwrap();
            held.moved(&still)
        } else {
            solid.moved(&still)
        };
        let fixed = ogeom_heal::fix_shape(&mut m, &shape, T).unwrap();
        assert_eq!(fixed.report.placements_dropped, 1 + usize::from(inner));
        let plain = ogeom_heal::fix_shape(&mut m, &solid, T).unwrap();
        assert_eq!(plain.report.placements_dropped, 0);
    }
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

/// A loose box under a uniform scale, its faces in a compound under one
/// location, its lid half the confusion distance off where it stands:
/// healed, it closes, valid, stating no tolerance wider than the gap
/// needs. Sewn in the stored frame, the lid of a box under a scale of
/// 1e-3 was a thousand confusion distances off and stayed open.
#[test]
fn a_scaled_box_heals_by_distances_where_it_stands() {
    let lift = T.confusion() * 0.5;
    for s in [1000.0_f64, 1e-3, -2.0, 1.0 + 1e-9] {
        let mut m = Model::new();
        let k = 1.0 / s.abs();
        let faces = loose_box(&mut m, Vector::new(0.0, 0.0, 0.0));
        // Stored at 1 / |s|, the lid lifted by `lift / |s|`.
        let shrink = Transform::scaling(Point::ORIGIN, k, T).unwrap();
        let mut stored: Vec<Shape> = faces
            .iter()
            .map(|f| {
                let at = Location::of(m.add_datum(shrink));
                ogeom_algo::baked_shape(&mut m, &f.moved(&at), T)
                    .unwrap()
                    .shape
            })
            .collect();
        let up = Location::of(m.add_datum(Transform::translation(Vector::new(0.0, 0.0, lift * k))));
        stored[1] = ogeom_algo::baked_shape(&mut m, &stored[1].moved(&up), T)
            .unwrap()
            .shape;
        let scale = Transform::scaling(Point::new(1.0, -2.0, 0.5), s, T).unwrap();
        let at = Location::of(m.add_datum(scale));
        let placed: Vec<Shape> = stored.iter().map(|f| f.moved(&at)).collect();
        let root = m.add_compound(&placed).unwrap();
        let label = format!("scale {s}");
        let fixed =
            ogeom_heal::fix_shape(&mut m, &root, T).unwrap_or_else(|e| panic!("{label}: {e}"));
        assert!(
            fixed.report.after.is_valid(),
            "{label}: {}",
            fixed.report.after
        );
        assert!(fixed.report.free_bounds.is_empty(), "{label}");
        let shells = explore_unique(&m, &fixed.shape, ShapeType::Shell).unwrap();
        assert_eq!(shells.len(), 1, "{label}");
        // The lid's lift is in the volume, a few confusion distances.
        let measured = ogeom_algo::volume_as_flagged(&m, &fixed.shape, Default::default(), None, T)
            .unwrap_or_else(|e| panic!("{label}: {e}"));
        approx::assert_relative_eq!(measured.mass, 24.0, max_relative = 1e-7);
        let middle = scale.apply(Point::new(k, 1.5 * k, 2.0 * k));
        assert!(measured.centre.distance(middle) <= 1e-6, "{label}");
        let widest = widest_vertex(&m, &fixed.shape);
        assert!(widest <= 1e-6, "{label}: a vertex states {widest:e}");
    }
}

/// Two copies of one closed box shell in a compound, under two datums
/// holding one move, as members or each inside a compound of its own:
/// healed, they stay two closed shells sharing no edge, where joined by
/// where they stood they came back one shell of twelve faces.
#[test]
fn copies_of_a_shell_in_a_compound_stay_apart() {
    for nested in [false, true] {
        let mut m = Model::new();
        let faces = loose_box(&mut m, Vector::new(0.0, 0.0, 0.0));
        let shell = ogeom_algo::sew(&mut m, &faces, T).unwrap().shells[0].clone();
        let t = Transform::translation(Vector::new(7.0, 0.0, 0.0));
        let mut members = Vec::new();
        for _ in 0..2 {
            let at = Location::of(m.add_datum(t));
            members.push(if nested {
                m.add_compound(std::slice::from_ref(&shell))
                    .unwrap()
                    .moved(&at)
            } else {
                shell.moved(&at)
            });
        }
        let root = m.add_compound(&members).unwrap();
        let label = format!("nested={nested}");
        let fixed =
            ogeom_heal::fix_shape(&mut m, &root, T).unwrap_or_else(|e| panic!("{label}: {e}"));
        assert!(
            fixed.report.after.is_valid(),
            "{label}: {}",
            fixed.report.after
        );
        assert!(fixed.report.free_bounds.is_empty(), "{label}");
        let shells = explore(&m, &fixed.shape, Filter::OfType(ShapeType::Shell)).unwrap();
        assert_eq!(shells.len(), 2, "{label}");
        let edges = |s: &Shape| -> Vec<_> {
            explore_unique(&m, s, ShapeType::Edge)
                .unwrap()
                .iter()
                .map(Shape::node)
                .collect()
        };
        let (a, b) = (edges(&shells[0]), edges(&shells[1]));
        assert!(
            !a.iter().any(|e| b.contains(e)),
            "{label}: the copies share an edge"
        );
        for shell in &shells {
            assert_eq!(
                explore_unique(&m, shell, ShapeType::Face).unwrap().len(),
                6,
                "{label}"
            );
            assert!(ogeom_algo::is_shell_closed(&m, shell).unwrap(), "{label}");
        }
        approx::assert_relative_eq!(volume_of(&m, &shells), 48.0, max_relative = 1e-9);
    }
}

/// A box solid missing its lid, in a compound beside the lid it lost: the
/// lid walks the opening's edges, so over the compound no edge is free,
/// but the solid is open. The report names the solid's opening, a closed
/// contour of its four rim edges, and the loose lid's own rim beside it.
#[test]
fn an_open_solid_beside_its_lid_reports_its_opening() {
    let mut m = Model::new();
    let solid = ogeom_algo::make_box(&mut m, Frame::WORLD, (2.0, 3.0, 4.0), T)
        .unwrap()
        .shape;
    let faces = explore_unique(&m, &solid, ShapeType::Face).unwrap();
    let is_lid = |f: &Shape| {
        explore_unique(&m, f, ShapeType::Vertex)
            .unwrap()
            .iter()
            .all(|v| m.node(v).unwrap().data().as_vertex().unwrap().point.z > 3.9)
    };
    let lid = faces.iter().find(|f| is_lid(f)).unwrap().clone();
    let rest: Vec<Shape> = faces.iter().filter(|f| **f != lid).cloned().collect();
    let shell = m.add_shell(&rest).unwrap();
    let open = m.add_solid(&[shell]).unwrap();
    let root = m.add_compound(&[open.clone(), lid.clone()]).unwrap();
    let fixed = ogeom_heal::fix_shape(&mut m, &root, T).unwrap();
    let bounds = &fixed.report.free_bounds;
    assert!(bounds.open.is_empty());
    assert_eq!(bounds.closed.len(), 2, "{bounds:?}");
    let kept = solids(&m, &fixed.shape);
    assert_eq!(kept.len(), 1);
    let rim: Vec<_> = explore_unique(&m, &lid, ShapeType::Edge)
        .unwrap()
        .iter()
        .map(Shape::node)
        .collect();
    for contour in &bounds.closed {
        assert_eq!(contour.len(), 4);
        assert!(contour.iter().all(|e| rim.contains(&e.node())));
    }
}

/// Two loose boxes side by side in a compound, the second given its five
/// other walls and the first's wall between them again, reversed, as loose
/// faces either box first, or as two shells: healed, one valid shell of
/// twelve faces holds both cells, with no free bounds. Taken as a repeat
/// of the first wall, the reversed face was dropped and both cells were
/// left open.
#[test]
fn a_wall_given_both_ways_round_heals_closed() {
    for how in ["faces", "shells"] {
        for first_box_first in [true, false] {
            let mut m = Model::new();
            let a = loose_box(&mut m, Vector::new(0.0, 0.0, 0.0));
            let mut b = loose_box(&mut m, Vector::new(2.0, 0.0, 0.0));
            b.remove(4);
            b.push(a[5].reversed());
            let (first, second) = if first_box_first { (&a, &b) } else { (&b, &a) };
            let members: Vec<Shape> = if how == "faces" {
                first.iter().chain(second.iter()).cloned().collect()
            } else {
                vec![m.add_shell(first).unwrap(), m.add_shell(second).unwrap()]
            };
            let root = m.add_compound(&members).unwrap();
            let label = format!("{how} first_box_first={first_box_first}");
            let fixed =
                ogeom_heal::fix_shape(&mut m, &root, T).unwrap_or_else(|e| panic!("{label}: {e}"));
            assert!(
                fixed.report.after.is_valid(),
                "{label}: {}",
                fixed.report.after
            );
            assert!(fixed.report.free_bounds.is_empty(), "{label}");
            let shells = explore(&m, &fixed.shape, Filter::OfType(ShapeType::Shell)).unwrap();
            assert_eq!(shells.len(), 1, "{label}");
            assert_eq!(
                explore_unique(&m, &shells[0], ShapeType::Face)
                    .unwrap()
                    .len(),
                12,
                "{label}"
            );
            approx::assert_relative_eq!(volume_of(&m, &shells), 48.0, max_relative = 1e-9);
        }
    }
}
