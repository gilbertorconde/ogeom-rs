//! The solid offset and the shells cut from it.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_math::{Frame, Point, Transform, Vector};
use ogeom_offset::{Join, Walls, make_thick_solid_sided, make_thick_solid_varying};
use ogeom_topo::{Filter, ShapeType, explore};

const T: Tolerances = Tolerances::millimetres();

fn fine() -> ogeom_mesh::Deflection {
    ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    }
}

fn volume(model: &ogeom_topo::Model, shape: &ogeom_topo::Shape) -> f64 {
    ogeom_algo::volume_properties(model, shape, fine(), T)
        .unwrap()
        .mass
}

#[test]
fn a_box_offset_outward_is_the_bigger_box() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
    let result = ogeom_offset::offset_shape(&mut model, &block.shape, 0.5, T).unwrap();

    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let measured = volume(&model, &result.shape);
    assert!(
        (measured - 27.0).abs() < 1e-9,
        "outward box offset volume {measured} against 27"
    );
    // Topology preserved one-for-one.
    let faces = explore(&model, &result.shape, Filter::OfType(ShapeType::Face)).unwrap();
    assert_eq!(faces.len(), 6);
}

#[test]
fn a_box_offset_inward_is_the_smaller_box() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
    let result = ogeom_offset::offset_shape(&mut model, &block.shape, -0.5, T).unwrap();
    let measured = volume(&model, &result.shape);
    assert!(
        (measured - 1.0).abs() < 1e-9,
        "inward box offset volume {measured} against 1"
    );
}

#[test]
fn a_cylinder_offset_grows_radius_and_caps_alike() {
    let mut model = ogeom_topo::Model::new();
    let drum = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 1.0, 2.0, T).unwrap();
    let result = ogeom_offset::offset_shape(&mut model, &drum.shape, 0.5, T).unwrap();

    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let expected = core::f64::consts::PI * 1.5 * 1.5 * 3.0;
    let measured = volume(&model, &result.shape);
    assert!(
        (measured - expected).abs() < 5e-3,
        "cylinder offset volume {measured} against {expected}"
    );
}

#[test]
fn an_offset_that_swallows_the_box_is_refused() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
    assert!(ogeom_offset::offset_shape(&mut model, &block.shape, -1.5, T).is_err());
}

/// The face of `solid` whose interior contains `probe`.
fn face_at(
    model: &ogeom_topo::Model,
    solid: &ogeom_topo::Shape,
    probe: Point,
) -> ogeom_topo::Shape {
    explore(model, solid, Filter::OfType(ShapeType::Face))
        .unwrap()
        .into_iter()
        .find(|f| {
            ogeom_algo::classify_on_face(model, f, probe, fine(), T)
                .map(|c| c == ogeom_algo::Containment::In)
                .unwrap_or(false)
        })
        .expect("the solid has a face there")
}

#[test]
fn a_shelled_box_keeps_its_walls_and_opens_its_top() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
    let top = face_at(&model, &block.shape, Point::new(1.0, 1.0, 2.0));

    let t = 0.2;
    let result =
        ogeom_offset::make_thick_solid(&mut model, &block.shape, std::slice::from_ref(&top), t, T)
            .unwrap();

    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    let expected = 8.0 - 1.6 * 1.6 * 1.8;
    let measured = volume(&model, &result.shape);
    assert!(
        (measured - expected).abs() < 1e-9,
        "box shell volume {measured} against {expected}"
    );

    // Five outer walls, the top ring, and five cavity walls.
    let faces = explore(&model, &result.shape, Filter::OfType(ShapeType::Face)).unwrap();
    assert_eq!(faces.len(), 11);
    assert!(result.history.is_deleted(&top));

    // The cavity is real: its centre is outside the material.
    let inside =
        ogeom_algo::classify_in_solid_exact(&model, &result.shape, Point::new(1.0, 1.0, 1.0), T)
            .unwrap();
    assert_eq!(inside, ogeom_algo::Containment::Out);
    // And the wall is material.
    let wall =
        ogeom_algo::classify_in_solid_exact(&model, &result.shape, Point::new(0.1, 1.0, 1.0), T)
            .unwrap();
    assert_eq!(wall, ogeom_algo::Containment::In);
}

#[test]
fn shell_faces_must_belong_to_the_solid_at_the_named_placement() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T)
        .unwrap()
        .shape;
    let top = face_at(&model, &block, Point::new(1.0, 1.0, 2.0));
    let other = model.placed(&top, Transform::translation(Vector::new(5.0, 0.0, 0.0)));
    let opening = std::slice::from_ref(&other);
    let join = Join::Intersection;
    let results = [
        ogeom_offset::make_thick_solid(&mut model, &block, opening, 0.2, T),
        make_thick_solid_sided(&mut model, &block, opening, Walls::both(0.4), join, T),
        make_thick_solid_varying(&mut model, &block, opening, 0.2, &[(top, 0.4)], join, T),
        make_thick_solid_varying(
            &mut model,
            &block,
            &[],
            0.2,
            &[(other.clone(), 0.4)],
            join,
            T,
        ),
        make_thick_solid_varying(&mut model, &block, &[], 0.2, &[(other, 0.2)], join, T),
    ];
    let outcomes = results.map(|result| result.map(|built| volume(&model, &built.shape)));
    for result in &outcomes {
        assert!(
            matches!(result, Err(ogeom_core::OgeomError::Construction(reason))
                if reason.to_string().contains("not a face of the solid")),
            "{outcomes:?}"
        );
    }
}

/// The sweep gives its caps distinct nodes over the same rings. Use the
/// near cap at both ends, preserving the far ring's placement and sense.
fn partner_cap_prism(model: &mut ogeom_topo::Model) -> ogeom_topo::Shape {
    let block = ogeom_algo::make_box(model, Frame::WORLD, (8.0, 6.0, 1.0), T).unwrap();
    let profile = face_at(model, &block.shape, Point::new(4.0, 3.0, 0.0));
    let prism = ogeom_algo::make_prism(model, &profile, Vector::new(0.0, 0.0, 4.0), T).unwrap();
    let bottom = face_at(model, &prism.shape, Point::new(4.0, 3.0, 0.0));
    let top = face_at(model, &prism.shape, Point::new(4.0, 3.0, 4.0));
    let mut faces = explore(model, &prism.shape, Filter::OfType(ShapeType::Face)).unwrap();
    *faces.iter_mut().find(|f| f.is_same(&top)).unwrap() =
        bottom.reversed().located(top.location().clone());
    let shell = ogeom_algo::make_shell(model, &faces).unwrap();
    let solid = ogeom_algo::make_solid(model, &[shell.shape]).unwrap();
    model.placed(
        &solid.shape,
        Transform::translation(Vector::new(5.0, 0.0, 0.0)),
    )
}

#[test]
fn shell_walls_and_openings_distinguish_a_placed_prisms_partner_caps() {
    use ogeom_algo::Containment::{In, Out};

    let mut model = ogeom_topo::Model::new();
    let solid = partner_cap_prism(&mut model);
    let diagnosis = ogeom_algo::check(&model, &solid, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let centre = |z| Point::new(9.0, 3.0, z);
    let bottom = face_at(&model, &solid, centre(0.0));
    let top = face_at(&model, &solid, centre(4.0));
    assert!(bottom.is_partner(&top) && !bottom.is_same(&top));
    for lid in [1.5, 0.0] {
        let mut overrides = vec![(bottom.reversed(), 1.0)];
        let mut removed = Vec::new();
        if lid == 0.0 {
            removed.push(top.reversed());
        } else {
            overrides.push((top.reversed(), lid));
        }
        let built = make_thick_solid_varying(
            &mut model,
            &solid,
            &removed,
            0.5,
            &overrides,
            Join::Intersection,
            T,
        )
        .unwrap();
        let diagnosis = ogeom_algo::check(&model, &built.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{diagnosis}");
        let want = 8.0 * 6.0 * 4.0 - 7.0 * 5.0 * (4.0 - 1.0 - lid);
        let got = volume(&model, &built.shape);
        eprintln!("lid {lid}: volume {got} against {want}");
        // Planar walls at binary-exact coordinates leave only integration roundoff.
        assert!((got - want).abs() < 1e-9);
        let material =
            |z| ogeom_algo::classify_in_solid_exact(&model, &built.shape, centre(z), T).unwrap();
        assert_eq!(material(0.75), In);
        assert_eq!(material(1.25), Out);
        assert_eq!(material(2.75), if lid == 0.0 { Out } else { In });
        assert_eq!(material(3.75), if lid == 0.0 { Out } else { In });
        assert_eq!(built.history.is_deleted(&top), lid == 0.0);
        for (cap, depths) in [(&bottom, [0.0, 1.0]), (&top, [4.0, 4.0 - lid])] {
            if cap.is_same(&top) && lid == 0.0 {
                continue;
            }
            let images = built.history.modified(cap);
            assert_eq!(images.len(), 2);
            for z in depths {
                let wall = face_at(&model, &built.shape, centre(z));
                assert!(images.iter().any(|f| f.is_same(&wall)), "wall at {z}");
            }
        }
    }
}

#[test]
fn shell_opening_follows_a_half_turn_about_an_offset_axis() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
    let axis = ogeom_math::Axis::new(Point::new(0.0, 9.87, -3.21), ogeom_math::Direction::X);
    let turn = Transform::rotation(axis, core::f64::consts::PI);
    let solid = model.placed(&block.shape, turn);
    let centre = |z| turn.apply(Point::new(1.0, 1.0, z));
    let opening = face_at(&model, &solid, centre(2.0));
    let floor = face_at(&model, &solid, centre(0.0));
    let built = make_thick_solid_varying(
        &mut model,
        &solid,
        &[opening],
        0.2,
        &[(floor, 0.4)],
        Join::Intersection,
        T,
    )
    .unwrap();
    let diagnosis = ogeom_algo::check(&model, &built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let got = volume(&model, &built.shape);
    eprintln!("turned shell: volume {got}");
    // As for the unturned planar box, only integration roundoff remains.
    assert!((got - (8.0 - 1.6 * 1.6 * 1.6)).abs() < 1e-9, "{got}");
    let material =
        |z| ogeom_algo::classify_in_solid_exact(&model, &built.shape, centre(z), T).unwrap();
    assert_eq!(material(0.3), ogeom_algo::Containment::In);
    assert_eq!(material(1.9), ogeom_algo::Containment::Out);
}

#[test]
fn a_shelled_cylinder_becomes_a_cup() {
    let mut model = ogeom_topo::Model::new();
    let drum = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 1.0, 2.0, T).unwrap();
    let top = face_at(&model, &drum.shape, Point::new(0.0, 0.0, 2.0));

    let t = 0.2;
    let result =
        ogeom_offset::make_thick_solid(&mut model, &drum.shape, std::slice::from_ref(&top), t, T)
            .unwrap();

    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    let pi = core::f64::consts::PI;
    let expected = pi * 2.0 - pi * 0.8 * 0.8 * 1.8;
    let measured = volume(&model, &result.shape);
    assert!(
        (measured - expected).abs() < 1e-3,
        "cup volume {measured} against {expected}"
    );
    assert!(result.history.is_deleted(&top));
}

/// A box with its top edge filleted: the part whose offset meets a partial
/// cylinder, arcs with vertices, and vertices seated on curved faces.
fn filleted_box(model: &mut ogeom_topo::Model) -> ogeom_topo::Shape {
    let block = ogeom_algo::make_box(model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
    let edge = explore(model, &block.shape, Filter::OfType(ShapeType::Edge))
        .unwrap()
        .into_iter()
        .find(|e| {
            ogeom_algo::edge_vertices(model, e)
                .unwrap()
                .is_some_and(|(a, b)| {
                    let p = |v: &ogeom_topo::Shape| {
                        model
                            .node(v)
                            .and_then(|n| n.data().as_vertex().map(|d| d.point))
                            .unwrap()
                    };
                    let (pa, pb) = (p(&a), p(&b));
                    (pa.x - 2.0).abs() < 1e-9
                        && (pa.z - 2.0).abs() < 1e-9
                        && (pb.x - 2.0).abs() < 1e-9
                        && (pb.z - 2.0).abs() < 1e-9
                })
        })
        .expect("the box has that edge");
    ogeom_fillet::BlendRequest::new()
        .round([edge.clone()], 0.5)
        .build(model, &block.shape, T)
        .unwrap()
        .shape
}

#[test]
fn a_filleted_box_offsets_with_its_blend() {
    let pi = core::f64::consts::PI;
    for (w, side, blend) in [(0.2, 2.4, 0.7), (-0.2, 1.6, 0.3)] {
        let mut model = ogeom_topo::Model::new();
        let part = filleted_box(&mut model);
        let result = ogeom_offset::offset_shape(&mut model, &part, w, T).unwrap();
        let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let expected = side * side * side - (1.0 - pi / 4.0) * blend * blend * side;
        let measured = volume(&model, &result.shape);
        assert!(
            (measured - expected).abs() < 2e-3,
            "offset {w}: volume {measured} against {expected}"
        );
        // Topology preserved: still seven faces.
        assert_eq!(
            explore(&model, &result.shape, Filter::OfType(ShapeType::Face))
                .unwrap()
                .len(),
            7
        );
    }
}

#[test]
fn a_filleted_box_shells_blend_and_all() {
    let mut model = ogeom_topo::Model::new();
    let part = filleted_box(&mut model);
    let bottom = face_at(&model, &part, Point::new(1.0, 1.0, 0.0));
    let t = 0.2;
    let result =
        ogeom_offset::make_thick_solid(&mut model, &part, std::slice::from_ref(&bottom), t, T)
            .unwrap();
    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    let pi = core::f64::consts::PI;
    let outer = 8.0 - (1.0 - pi / 4.0) * 0.25 * 2.0;
    let cavity = 1.6 * 1.6 * 1.8 - (1.0 - pi / 4.0) * 0.09 * 1.6;
    let expected = outer - cavity;
    let measured = volume(&model, &result.shape);
    assert!(
        (measured - expected).abs() < 2e-3,
        "filleted shell volume {measured} against {expected}"
    );
    assert!(result.history.is_deleted(&bottom));
}

#[test]
fn a_cone_offsets_to_the_parallel_cone_apex_and_all() {
    // Base radius 3, height 4: the 3-4-5 cone. Offset by 0.5, the lateral
    // surface becomes the parallel cone, the base drops by the amount, and
    // the apex (a vertex with no normal to offer) lands on the parallel
    // cone's own apex, 0.5 / sin over the old one.
    let mut model = ogeom_topo::Model::new();
    let cone = ogeom_algo::make_cone(&mut model, Frame::WORLD, 3.0, 0.0, 4.0, T).unwrap();
    let result = ogeom_offset::offset_shape(&mut model, &cone.shape, 0.5, T).unwrap();
    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    // Radius 4 at the moved base, apex height 32/6 above it.
    let pi = core::f64::consts::PI;
    let expected = pi / 3.0 * 16.0 * (16.0 / 3.0);
    let measured = volume(&model, &result.shape);
    assert!(
        (measured - expected).abs() < 1e-2,
        "offset cone volume {measured} against {expected}"
    );
    assert_eq!(
        explore(&model, &result.shape, Filter::OfType(ShapeType::Face))
            .unwrap()
            .len(),
        2
    );
    // The apex vertex itself: at 29/6 above the original base plane.
    let apex = explore(&model, &result.shape, Filter::OfType(ShapeType::Vertex))
        .unwrap()
        .into_iter()
        .any(|v| {
            model
                .node(&v)
                .and_then(|n| n.data().as_vertex().map(|d| d.point))
                .is_some_and(|p| (p.z - 29.0 / 6.0).abs() < 1e-6 && p.x.hypot(p.y) < 1e-6)
        });
    assert!(apex, "the apex rode the parallel cone");
}

#[test]
fn a_rim_filleted_cylinder_offsets_with_its_toroidal_band() {
    // The fillet's torus keeps its centre circle and grows its tube, which
    // preserves the tangencies, so the offset part is the rim-filleted
    // version of the offset cylinder, and the same closed form prices it.
    let mut model = ogeom_topo::Model::new();
    let (radius, height, blend, w) = (2.0, 4.0, 0.5, 0.3);
    let drum = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, radius, height, T).unwrap();
    let rim = explore(&model, &drum.shape, Filter::OfType(ShapeType::Edge))
        .unwrap()
        .into_iter()
        .find(|e| {
            ogeom_algo::edge_vertices(&model, e)
                .unwrap()
                .is_some_and(|(a, _)| {
                    model
                        .node(&a)
                        .and_then(|n| n.data().as_vertex().map(|d| d.point))
                        .is_some_and(|p| {
                            (p.z - height).abs() < 1e-9 && (p.x.hypot(p.y) - radius).abs() < 1e-6
                        })
                })
        })
        .expect("the drum has its top rim");
    let part = ogeom_fillet::BlendRequest::new()
        .round([rim.clone()], blend)
        .build(&mut model, &drum.shape, T)
        .unwrap()
        .shape;

    let result = ogeom_offset::offset_shape(&mut model, &part, w, T).unwrap();
    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    let pi = core::f64::consts::PI;
    let (r, h, b) = (radius + w, height + 2.0 * w, blend + w);
    let removed =
        2.0 * pi * (r * b * b - b * b * b / 2.0 - (r - b) * pi * b * b / 4.0 - b * b * b / 3.0);
    let expected = pi * r * r * h - removed;
    let measured = volume(&model, &result.shape);
    assert!(
        (measured - expected).abs() < 5e-3,
        "offset rim-filleted drum volume {measured} against {expected}"
    );
    // Topology preserved: both caps, the wall, and the band.
    assert_eq!(
        explore(&model, &result.shape, Filter::OfType(ShapeType::Face))
            .unwrap()
            .len(),
        4
    );
}

#[test]
fn a_filleted_box_shells_open_at_its_blended_top() {
    // The fillet-then-shell workflow with the opening tangent to its blend:
    // the top face melts into the band along the tangency line, so the
    // kept-in-place cavity would tear the shared vertices. The tangent
    // construction offsets everything together and drills the opening back
    // out; the rim at the tangent side is the tapering strip a true
    // constant-thickness wall has there.
    let mut model = ogeom_topo::Model::new();
    let part = filleted_box(&mut model);
    let top = face_at(&model, &part, Point::new(1.0, 0.5, 2.0));
    let t = 0.2;
    // The solid, not the handle's sense, supplies the punch direction.
    for opening in [top.clone(), top.reversed()] {
        let result = ogeom_offset::make_thick_solid(&mut model, &part, &[opening], t, T).unwrap();
        let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

        // Solid minus cavity minus the punched opening above the cavity's top:
        // its cross-section spans to the cavity band's own tangency line.
        let pi = core::f64::consts::PI;
        let solid = 8.0 - (1.0 - pi / 4.0) * 0.25 * 2.0;
        let cavity = 1.6 * 1.6 * 1.6 - (1.0 - pi / 4.0) * 0.09 * 1.6;
        let punched = 1.6 * 1.3 * t;
        let expected = solid - cavity - punched;
        let measured = volume(&model, &result.shape);
        assert!(
            (measured - expected).abs() < 2e-3,
            "tangent shell volume {measured} against {expected}"
        );

        // The wall probed where each regime lives: a side wall, the emptied
        // cavity, the opening, and the tapering rim past the tangency line.
        let probes = [
            (Point::new(0.1, 1.0, 1.0), ogeom_algo::Containment::In),
            (Point::new(1.0, 1.0, 1.0), ogeom_algo::Containment::Out),
            (Point::new(1.0, 1.0, 1.9), ogeom_algo::Containment::Out),
            (Point::new(1.6, 1.0, 1.9), ogeom_algo::Containment::In),
            (Point::new(1.9, 1.0, 1.0), ogeom_algo::Containment::In),
        ];
        for (probe, want) in probes {
            let got = ogeom_algo::classify_in_solid_exact(&model, &result.shape, probe, T).unwrap();
            assert_eq!(got, want, "probe at {probe:?}");
        }
        assert!(result.history.is_deleted(&top));
        eprintln!("tangent opening: volume {measured} against {expected}");
    }
}

#[test]
fn a_negative_thickness_builds_the_walls_outward() {
    // The box becomes its own cavity: half-unit walls grow around it, the
    // top stays open, and the arithmetic is the outer block less the box
    // that was there.
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (8.0, 6.0, 4.0), T).unwrap();
    let top = explore(&model, &block.shape, Filter::OfType(ShapeType::Face))
        .unwrap()
        .into_iter()
        .find(|f| {
            let d = model.node(f).and_then(|n| n.data().as_face());
            let Some(d) = d else { return false };
            let Some(ogeom_geom::SurfaceGeometry::Plane(p)) = model.geometry().surface(d.surface)
            else {
                return false;
            };
            let placed = f.transform(model.datums()).unwrap();
            let origin = placed.apply(p.plane().frame().origin());
            let n = placed.apply_vector(p.plane().normal().vector());
            (n.z - 1.0).abs() < 1e-9 && (origin.z - 4.0).abs() < 1e-9
        })
        .expect("the top face");
    let shelled = ogeom_offset::make_thick_solid(
        &mut model,
        &block.shape,
        std::slice::from_ref(&top),
        -0.5,
        T,
    )
    .unwrap();
    let diagnosis = ogeom_algo::check(&model, &shelled.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    // Outer 9 by 7 by 4.5, less the 8 by 6 by 4 cavity, still open above it.
    let expected = 9.0 * 7.0 * 4.5 - 8.0 * 6.0 * 4.0;
    let measured = volume(&model, &shelled.shape);
    assert!(
        (measured - expected).abs() < 1e-6,
        "outward shell volume {measured} against {expected}"
    );
}

/// The arc join: 1 mm walls grown outward round a 20 x 20 x 10 block open
/// at the top are the block's rolling-ball parallel body cut at the top,
/// less the block: a cylinder of the wall's thickness about every vertical
/// and bottom edge, a ball's eighth at each bottom corner. Inward, round a
/// convex block, the arc join is the intersection join.
#[test]
fn a_thickness_joins_its_walls_by_intersection_or_arc() {
    use ogeom_offset::{Join, make_thick_solid_with};
    let top_of = |model: &ogeom_topo::Model, block: &ogeom_topo::Shape| {
        explore(model, block, Filter::OfType(ShapeType::Face))
            .unwrap()
            .into_iter()
            .find(|f| {
                let b = ogeom_algo::shape_bounds(model, f, T).unwrap();
                (b.low().unwrap().z - 10.0).abs() < 1e-6
            })
            .expect("the top face")
    };
    let pi = core::f64::consts::PI;
    for (thickness, join, want) in [
        (-1.0, Join::Arc, 1200.0 + 30.0 * pi + 2.0 / 3.0 * pi),
        (-1.0, Join::Intersection, 22.0 * 22.0 * 11.0 - 4000.0),
        (1.0, Join::Arc, 4000.0 - 18.0 * 18.0 * 9.0),
    ] {
        let mut model = ogeom_topo::Model::new();
        let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 10.0), T)
            .unwrap()
            .shape;
        let top = top_of(&model, &block);
        let shelled = make_thick_solid_with(
            &mut model,
            &block,
            std::slice::from_ref(&top),
            thickness,
            join,
            T,
        )
        .unwrap_or_else(|e| panic!("{thickness} {join:?}: {e}"));
        let diagnosis = ogeom_algo::check(&model, &shelled.shape, T).unwrap();
        assert!(
            diagnosis.is_valid(),
            "{thickness} {join:?}: {:?}",
            diagnosis.problems
        );
        let measured = volume(&model, &shelled.shape);
        assert!(
            (measured - want).abs() < want * 1e-4,
            "{thickness} {join:?}: {measured} against {want}"
        );
    }
}

/// A solid moved by a location offsets, shells and moves its faces where
/// it stands, as the same solid built there does.
#[test]
fn a_located_solid_is_edited_where_it_stands() {
    let located = |model: &mut ogeom_topo::Model| {
        let block = ogeom_algo::make_box(model, Frame::WORLD, (2.0, 2.0, 2.0), T)
            .unwrap()
            .shape;
        model.placed(
            &block,
            ogeom_math::Transform::translation(ogeom_math::Vector::new(5.0, 0.0, 0.0)),
        )
    };
    let holds = |model: &ogeom_topo::Model, built: &ogeom_algo::Built, want: f64| {
        assert!(
            ogeom_algo::check(model, &built.shape, T)
                .unwrap()
                .is_valid()
        );
        let got = volume(model, &built.shape);
        assert!((got - want).abs() < 1e-9, "{got} against {want}");
        let bounds = ogeom_algo::shape_bounds(model, &built.shape, T).unwrap();
        assert!(bounds.low().unwrap().x > 4.0, "{bounds:?}");
    };
    let mut model = ogeom_topo::Model::new();
    let block = located(&mut model);
    let grown = ogeom_offset::offset_shape(&mut model, &block, 0.2, T).unwrap();
    holds(&model, &grown, 2.4_f64.powi(3));

    let mut model = ogeom_topo::Model::new();
    let block = located(&mut model);
    let top = face_at(&model, &block, Point::new(6.0, 1.0, 2.0));
    let shell = ogeom_offset::make_thick_solid(&mut model, &block, &[top], 0.2, T).unwrap();
    holds(&model, &shell, 8.0 - 1.6 * 1.6 * 1.8);

    let mut model = ogeom_topo::Model::new();
    let block = located(&mut model);
    let top = face_at(&model, &block, Point::new(6.0, 1.0, 2.0));
    let lift = ogeom_math::Transform::translation(ogeom_math::Vector::new(0.0, 0.0, 0.5));
    let raised = ogeom_offset::move_faces(&mut model, &block, &[top], &lift, T).unwrap();
    holds(&model, &raised, 10.0);
}

/// An offset or a wall that passes through the part is refused, not built
/// inside out.
#[test]
fn an_offset_through_the_part_is_refused() {
    for depth in [1.05, 1.2, 1.49] {
        let mut model = ogeom_topo::Model::new();
        let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T)
            .unwrap()
            .shape;
        assert!(ogeom_offset::offset_shape(&mut model, &block, -depth, T).is_err());
        let top = face_at(&model, &block, Point::new(1.0, 1.5, 4.0));
        assert!(ogeom_offset::make_thick_solid(&mut model, &block, &[top], depth, T).is_err());
        assert!(ogeom_offset::make_thick_solid(&mut model, &block, &[], depth, T).is_err());
    }
}

/// A 10 mm cube with all twelve edges rounded at radius 2: three quarter
/// cylinders meet at each corner on a sphere octant, every blend edge an
/// arc a quarter turn long.
fn rounded_cube(model: &mut ogeom_topo::Model) -> ogeom_topo::Shape {
    let block = ogeom_algo::make_box(model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let edges = ogeom_topo::explore_unique(model, &block, ShapeType::Edge).unwrap();
    ogeom_fillet::BlendRequest::new()
        .round(edges.iter().cloned(), 2.0)
        .build(model, &block, T)
        .unwrap()
        .shape
}

/// The cube of side 6 swept by a ball of radius `r`: the 10 mm cube's
/// rounded body moved by `r - 2`.
fn rounded_cube_volume(r: f64) -> f64 {
    let (s, pi) = (6.0, core::f64::consts::PI);
    s * s * s + 6.0 * s * s * r + 3.0 * pi * s * r * r + 4.0 / 3.0 * pi * r * r * r
}

fn offset_rounded_cube(model: &mut ogeom_topo::Model, part: &ogeom_topo::Shape, d: f64) {
    let result =
        ogeom_offset::offset_shape(model, part, d, T).unwrap_or_else(|e| panic!("offset {d}: {e}"));
    let diagnosis = ogeom_algo::check(model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "offset {d}: {:?}", diagnosis.problems);
    let expected = rounded_cube_volume(2.0 + d);
    let measured = volume(model, &result.shape);
    assert!(
        (measured - expected).abs() < 1e-6 * expected,
        "offset {d}: rounded cube volume {measured} against {expected}"
    );
}

#[test]
fn a_rounded_cube_offsets_with_its_blend_arcs_a_quarter_turn() {
    // Each blend arc's offset lies on a whole circle whose start falls on
    // one of the arc's ends; the arc stays the quarter turn the old one
    // ran, not the three quarters the other way round.
    let mut model = ogeom_topo::Model::new();
    let part = rounded_cube(&mut model);
    for d in [-1.5, -1.0, -0.5, 0.2, 0.5, 1.0, 2.0] {
        offset_rounded_cube(&mut model, &part, d);
    }
}

fn shell_rounded_cube(model: &mut ogeom_topo::Model, part: &ogeom_topo::Shape, t: f64) {
    // The top meets its four blends tangentially: the whole cube moves by
    // the wall and the top's image is drilled back out, so the opening
    // takes the 6 by 6 flat to the wall's depth.
    let top = face_at(model, part, Point::new(5.0, 5.0, 10.0));
    let result = ogeom_offset::make_thick_solid(model, part, std::slice::from_ref(&top), t, T)
        .unwrap_or_else(|e| panic!("wall {t}: {e}"));
    let diagnosis = ogeom_algo::check(model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "wall {t}: {:?}", diagnosis.problems);
    let expected = (rounded_cube_volume(2.0) - rounded_cube_volume(2.0 - t)).abs() - 36.0 * t.abs();
    let measured = volume(model, &result.shape);
    assert!(
        (measured - expected).abs() < 1e-6 * expected,
        "wall {t}: shelled rounded cube volume {measured} against {expected}"
    );
}

#[test]
fn a_rounded_cube_shells_open_at_its_top_either_way() {
    // The moved corner balls keep their charts, so their poles stay off
    // the corners and the drilling boolean reads them as the fillet built
    // them.
    let mut model = ogeom_topo::Model::new();
    let part = rounded_cube(&mut model);
    for t in [0.5, -0.5] {
        shell_rounded_cube(&mut model, &part, t);
    }
}

#[test]
#[ignore = "heavy"]
fn a_rounded_cube_shells_at_several_walls() {
    let mut model = ogeom_topo::Model::new();
    let part = rounded_cube(&mut model);
    for t in [1.0, 1.5, -1.0, -2.0] {
        shell_rounded_cube(&mut model, &part, t);
    }
}

/// The volume of a box `a` by `b` by `c` swept by a ball of radius `r`
/// (Steiner): the box, a slab on each face, a quarter cylinder along each
/// edge and an eighth of the ball at each corner.
fn swept_box_volume((a, b, c): (f64, f64, f64), r: f64) -> f64 {
    let pi = core::f64::consts::PI;
    a * b * c
        + 2.0 * r * (a * b + b * c + c * a)
        + pi * r * r * (a + b + c)
        + 4.0 / 3.0 * pi * r.powi(3)
}

fn arc_offset(
    model: &mut ogeom_topo::Model,
    part: &ogeom_topo::Shape,
    d: f64,
) -> ogeom_topo::Shape {
    let result = ogeom_offset::offset_shape_with(model, part, d, ogeom_offset::Join::Arc, T)
        .unwrap_or_else(|e| panic!("arc offset {d}: {e}"));
    let diagnosis = ogeom_algo::check(model, &result.shape, T).unwrap();
    assert!(
        diagnosis.is_valid(),
        "arc offset {d}: {:?}",
        diagnosis.problems
    );
    result.shape
}

fn surface_kinds(model: &ogeom_topo::Model, shape: &ogeom_topo::Shape) -> [usize; 3] {
    use ogeom_geom::SurfaceGeometry;
    let mut kinds = [0; 3];
    for face in explore(model, shape, Filter::OfType(ShapeType::Face)).unwrap() {
        let surface = model
            .node(&face)
            .and_then(|n| n.data().as_face())
            .and_then(|f| model.geometry().surface(f.surface))
            .unwrap();
        match surface {
            SurfaceGeometry::Plane(_) => kinds[0] += 1,
            SurfaceGeometry::Cylinder(_) => kinds[1] += 1,
            SurfaceGeometry::Sphere(_) => kinds[2] += 1,
            other => panic!("unexpected surface {other:?}"),
        }
    }
    kinds
}

/// Grown with the arc join, a box is the box swept by a ball: six planes,
/// a cylinder along each edge and a ball's eighth at each corner, with
/// Steiner's volume. The edges each generate their round.
#[test]
fn a_box_offset_with_the_arc_join_is_the_box_swept_by_a_ball() {
    let mut model = ogeom_topo::Model::new();
    let size = (10.0, 6.0, 4.0);
    let part = ogeom_algo::make_box(&mut model, Frame::WORLD, size, T)
        .unwrap()
        .shape;
    let result =
        ogeom_offset::offset_shape_with(&mut model, &part, 1.5, ogeom_offset::Join::Arc, T)
            .unwrap();
    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    assert_eq!(surface_kinds(&model, &result.shape), [6, 12, 8]);
    let (got, want) = (volume(&model, &result.shape), swept_box_volume(size, 1.5));
    assert!((got - want).abs() < 1e-6 * want, "{got} against {want}");
    for edge in ogeom_topo::explore_unique(&model, &part, ShapeType::Edge).unwrap() {
        assert!(
            !result.history.generated(&edge).is_empty(),
            "an edge of the box generated no round"
        );
    }
}

/// Shrunk, a box has no edge convex toward the inside: the arc join is
/// the sharp one.
#[test]
fn a_box_shrunk_with_the_arc_join_stays_sharp() {
    let mut model = ogeom_topo::Model::new();
    let part = ogeom_algo::make_box(&mut model, Frame::WORLD, (10.0, 6.0, 4.0), T)
        .unwrap()
        .shape;
    let shrunk = arc_offset(&mut model, &part, -1.0);
    assert_eq!(surface_kinds(&model, &shrunk), [6, 0, 0]);
    let (got, want) = (volume(&model, &shrunk), 8.0 * 4.0 * 2.0);
    assert!((got - want).abs() < 1e-9 * want, "{got} against {want}");
}

/// A cylinder of radius `R` and height `h` swept by a ball of radius `r`:
/// the grown drum, the two cap slabs and a half torus tube round each rim
/// (Pappus: the quarter disc's area times its centroid's turn), with
/// Steiner's volume.
#[test]
fn a_cylinder_offset_with_the_arc_join_rounds_its_rims() {
    let pi = core::f64::consts::PI;
    let mut model = ogeom_topo::Model::new();
    let (big, h, r) = (3.0, 4.0, 1.0);
    let part = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, big, h, T)
        .unwrap()
        .shape;
    let grown = arc_offset(&mut model, &part, r);
    let want = pi * big * big * h
        + (2.0 * pi * big * h + 2.0 * pi * big * big) * r
        + (pi * h + pi * pi * big) * r * r
        + 4.0 / 3.0 * pi * r.powi(3);
    let got = volume(&model, &grown);
    assert!((got - want).abs() < 1e-6 * want, "{got} against {want}");
}

/// The rounded parallel body of a union is the union of the parts'
/// bodies: an L of two boxes, grown with the arc join, against the two
/// boxes each grown so and fused. The L's concave edge stays sharp.
#[test]
fn an_l_block_offset_with_the_arc_join_is_the_union_of_its_boxes_offsets() {
    let mut model = ogeom_topo::Model::new();
    let base = ogeom_algo::make_box(&mut model, Frame::WORLD, (8.0, 6.0, 2.0), T)
        .unwrap()
        .shape;
    let upright = ogeom_algo::make_box(&mut model, Frame::WORLD, (3.0, 6.0, 7.0), T)
        .unwrap()
        .shape;
    let l = ogeom_bool::fuse(&mut model, &base, &upright, T)
        .unwrap()
        .shape;
    let r = 1.0;
    let grown = arc_offset(&mut model, &l, r);
    let (a, b) = (
        arc_offset(&mut model, &base, r),
        arc_offset(&mut model, &upright, r),
    );
    let union = ogeom_bool::fuse(&mut model, &a, &b, T).unwrap().shape;
    let (got, want) = (volume(&model, &grown), volume(&model, &union));
    assert!((got - want).abs() < 1e-6 * want, "{got} against {want}");
}

/// Edges where faces meet tangentially need no round: the rounded cube
/// grown with the arc join is the sharp offset, the cube of side 6 swept
/// by a ball of radius 3.
#[test]
fn a_rounded_cube_offset_with_the_arc_join_adds_no_round() {
    let mut model = ogeom_topo::Model::new();
    let part = rounded_cube(&mut model);
    let grown = arc_offset(&mut model, &part, 1.0);
    let faces = explore(&model, &grown, Filter::OfType(ShapeType::Face)).unwrap();
    assert_eq!(faces.len(), 26);
    let (got, want) = (volume(&model, &grown), rounded_cube_volume(3.0));
    assert!((got - want).abs() < 1e-6 * want, "{got} against {want}");
}
