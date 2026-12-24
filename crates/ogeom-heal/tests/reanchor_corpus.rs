//! Circular rims, their seam columns and the faces sharing them.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::{
    CircleCurve, ConeSurface, CylinderSurface, PlaneSurface, Surface as _, SurfaceGeometry,
    SurfaceKind,
};
use ogeom_math::{Circle, Cone, Cylinder, Direction, Frame, Plane, Point, Vector};
use ogeom_topo::{
    EdgeRepr, FaceData, Filter, Location, Model, Orientation, Shape, ShapeType, explore,
    explore_unique,
};
use std::f64::consts::{PI, TAU};

const T: Tolerances = Tolerances::millimetres();

/// The part's two torus fillets are bounded by rims whose vertices stand
/// on different columns. The reader splits one rim of each on the other's
/// column and seams them, so it warns of nothing, and healing finds nothing
/// left to move: the part comes back as itself, every face meshes, the
/// shell closes and the part measures.
#[test]
fn the_smallest_nist_part_reads_seamed_and_heals_to_itself() {
    let path = format!(
        "{}/../../tests/corpus/nist_ftc_11_asme1_rb.stp",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(path).unwrap();
    let mut import = ogeom_io::read_step(&text, T).unwrap();
    assert!(
        import.report.warnings.is_empty(),
        "{:?}",
        import.report.warnings
    );

    let healed =
        ogeom_heal::reanchor_periodic_rings(import.document.model_mut(), &import.solids[0], T)
            .unwrap();
    assert_eq!(healed.1, 0, "nothing is left to heal");
    assert!(healed.0.shape.is_same(&import.solids[0]));

    let fine = ogeom_mesh::Deflection {
        chord: 1e-2,
        ..ogeom_mesh::Deflection::default()
    };
    let model = import.document.model();
    let faces = ogeom_topo::explore(
        model,
        &healed.0.shape,
        ogeom_topo::Filter::OfType(ogeom_topo::ShapeType::Face),
    )
    .unwrap();
    assert_eq!(faces.len(), 6);
    for face in &faces {
        ogeom_mesh::triangulate(model, face, fine, T)
            .unwrap_or_else(|e| panic!("a face fails to mesh: {e}"));
    }
    let shell = ogeom_topo::explore_unique(model, &healed.0.shape, ogeom_topo::ShapeType::Shell)
        .unwrap()
        .remove(0);
    assert!(ogeom_algo::is_shell_closed(model, &shell).unwrap());
    let props = ogeom_algo::volume_properties(model, &healed.0.shape, fine, T).unwrap();
    assert!(props.mass > 0.0, "the part encloses volume");
}

fn frame(z: f64, angle: f64) -> Frame {
    let x = Direction::new(Vector::new(angle.cos(), angle.sin(), 0.0), T).unwrap();
    Frame::new(Point::new(0.0, 0.0, z), Direction::Z, x, T).unwrap()
}

fn ring(model: &mut Model, r: f64, z: f64, angle: f64) -> Shape {
    let circle = Circle::new(frame(z, angle), r, T).unwrap();
    ogeom_algo::make_edge(model, CircleCurve::new(circle).into(), (0.0, TAU), T)
        .unwrap()
        .shape
}

fn carrier(a: f64, b: f64, z: f64, h: f64) -> SurfaceGeometry {
    let base = frame(z, 0.0);
    if a == b {
        CylinderSurface::new(Cylinder::new(base, a, T).unwrap(), (0.0, h))
            .unwrap()
            .into()
    } else {
        ConeSurface::new(Cone::new(base, a, (b - a).atan2(h), T).unwrap(), (0.0, h))
            .unwrap()
            .into()
    }
}

fn wall(model: &mut Model, surface: SurfaceGeometry, low: &Shape, high: &Shape) -> Shape {
    ogeom_algo::make_face_with_pcurves(
        model,
        surface,
        &[vec![low.clone()], vec![high.reversed()]],
        T,
    )
    .unwrap()
    .shape
}

fn cap(model: &mut Model, edge: &Shape, z: f64, bottom: bool) -> Shape {
    let plane = PlaneSurface::new(Plane::new(frame(z, 0.0)));
    let face = ogeom_algo::make_face_with_pcurves(model, plane.into(), &[vec![edge.clone()]], T)
        .unwrap()
        .shape;
    if bottom { face.reversed() } else { face }
}

fn seamless_drum(r: f64, h: f64) -> (Model, Shape) {
    let mut model = Model::new();
    let low = ring(&mut model, r, 0.0, 0.0);
    let high = ring(&mut model, r, h, PI);
    let wall = wall(&mut model, carrier(r, r, 0.0, h), &low, &high);
    let bottom = cap(&mut model, &low, 0.0, true);
    let top = cap(&mut model, &high, h, false);
    let shell = ogeom_algo::make_shell(&mut model, &[bottom, wall, top])
        .unwrap()
        .shape;
    let solid = ogeom_algo::make_solid(&mut model, &[shell]).unwrap().shape;
    (model, solid)
}

/// Re-anchoring moves one vertex and rebuilds the cap that shares it.
#[test]
fn a_drum_whose_rims_start_half_a_turn_apart_is_reanchored() {
    let (r, h) = (2.0, 3.0);
    let (mut model, solid) = seamless_drum(r, h);

    let (healed, count) = ogeom_heal::reanchor_periodic_rings(&mut model, &solid, T).unwrap();
    assert!(count > 0, "a rim was moved");
    let diagnosis = ogeom_algo::check(&model, &healed.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let fine = ogeom_mesh::Deflection {
        chord: 1e-3,
        ..ogeom_mesh::Deflection::default()
    };
    let volume = ogeom_algo::volume_properties(&model, &healed.shape, fine, T)
        .unwrap()
        .mass;
    approx::assert_relative_eq!(
        volume,
        core::f64::consts::PI * r * r * h,
        max_relative = 1e-3
    );
}

/// Remove only the seam. The rim uses, including any subdivisions the
/// imported neighbours need, stay on their original curves and vertices.
fn without_seams(model: &mut Model, solid: &Shape, reverse_one_rim: bool) -> Shape {
    let mut change = ogeom_heal::Reshape::new();
    for face in explore_unique(model, solid, ShapeType::Face).unwrap() {
        let id = model.node(&face).unwrap().data().as_face().unwrap().surface;
        if !matches!(
            model.geometry().surface(id).unwrap().kind(),
            SurfaceKind::Cylinder | SurfaceKind::Cone
        ) {
            continue;
        }
        let forward = face.oriented(Orientation::Forward);
        let wires = model.children_of(&forward).unwrap();
        assert_eq!(wires.len(), 1);
        let mut edges = model.ordered_children_of(&wires[0]).unwrap();
        let seam = edges
            .iter()
            .position(|e| edges.iter().filter(|o| e.is_same(o)).count() == 2)
            .unwrap();
        edges.rotate_left(seam);
        let back = edges[1..]
            .iter()
            .position(|e| e.is_same(&edges[0]))
            .unwrap()
            + 1;
        let a = ogeom_algo::make_wire(model, &edges[1..back], T)
            .unwrap()
            .shape;
        let b = ogeom_algo::make_wire(model, &edges[back + 1..], T)
            .unwrap()
            .shape;
        let b = if reverse_one_rim { b.reversed() } else { b };
        let bare = ogeom_algo::make_face_on(model, id, &[a, b], T)
            .unwrap()
            .shape;
        change.replace(&forward, bare);
    }
    change.apply(model, solid).unwrap().shape
}

fn assert_stable(model: &mut Model, shape: &Shape) {
    let diagnosis = ogeom_algo::check(model, shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let again = ogeom_heal::fix_shape(model, shape, T).unwrap();
    assert!(again.shape.is_same(shape), "{:?}", again.report);
    assert!(again.history.is_empty());
    assert!(again.report.after.is_valid(), "{}", again.report.after);
    assert_eq!(again.report.band_seams_made, 0);
    assert_eq!(again.report.band_seams_skipped, 0);
    assert_eq!(again.report.edges_collapsed, 0);
    assert_eq!(again.report.edges_trimmed, 0);
}

fn assert_repaired(model: &Model, fixed: &ogeom_heal::Fixed, kinds: &[SurfaceKind], volume: f64) {
    let shape = &fixed.shape;
    assert!(fixed.report.after.is_valid(), "{}", fixed.report.after);
    assert_eq!(fixed.report.crossings_left, 0);
    let shells = explore_unique(model, shape, ShapeType::Shell).unwrap();
    assert_eq!(shells.len(), 1);
    assert!(ogeom_algo::is_shell_closed(model, &shells[0]).unwrap());
    let uses = explore(model, shape, Filter::OfType(ShapeType::Edge)).unwrap();
    for e in explore_unique(model, shape, ShapeType::Edge).unwrap() {
        let pair: Vec<_> = uses.iter().filter(|other| other.is_same(&e)).collect();
        assert_eq!(pair.len(), 2);
        assert_ne!(pair[0].orientation(), pair[1].orientation());
    }
    let faces = explore(model, shape, Filter::OfType(ShapeType::Face)).unwrap();
    let mut expected = kinds.to_vec();
    let mut seams = 0;
    for (i, face) in faces.iter().enumerate() {
        for other in &faces[..i] {
            assert!(!ogeom_algo::same_domain(model, face, other, T).unwrap());
            assert!(!ogeom_algo::same_domain(model, face, &other.reversed(), T).unwrap());
        }
        let id = model.node(face).unwrap().data().as_face().unwrap().surface;
        let kind = model.geometry().surface(id).unwrap().kind();
        expected.swap_remove(expected.iter().position(|k| *k == kind).unwrap());
        if matches!(kind, SurfaceKind::Cylinder | SurfaceKind::Cone) {
            assert_eq!(model.children_of(face).unwrap().len(), 1);
            let edges = explore_unique(model, face, ShapeType::Edge).unwrap();
            assert_eq!(
                edges
                    .iter()
                    .filter(|e| matches!(
                        model
                            .node(e)
                            .unwrap()
                            .data()
                            .as_edge()
                            .unwrap()
                            .pcurve_on(id),
                        Some(EdgeRepr::Seam { .. })
                    ))
                    .count(),
                1
            );
            seams += 1;
        }
    }
    assert!(expected.is_empty(), "missing faces: {expected:?}");
    assert_eq!(fixed.report.band_seams_made, seams);
    let measured =
        ogeom_algo::volume_as_flagged(model, shape, Default::default(), None, T).unwrap();
    // Analytic carriers and circular trims admit integration without a
    // mesh. Allow roundoff from the file's decimal frames and quadrature.
    approx::assert_relative_eq!(measured.mass, volume, max_relative = 1e-10);
}

#[test]
fn loose_staggered_drum_sews_before_the_rim_is_cut() {
    use SurfaceKind::{Cylinder, Plane};
    for shell in [false, true] {
        let mut m = Model::new();
        let low = ring(&mut m, 2.0, 0.0, 0.0);
        let high = ring(&mut m, 2.0, 3.0, PI);
        let band = wall(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &low, &high);
        let a = ring(&mut m, 2.0, 0.0, 0.0);
        let b = ring(&mut m, 2.0, 3.0, PI);
        let faces = [
            cap(&mut m, &a, 0.0, true),
            band,
            cap(&mut m, &b, 3.0, false),
        ];
        let loose = if shell {
            m.add_shell(&faces).unwrap()
        } else {
            ogeom_algo::make_compound(&mut m, &faces).unwrap().shape
        };
        let fixed = ogeom_heal::fix_shape(&mut m, &loose, T).unwrap();
        assert_eq!(fixed.report.sewn, Some((2, 0)));
        assert_repaired(&m, &fixed, &[Plane, Cylinder, Plane], 12.0 * PI);
    }
}

fn check_frustum(a: f64, b: f64, angle: f64, clockwise: bool) -> (usize, usize) {
    use SurfaceKind::{Cone, Cylinder, Plane};
    let mut m = Model::new();
    let h = 3.0;
    let low = ring(&mut m, a, 0.0, 0.0);
    let high = ring(&mut m, b, h, angle);
    let surface = carrier(a, b, 0.0, h);
    let band = if clockwise {
        wall(&mut m, surface, &low.reversed(), &high.reversed()).reversed()
    } else {
        wall(&mut m, surface, &low, &high)
    };
    let faces = [
        cap(&mut m, &low, 0.0, true),
        band,
        cap(&mut m, &high, h, false),
    ];
    let shell = m.add_shell(&faces).unwrap();
    let solid = ogeom_algo::make_solid(&mut m, &[shell]).unwrap().shape;
    let fixed = ogeom_heal::fix_shape(&mut m, &solid, T).unwrap();
    let kind = if a == b { Cylinder } else { Cone };
    assert_repaired(
        &m,
        &fixed,
        &[Plane, kind, Plane],
        PI * h * (a * a + a * b + b * b) / 3.0,
    );
    let area = ogeom_algo::surface_properties(&m, &fixed.shape, Default::default(), T)
        .unwrap()
        .mass;
    let expected = PI * (a * a + b * b + (a + b) * h.hypot(a - b));
    // Closed-form integration, allowing rounding in the rotated chart and slant height.
    approx::assert_relative_eq!(area, expected, max_relative = 1e-10);
    assert_stable(&mut m, &fixed.shape);
    (
        fixed.history.modified(&low).len(),
        fixed.history.modified(&high).len(),
    )
}

#[test]
fn column_agreement_tracks_arc_length_on_the_smaller_rim() {
    // Below confusion on both small rims but more than a millionth of a turn.
    assert_eq!(check_frustum(0.005, 0.005, 1e-5, false), (0, 0));
    // Only the small end can absorb the angular offset. Anchor at the large end.
    for (a, b) in [(100.0, 1.0), (1.0, 100.0)] {
        assert_eq!(check_frustum(a, b, 5e-8, false), (0, 0));
    }
}

#[test]
fn staggered_cone_splits_the_larger_circle() {
    assert_eq!(check_frustum(4.0, 2.0, PI / 3.0, false), (2, 0));
}

#[test]
fn clockwise_stored_wall_preserves_the_occurrence_winding() {
    assert_eq!(check_frustum(2.0, 2.0, PI, true), (0, 2));
}

#[test]
fn stacked_frusta_share_the_cut_at_their_widest_row() {
    use SurfaceKind::{Cone, Plane};
    for angle in [0.0, PI / 2.0] {
        let mut m = Model::new();
        let low = ring(&mut m, 1.0, 0.0, 0.0);
        let mid = ring(&mut m, 3.0, 3.0, PI);
        let high = ring(&mut m, 2.0, 6.0, angle);
        let faces = [
            cap(&mut m, &low, 0.0, true),
            wall(&mut m, carrier(1.0, 3.0, 0.0, 3.0), &low, &mid),
            wall(&mut m, carrier(3.0, 2.0, 3.0, 3.0), &mid, &high),
            cap(&mut m, &high, 6.0, false),
        ];
        let shell = m.add_shell(&faces).unwrap();
        let solid = ogeom_algo::make_solid(&mut m, &[shell]).unwrap().shape;
        let fixed = ogeom_heal::fix_shape(&mut m, &solid, T).unwrap();
        // h = 3 on both sides: V/pi = (1+3+9) + (9+6+4).
        assert_repaired(&m, &fixed, &[Plane, Cone, Cone, Plane], 32.0 * PI);
        let pieces = fixed.history.modified(&mid);
        assert_eq!(pieces.len(), 2);
        let uses = explore(&m, &fixed.shape, Filter::OfType(ShapeType::Edge)).unwrap();
        for piece in pieces {
            assert_eq!(uses.iter().filter(|e| e.is_same(piece)).count(), 2);
        }
        // A common planned cut must not cause a redundant split of the top cap.
        assert_eq!(
            fixed.history.modified(&high).len(),
            if angle == 0.0 { 0 } else { 2 }
        );
    }
}

#[test]
fn a_barrel_reserves_shared_rims_for_bands_with_no_other_cut() {
    use SurfaceKind::{Cone, Cylinder, Plane};
    for blocked in [false, true] {
        for order in [[0, 1, 2], [0, 2, 1], [2, 0, 1], [2, 1, 0]] {
            let mut m = Model::new();
            let a = ring(&mut m, 1.0, 0.0, 0.0);
            let b = ring(&mut m, 4.0, 3.0, PI / 3.0);
            let c = ring(&mut m, 4.0, 6.0, 2.0 * PI / 3.0);
            let d = ring(&mut m, 2.0, 9.0, PI);
            let bands = [
                wall(&mut m, carrier(1.0, 4.0, 0.0, 3.0), &a, &b),
                wall(&mut m, carrier(4.0, 4.0, 3.0, 3.0), &b, &c),
                wall(&mut m, carrier(4.0, 2.0, 6.0, 3.0), &c, &d),
            ];
            let mut faces = vec![cap(&mut m, &a, 0.0, true)];
            faces.extend(order.map(|i| bands[i].clone()));
            // At height three the frustum volumes in units of pi are
            // a² + ab + b²: 21, 48 and 28. A seamed collar adds 19.
            if blocked {
                let e = ring(&mut m, 3.0, 12.0, PI);
                let collar = ogeom_algo::make_band_of_rings(
                    &mut m,
                    &carrier(2.0, 3.0, 9.0, 3.0),
                    std::slice::from_ref(&d),
                    &[e.reversed()],
                    T,
                )
                .unwrap();
                faces.extend([collar, cap(&mut m, &e, 12.0, false)]);
            } else {
                faces.push(cap(&mut m, &d, 9.0, false));
            }
            let shell = m.add_shell(&faces).unwrap();
            let solid = ogeom_algo::make_solid(&mut m, &[shell]).unwrap().shape;
            let fixed = ogeom_heal::fix_shape(&mut m, &solid, T).unwrap();
            assert_eq!(fixed.report.band_seams_made, 3);
            if blocked {
                assert!(fixed.history.modified(&d).is_empty());
                assert!(
                    ogeom_algo::is_shell_closed(
                        &m,
                        &explore_unique(&m, &fixed.shape, ShapeType::Shell).unwrap()[0]
                    )
                    .unwrap()
                );
                let v =
                    ogeom_algo::volume_as_flagged(&m, &fixed.shape, Default::default(), None, T)
                        .unwrap();
                // Allow roundoff from chart rotation and analytic quadrature.
                approx::assert_relative_eq!(v.mass, 116.0 * PI, max_relative = 1e-10);
            } else {
                assert_repaired(&m, &fixed, &[Plane, Cone, Cylinder, Cone, Plane], 97.0 * PI);
            }
            assert_stable(&mut m, &fixed.shape);
        }
    }
}

#[test]
fn split_avoids_a_nonplanar_neighbour_or_refuses_by_name() {
    for blocked in [false, true] {
        let mut m = Model::new();
        let low = ring(&mut m, 2.0, 0.0, 0.0);
        let high = ring(&mut m, 2.0, 3.0, PI);
        let band = wall(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &low, &high);
        let neighbour = |m: &mut Model, e: Shape, z| {
            ogeom_algo::make_face_with_pcurves(m, carrier(2.0, 2.0, z, 3.0), &[vec![e]], T)
                .unwrap()
                .shape
        };
        let bottom = if blocked {
            neighbour(&mut m, low.reversed(), -3.0)
        } else {
            cap(&mut m, &low, 0.0, true)
        };
        let top = neighbour(&mut m, high.clone(), 3.0);
        let shell = m.add_shell(&[bottom, band, top]).unwrap();
        let result = ogeom_heal::fix_shape(&mut m, &shell, T);
        if blocked {
            let error = result.unwrap_err();
            assert!(
                error
                    .to_string()
                    .contains("split rim has a non-planar neighbour"),
                "{error}"
            );
        } else {
            let fixed = result.unwrap();
            assert_eq!(fixed.history.modified(&low).len(), 2);
            assert!(fixed.history.modified(&high).is_empty());
            assert!(ogeom_algo::is_shell_closed(&m, &fixed.shape).unwrap());
        }
    }
}

#[test]
fn open_mixed_and_independently_placed_trims_are_not_bands() {
    use ogeom_geom::EllipseCurve;
    use ogeom_math::{Ellipse, Transform};
    for case in ["open", "mixed", "edge", "surface", "end vertex"] {
        let mut m = Model::new();
        let shift = Location::of(m.add_datum(Transform::translation(Vector::new(0.0, 0.0, 1.0))));
        let id = m.geometry_mut().add_surface(carrier(2.0, 2.0, 0.0, 3.0));
        let mut data = FaceData::new_in(id, Location::identity(), T);
        let mut low = ring(&mut m, 2.0, 0.0, 0.0);
        let mut high = ring(&mut m, 2.0, 3.0, PI);
        let mut replacement = None;
        match case {
            "open" | "mixed" => {
                let c = CircleCurve::new(Circle::new(Frame::WORLD, 2.0, T).unwrap());
                low = ogeom_algo::make_edge(&mut m, c.into(), (0.0, PI), T)
                    .unwrap()
                    .shape;
                if case == "mixed" {
                    // A tilted plane's section of the wall: on the wall, once
                    // round, and not a parallel.
                    let low = CircleCurve::new(Circle::new(Frame::WORLD, 2.0, T).unwrap());
                    let whole = ogeom_algo::make_edge(&mut m, low.into(), (0.0, TAU), T)
                        .unwrap()
                        .shape;
                    replacement = Some(whole);
                    let tilt = 0.2_f64;
                    let x = Direction::new(Vector::new(0.0, tilt.cos(), tilt.sin()), T).unwrap();
                    let z = Direction::new(Vector::new(0.0, -tilt.sin(), tilt.cos()), T).unwrap();
                    let plane = Frame::new(Point::new(0.0, 0.0, 2.0), z, x, T).unwrap();
                    let e =
                        EllipseCurve::new(Ellipse::new(plane, 2.0 / tilt.cos(), 2.0, T).unwrap());
                    high = ogeom_algo::make_edge(&mut m, e.into(), (0.0, TAU), T)
                        .unwrap()
                        .shape;
                }
            }
            "edge" => low = low.moved(&shift),
            "surface" => data.location = shift,
            _ => {
                let edge = m.node(&low).unwrap().data().as_edge().unwrap().clone();
                let (a, b) = ogeom_algo::edge_vertices(&m, &low).unwrap().unwrap();
                low = m.add_edge(edge, &[a, b.moved(&shift)]).unwrap();
            }
        }
        let low = replacement.unwrap_or(low);
        let wires = [
            m.add_wire(&[low]).unwrap(),
            m.add_wire(&[high.reversed()]).unwrap(),
        ];
        let face = m.add_face(data, &wires).unwrap();
        let fixed =
            ogeom_heal::fix_shape(&mut m, &face, T).unwrap_or_else(|e| panic!("{case}: {e}"));
        assert_eq!(fixed.report.band_seams_made, 0, "{case}");
        assert_eq!(m.children_of(&fixed.shape).unwrap().len(), 2, "{case}");
        // A half turn does not wrap the wall, so it is no band at all.
        let skipped = usize::from(case != "open");
        assert_eq!(fixed.report.band_seams_skipped, skipped, "{case}");
    }
}

#[test]
fn a_closed_turn_and_its_cap_use_the_stated_reach() {
    for (short, offset) in [(1e-9, 0.0), (2e-7, 0.0), (0.0, 4e-7)] {
        let mut m = Model::new();
        let low = ring(&mut m, 2.0, 0.0, 0.0);
        let v = ogeom_algo::make_vertex(&mut m, Point::new(-2.0, 0.0, 3.0)).shape;
        // One micron covers the endpoint or plane offset, both above confusion in the loose cases.
        let reach = ogeom_core::Tolerance::new_in(1e-6, T).unwrap();
        m.widen(&v, reach).unwrap();
        let c = CircleCurve::new(Circle::new(frame(3.0, PI), 2.0, T).unwrap());
        let high = ogeom_algo::make_edge_between(&mut m, c.into(), (0.0, TAU - short), &v, &v, T)
            .unwrap()
            .shape;
        m.widen(&high, reach).unwrap();
        let band = wall(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &low, &high);
        let bottom = cap(&mut m, &low, 0.0, true);
        let top = cap(&mut m, &high, 3.0 + offset, false);
        let shell = m.add_shell(&[bottom, band, top]).unwrap();
        let fixed = ogeom_heal::fix_shape(&mut m, &shell, T).unwrap();
        assert_eq!(fixed.report.band_seams_made, 1);
        assert!(ogeom_algo::is_shell_closed(&m, &fixed.shape).unwrap());
        let volume = ogeom_algo::volume_as_flagged(&m, &fixed.shape, Default::default(), None, T)
            .unwrap()
            .mass;
        // The end planes may each move by one reach, over a disc of area 4 pi.
        approx::assert_abs_diff_eq!(volume, 12.0 * PI, epsilon = 8.0 * PI * reach.get());
    }
}

#[test]
fn short_turn_tries_another_rim_or_another_anchor() {
    // A micron covers the 0.8 micron shortfall at radius two. The
    // first anchor lies in the missing interval or exactly at its end.
    let reach = ogeom_core::Tolerance::new_in(1e-6, T).unwrap();
    let short = 4e-7;
    for (angle, segmented) in [(-short / 2.0, false), (-short, false), (-short / 2.0, true)] {
        let mut m = Model::new();
        let v = ogeom_algo::make_vertex(&mut m, Point::new(2.0, 0.0, 3.0)).shape;
        m.widen(&v, reach).unwrap();
        let c = CircleCurve::new(Circle::new(frame(3.0, 0.0), 2.0, T).unwrap());
        let high = ogeom_algo::make_edge_between(&mut m, c.into(), (0.0, TAU - short), &v, &v, T)
            .unwrap()
            .shape;
        m.widen(&high, reach).unwrap();
        let low = if segmented {
            halves(&mut m, 0.0, angle)
        } else {
            vec![ring(&mut m, 2.0, 0.0, angle)]
        };
        let bottom = ogeom_algo::make_face_with_pcurves(
            &mut m,
            PlaneSurface::new(Plane::new(Frame::WORLD)).into(),
            std::slice::from_ref(&low),
            T,
        )
        .unwrap()
        .shape
        .reversed();
        let band = ogeom_algo::make_face_with_pcurves(
            &mut m,
            carrier(2.0, 2.0, 0.0, 3.0),
            &[low, vec![high.reversed()]],
            T,
        )
        .unwrap()
        .shape;
        let top = cap(&mut m, &high, 3.0, false);
        let shell = m.add_shell(&[bottom, band, top]).unwrap();
        let solid = ogeom_algo::make_solid(&mut m, &[shell]).unwrap().shape;
        let fixed = ogeom_heal::fix_shape(&mut m, &solid, T).unwrap();
        assert_eq!(fixed.report.band_seams_made, 1);
        assert_eq!(
            fixed.history.modified(&high).len(),
            if segmented { 2 } else { 0 }
        );
        let v =
            ogeom_algo::volume_as_flagged(&m, &fixed.shape, Default::default(), None, T).unwrap();
        // Bound the missing sector by a strip one reach wide across the drum.
        approx::assert_abs_diff_eq!(v.mass, 12.0 * PI, epsilon = 4.0 * 3.0 * reach.get());
        assert_stable(&mut m, &fixed.shape);
    }
}

fn halves(m: &mut Model, z: f64, angle: f64) -> Vec<Shape> {
    let c = CircleCurve::new(Circle::new(frame(z, angle), 2.0, T).unwrap());
    let a = ogeom_algo::make_edge(m, c.into(), (0.0, PI), T)
        .unwrap()
        .shape;
    let (start, end) = ogeom_algo::edge_vertices(m, &a).unwrap().unwrap();
    let b = ogeom_algo::make_edge_between(m, c.into(), (PI, TAU), &end, &start, T)
        .unwrap()
        .shape;
    vec![a, b]
}

#[test]
fn segmented_rims_without_a_shared_vertex_column_are_refused() {
    let mut m = Model::new();
    let low = halves(&mut m, 0.0, 0.0);
    let high = halves(&mut m, 3.0, PI / 2.0)
        .iter()
        .rev()
        .map(Shape::reversed)
        .collect();
    let band =
        ogeom_algo::make_face_with_pcurves(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &[low, high], T)
            .unwrap()
            .shape;
    let error = ogeom_heal::fix_shape(&mut m, &band, T).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("segmented rims have no common column"),
        "{error}"
    );
}

#[test]
fn fixing_a_band_keeps_both_vertices_and_splits_the_shared_rim() {
    let (r, h) = (2.0, 3.0);
    let (mut model, solid) = seamless_drum(r, h);
    let old = explore_unique(&model, &solid, ShapeType::Vertex).unwrap();
    let rims = explore_unique(&model, &solid, ShapeType::Edge).unwrap();
    let fixed = ogeom_heal::fix_shape(&mut model, &solid, T).unwrap();
    use SurfaceKind::{Cylinder, Plane};
    assert_repaired(&model, &fixed, &[Plane, Cylinder, Plane], PI * r * r * h);
    let vertices = explore_unique(&model, &fixed.shape, ShapeType::Vertex).unwrap();
    assert_eq!(vertices.len(), 3);
    assert!(old.iter().all(|v| vertices.iter().any(|p| p.is_same(v))));
    let split = rims
        .iter()
        .find(|e| fixed.history.modified(e).len() == 2)
        .unwrap();
    let edges = explore_unique(&model, &fixed.shape, ShapeType::Edge).unwrap();
    assert!(
        fixed
            .history
            .modified(split)
            .iter()
            .all(|e| edges.iter().any(|p| p.is_same(e)))
    );
    assert_stable(&mut model, &fixed.shape);
}

#[test]
fn drum_trims_belong_only_to_the_surviving_faces() {
    for bare in [true, false] {
        let mut m = Model::new();
        let low = ring(&mut m, 2.0, 0.0, 0.0);
        let high = ring(&mut m, 2.0, 3.0, PI);
        let surface = carrier(2.0, 2.0, 0.0, 3.0);
        let band = if bare {
            let id = m.geometry_mut().add_surface(surface);
            let a = m.add_wire(std::slice::from_ref(&low)).unwrap();
            let b = m.add_wire(&[high.reversed()]).unwrap();
            ogeom_algo::make_face_on(&mut m, id, &[a, b], T)
                .unwrap()
                .shape
        } else {
            wall(&mut m, surface, &low, &high)
        };
        let bottom = cap(&mut m, &low, 0.0, true);
        let top = cap(&mut m, &high, 3.0, false);
        let shell = m.add_shell(&[bottom, band, top]).unwrap();
        let solid = ogeom_algo::make_solid(&mut m, &[shell]).unwrap().shape;
        let fixed = ogeom_heal::fix_shape(&mut m, &solid, T).unwrap();
        let faces = explore_unique(&m, &fixed.shape, ShapeType::Face).unwrap();
        for e in explore_unique(&m, &fixed.shape, ShapeType::Edge).unwrap() {
            let data = m.node(&e).unwrap().data().as_edge().unwrap();
            for id in data.representations.iter().filter_map(EdgeRepr::surface) {
                assert!(
                    faces.iter().any(|f| {
                        m.node(f).unwrap().data().as_face().unwrap().surface == id
                            && explore_unique(&m, f, ShapeType::Edge)
                                .unwrap()
                                .iter()
                                .any(|edge| edge.is_same(&e))
                    }),
                    "orphan trim on {id:?}"
                );
            }
        }
        assert_eq!(fixed.report.edges_trimmed, 0);
        assert_repaired(
            &m,
            &fixed,
            &[
                SurfaceKind::Plane,
                SurfaceKind::Cylinder,
                SurfaceKind::Plane,
            ],
            12.0 * PI,
        );
        assert_stable(&mut m, &fixed.shape);
    }
}

#[test]
fn a_seamed_wall_with_a_hole_is_not_a_skipped_band() {
    let mut m = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut m, Frame::WORLD, 2.0, 3.0, T)
        .unwrap()
        .shape;
    let side = explore_unique(&m, &drum, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let id = m.node(f).unwrap().data().as_face().unwrap().surface;
            m.geometry().surface(id).unwrap().kind() == SurfaceKind::Cylinder
        })
        .unwrap();
    let window = ogeom_algo::make_polygon(
        &mut m,
        &[
            Point::new(-3.0, -1.0, 1.0),
            Point::new(-3.0, 1.0, 1.0),
            Point::new(-3.0, 1.0, 2.0),
            Point::new(-3.0, -1.0, 2.0),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let split = ogeom_heal::split_face(
        &mut m,
        &drum,
        &side,
        &[window],
        ogeom_heal::Projection::Along(Direction::X),
        T,
    )
    .unwrap();
    assert!(
        split
            .history
            .modified(&side)
            .iter()
            .any(|f| m.children_of(f).unwrap().len() == 2)
    );
    let fixed = ogeom_heal::fix_shape(&mut m, &split.shape, T).unwrap();
    assert_eq!(fixed.report.band_seams_made, 0);
    assert_eq!(fixed.report.band_seams_skipped, 0);
    assert_stable(&mut m, &fixed.shape);
}

#[test]
fn a_frustum_needs_oppositely_wound_rims() {
    use SurfaceKind::{Cone, Plane};
    let mut model = Model::new();
    let (a, b, h) = (4.0, 2.0, 5.0);
    let solid = ogeom_algo::make_cone(&mut model, ogeom_math::Frame::WORLD, a, b, h, T)
        .unwrap()
        .shape;
    let wrong = without_seams(&mut model, &solid, true);
    let error = ogeom_heal::fix_shape(&mut model, &wrong, T).unwrap_err();
    assert!(
        error.to_string().contains("inconsistent rim winding"),
        "{error}"
    );
    let bare = without_seams(&mut model, &solid, false);
    let fixed = ogeom_heal::fix_shape(&mut model, &bare, T).unwrap();
    assert_repaired(
        &model,
        &fixed,
        &[Plane, Cone, Plane],
        PI * h * (a * a + a * b + b * b) / 3.0,
    );
}

#[test]
fn missing_seams_on_imported_outer_walls_and_bores() {
    use SurfaceKind::{Cylinder, Plane, Torus};
    // Above the washer's cylindrical base the radial section is symmetric
    // about r = 23.75. At height z the width is 12.5 + 2 sqrt(r²-z²) up
    // to the flat top, then 4 sqrt(r²-z²) through the two raised lips.
    // Revolve the integrated section at its centroid.
    let (r, z) = (1.5_f64, 0.425_f64);
    let lips = 12.5 * z + PI * r * r - z * (r * r - z * z).sqrt() - r * r * (z / r).asin();
    let washer = PI * (31.5 * 31.5 - 16.0 * 16.0) * 1.5 + 2.0 * PI * 23.75 * lips;
    for (file, kinds, volume) in [
        (
            "drum_in_inches_and_degrees.step",
            &[Plane, Plane, Cylinder][..],
            PI * 25.4 * 25.4 * 50.8,
        ),
        (
            "nist_ftc_11_asme1_rb.stp",
            &[Plane, Plane, Cylinder, Cylinder, Torus, Torus][..],
            washer,
        ),
    ] {
        let path = format!("{}/../../tests/corpus/{file}", env!("CARGO_MANIFEST_DIR"));
        let mut import = ogeom_io::read_step(&std::fs::read_to_string(path).unwrap(), T).unwrap();
        let model = import.document.model_mut();
        let bare = without_seams(model, &import.solids[0], false);
        let fixed = ogeom_heal::fix_shape(model, &bare, T).unwrap();
        assert_repaired(model, &fixed, kinds, volume);
    }
}

#[test]
fn the_imported_part_repairs_its_same_parameter_claims() {
    let path = format!(
        "{}/../../tests/corpus/nist_ftc_11_asme1_rb.stp",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(path).unwrap();
    let mut import = ogeom_io::read_step(&text, T).unwrap();
    let solid = import.solids[0].clone();
    let report = ogeom_heal::repair_same_parameter(import.document.model_mut(), &solid, T).unwrap();
    assert!(report.checked > 0);
    // Imported pcurves are fitted against the file's own slop. Some edges
    // widen, and afterwards every claim is true.
    let all_true = ogeom_topo::explore(
        import.document.model(),
        &solid,
        ogeom_topo::Filter::OfType(ogeom_topo::ShapeType::Edge),
    )
    .unwrap()
    .iter()
    .all(|e| {
        import
            .document
            .model()
            .node(e)
            .and_then(|n| n.data().as_edge())
            .is_some_and(ogeom_topo::EdgeData::same_parameter)
    });
    assert!(all_true, "every edge's claim holds after the repair");
}

fn start_of(m: &Model, edge: &Shape) -> Shape {
    ogeom_algo::edge_vertices(m, edge).unwrap().unwrap().0
}

fn at(z: f64, t: f64) -> Point {
    Point::new(2.0 * t.cos(), 2.0 * t.sin(), z)
}

/// A circle of radius two at height `z` in arcs between the given angles,
/// increasing and within one turn.
fn arcs(m: &mut Model, z: f64, starts: &[f64]) -> Vec<Shape> {
    let c = CircleCurve::new(Circle::new(frame(z, 0.0), 2.0, T).unwrap());
    let vertices: Vec<Shape> = starts
        .iter()
        .map(|t| ogeom_algo::make_vertex(m, at(z, *t)).shape)
        .collect();
    (0..starts.len())
        .map(|i| {
            let j = (i + 1) % starts.len();
            let end = if j == 0 { starts[0] + TAU } else { starts[j] };
            ogeom_algo::make_edge_between(
                m,
                c.into(),
                (starts[i], end),
                &vertices[i],
                &vertices[j],
                T,
            )
            .unwrap()
            .shape
        })
        .collect()
}

fn band_of(m: &mut Model, surface: SurfaceGeometry, low: &[Shape], high: &[Shape]) -> Shape {
    let high = high.iter().rev().map(Shape::reversed).collect();
    ogeom_algo::make_face_with_pcurves(m, surface, &[low.to_vec(), high], T)
        .unwrap()
        .shape
}

fn disc(m: &mut Model, ring: &[Shape], z: f64, bottom: bool) -> Shape {
    let plane = PlaneSurface::new(Plane::new(frame(z, 0.0)));
    let face = ogeom_algo::make_face_with_pcurves(m, plane.into(), &[ring.to_vec()], T)
        .unwrap()
        .shape;
    if bottom { face.reversed() } else { face }
}

/// A seamed drum of radius two from `rim` at height `z` to a capped circle
/// at `to`, starting on the rim's column. Its seam holds the rim's vertex.
fn collar(m: &mut Model, rim: &Shape, z: f64, to: f64, angle: f64) -> [Shape; 2] {
    collar_of(m, 2.0, rim, (z, to), angle)
}

/// [`collar`] of radius `r`, from `rim` at `z` to `to`.
fn collar_of(m: &mut Model, r: f64, rim: &Shape, (z, to): (f64, f64), angle: f64) -> [Shape; 2] {
    let end = ring(m, r, to, angle);
    if to < z {
        let surface = carrier(r, r, to, z - to);
        let band = ogeom_algo::make_band_of_rings(
            m,
            &surface,
            std::slice::from_ref(&end),
            &[rim.reversed()],
            T,
        )
        .unwrap();
        [cap(m, &end, to, true), band]
    } else {
        let surface = carrier(r, r, z, to - z);
        let band = ogeom_algo::make_band_of_rings(
            m,
            &surface,
            std::slice::from_ref(rim),
            &[end.reversed()],
            T,
        )
        .unwrap();
        [band, cap(m, &end, to, false)]
    }
}

fn solid_of(m: &mut Model, faces: &[Shape]) -> Shape {
    let shell = m.add_shell(faces).unwrap();
    ogeom_algo::make_solid(m, &[shell]).unwrap().shape
}

fn assert_closed(m: &mut Model, fixed: &ogeom_heal::Fixed, volume: f64) {
    assert!(fixed.report.after.is_valid(), "{}", fixed.report.after);
    let shells = explore_unique(m, &fixed.shape, ShapeType::Shell).unwrap();
    assert_eq!(shells.len(), 1);
    assert!(ogeom_algo::is_shell_closed(m, &shells[0]).unwrap());
    let measured =
        ogeom_algo::volume_as_flagged(m, &fixed.shape, Default::default(), None, T).unwrap();
    // Closed-form integration over analytic faces and circular trims.
    approx::assert_relative_eq!(measured.mass, volume, max_relative = 1e-10);
    assert_stable(m, &fixed.shape);
}

type Snapshot = Vec<(Shape, ogeom_topo::NodeData, Vec<Shape>)>;

fn snapshot(m: &Model, shape: &Shape) -> Snapshot {
    let mut out = Vec::new();
    for kind in [
        ShapeType::Shell,
        ShapeType::Face,
        ShapeType::Wire,
        ShapeType::Edge,
        ShapeType::Vertex,
    ] {
        for s in explore_unique(m, shape, kind).unwrap() {
            let data = m.node(&s).unwrap().data().clone();
            let children = m.children_of(&s).unwrap();
            out.push((s, data, children));
        }
    }
    out
}

fn assert_unchanged(m: &Model, before: &Snapshot) {
    for (s, data, children) in before {
        assert_eq!(m.node(s).unwrap().data(), data, "{s:?}");
        assert_eq!(&m.children_of(s).unwrap(), children, "{s:?}");
    }
}

const ORDERS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

/// Faces that could not be oriented by their mesh used to keep whatever
/// way sewing left them. The bare band takes provisional trims, sews, and
/// the shell faces out.
#[test]
fn a_bare_band_among_loose_inward_caps_is_sewn_facing_out() {
    use SurfaceKind::{Cylinder, Plane};
    let mut m = Model::new();
    let low = ring(&mut m, 2.0, 0.0, 0.0);
    let high = ring(&mut m, 2.0, 3.0, PI);
    let id = m.geometry_mut().add_surface(carrier(2.0, 2.0, 0.0, 3.0));
    let wires = [
        m.add_wire(std::slice::from_ref(&low)).unwrap(),
        m.add_wire(&[high.reversed()]).unwrap(),
    ];
    let band = ogeom_algo::make_face_on(&mut m, id, &wires, T)
        .unwrap()
        .shape;
    let a = ring(&mut m, 2.0, 0.0, 0.0);
    let b = ring(&mut m, 2.0, 3.0, PI);
    // Each cap faces into the drum.
    let faces = [
        cap(&mut m, &a, 0.0, false),
        band,
        cap(&mut m, &b, 3.0, true),
    ];
    let shell = m.add_shell(&faces).unwrap();
    let fixed = ogeom_heal::fix_shape(&mut m, &shell, T).unwrap();
    assert_eq!(fixed.report.sewn, Some((2, 0)));
    assert_repaired(&m, &fixed, &[Plane, Cylinder, Plane], 12.0 * PI);
    assert_stable(&mut m, &fixed.shape);
}

/// The tail or notch is read from the band's trims, so the bare band needs
/// provisional ones before the rim can be judged a closed turn.
#[test]
fn a_bare_band_loses_its_tail_or_notch_before_its_seam() {
    for notch in [false, true] {
        let mut m = Model::new();
        let c = CircleCurve::new(Circle::new(frame(0.0, 0.0), 2.0, T).unwrap());
        let edge = |m: &mut Model, range, a: &Shape, b: &Shape| {
            ogeom_algo::make_edge_between(m, c.into(), range, a, b, T)
                .unwrap()
                .shape
        };
        let low = if notch {
            let [a, b, k] =
                [0.0, 0.5, 0.3].map(|t| ogeom_algo::make_vertex(&mut m, at(0.0, t)).shape);
            vec![
                edge(&mut m, (0.3, TAU), &k, &a),
                edge(&mut m, (0.0, 0.5), &a, &b),
                edge(&mut m, (0.3, 0.5), &k, &b).reversed(),
            ]
        } else {
            let whole = ogeom_algo::make_edge(&mut m, c.into(), (0.0, TAU), T)
                .unwrap()
                .shape;
            let a = start_of(&m, &whole);
            let b = ogeom_algo::make_vertex(&mut m, at(0.0, 0.5)).shape;
            vec![
                whole,
                edge(&mut m, (0.0, 0.5), &a, &b),
                edge(&mut m, (0.0, 0.5), &a, &b).reversed(),
            ]
        };
        let high = ring(&mut m, 2.0, 3.0, PI);
        let id = m.geometry_mut().add_surface(carrier(2.0, 2.0, 0.0, 3.0));
        let wires = [
            m.add_wire(&low).unwrap(),
            m.add_wire(&[high.reversed()]).unwrap(),
        ];
        let band = ogeom_algo::make_face_on(&mut m, id, &wires, T)
            .unwrap()
            .shape;
        let fixed =
            ogeom_heal::fix_shape(&mut m, &band, T).unwrap_or_else(|e| panic!("{notch}: {e}"));
        let report = &fixed.report;
        assert_eq!(
            (report.tails_stripped, report.notches_cut),
            if notch { (0, 1) } else { (1, 0) }
        );
        assert_eq!(report.band_seams_made, 1);
        assert!(report.after.is_valid(), "{}", report.after);
        let area = ogeom_algo::surface_properties(&m, &fixed.shape, Default::default(), T)
            .unwrap()
            .mass;
        // Closed-form integration over the wall of radius two and height three.
        approx::assert_relative_eq!(area, 12.0 * PI, max_relative = 1e-10);
        assert_stable(&mut m, &fixed.shape);
    }
}

/// Both outer rims are held at angle zero by seamed neighbours. Only
/// cutting both inner rims there gives every band a column, whichever
/// order the faces come in.
#[test]
fn a_stack_between_held_rims_is_planned_whole() {
    for order in ORDERS {
        for flip in [false, true] {
            let mut m = Model::new();
            let a = ring(&mut m, 2.0, 0.0, 0.0);
            let b = ring(&mut m, 2.0, 3.0, PI / 3.0);
            let c = ring(&mut m, 2.0, 6.0, 2.0 * PI / 3.0);
            let d = ring(&mut m, 2.0, 9.0, 0.0);
            let bands = [
                wall(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &a, &b),
                wall(&mut m, carrier(2.0, 2.0, 3.0, 3.0), &b, &c),
                wall(&mut m, carrier(2.0, 2.0, 6.0, 3.0), &c, &d),
            ];
            let mut faces = collar(&mut m, &a, 0.0, -3.0, 0.0).to_vec();
            faces.extend(order.map(|i| bands[i].clone()));
            faces.extend(collar(&mut m, &d, 9.0, 12.0, 0.0));
            if flip {
                faces.reverse();
            }
            let solid = solid_of(&mut m, &faces);
            let fixed = ogeom_heal::fix_shape(&mut m, &solid, T)
                .unwrap_or_else(|e| panic!("{order:?} {flip}: {e}"));
            assert_eq!(fixed.report.band_seams_made, 3);
            assert!(fixed.history.modified(&a).is_empty());
            assert!(fixed.history.modified(&d).is_empty());
            assert_eq!(fixed.history.modified(&b).len(), 2);
            assert_eq!(fixed.history.modified(&c).len(), 2);
            // Five drums of radius two and height three.
            assert_closed(&mut m, &fixed, 60.0 * PI);
        }
    }
}

/// The circle between two segmented rims takes its one cut on the only
/// column both have a vertex on, whichever band comes first.
#[test]
fn segmented_rims_sharing_a_column_meet_through_the_rim_between() {
    for flip in [false, true] {
        let mut m = Model::new();
        let low = arcs(&mut m, 0.0, &[0.0, 2.0 * PI / 3.0, 4.0 * PI / 3.0]);
        let mid = ring(&mut m, 2.0, 3.0, PI / 2.0);
        let high = arcs(&mut m, 6.0, &[PI / 3.0, PI, 4.0 * PI / 3.0]);
        let mid_ring = std::slice::from_ref(&mid);
        let mut bands = vec![
            band_of(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &low, mid_ring),
            band_of(&mut m, carrier(2.0, 2.0, 3.0, 3.0), mid_ring, &high),
        ];
        if flip {
            bands.reverse();
        }
        let mut faces = vec![disc(&mut m, &low, 0.0, true)];
        faces.extend(bands);
        faces.push(disc(&mut m, &high, 6.0, false));
        let solid = solid_of(&mut m, &faces);
        let fixed =
            ogeom_heal::fix_shape(&mut m, &solid, T).unwrap_or_else(|e| panic!("{flip}: {e}"));
        assert_eq!(fixed.report.band_seams_made, 2);
        let pieces = fixed.history.modified(&mid);
        assert_eq!(pieces.len(), 2);
        let ends: Vec<Point> = pieces
            .iter()
            .map(|p| {
                let v = start_of(&m, p);
                m.node(&v).unwrap().data().as_vertex().unwrap().point
            })
            .collect();
        assert!(
            ends.iter()
                .any(|p| p.distance(at(3.0, 4.0 * PI / 3.0)) <= T.confusion())
        );
        assert!(
            low.iter()
                .chain(&high)
                .all(|e| fixed.history.modified(e).is_empty())
        );
        assert_closed(&mut m, &fixed, 24.0 * PI);
    }
}

/// Two rims cut on the same three columns can take their seam on any of
/// them; it goes on the one least far round, wherever the band's wires
/// start.
#[test]
fn the_seam_column_does_not_depend_on_where_a_wire_starts() {
    let thirds = [0.0, 2.0 * PI / 3.0, 4.0 * PI / 3.0];
    for (k, l) in [(0, 0), (1, 0), (0, 2), (2, 1)] {
        let mut m = Model::new();
        let low = arcs(&mut m, 0.0, &thirds);
        let high = arcs(&mut m, 3.0, &thirds);
        let (mut from_low, mut from_high) = (low.clone(), high.clone());
        from_low.rotate_left(k);
        from_high.rotate_left(l);
        let faces = [
            disc(&mut m, &low, 0.0, true),
            band_of(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &from_low, &from_high),
            disc(&mut m, &high, 3.0, false),
        ];
        let solid = solid_of(&mut m, &faces);
        let fixed = ogeom_heal::fix_shape(&mut m, &solid, T).unwrap();
        assert_eq!(fixed.report.band_seams_made, 1, "{k} {l}");
        let seams: Vec<Point> = explore_unique(&m, &fixed.shape, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| {
                let data = m.node(e).unwrap().data().as_edge().unwrap();
                let Some(EdgeRepr::Curve3d { curve, .. }) = data.curve3d() else {
                    return false;
                };
                matches!(m.geometry().curve(*curve), Some(ogeom_geom::Curve::Line(_)))
            })
            .map(|e| {
                let v = start_of(&m, &e);
                m.node(&v).unwrap().data().as_vertex().unwrap().point
            })
            .collect();
        assert_eq!(seams.len(), 1, "{k} {l}");
        // On column zero, at either end.
        let foot = Point::new(seams[0].x, seams[0].y, 0.0);
        assert!(
            foot.distance(at(0.0, 0.0)) <= T.confusion(),
            "{k} {l}: {:?}",
            seams[0]
        );
        assert_closed(&mut m, &fixed, 12.0 * PI);
    }
}

/// Where the shared columns stand a hair either side of the carrier's x
/// axis, the seam goes on the column there, from either wire first: the
/// rank is how far round both rims' columns stand, by size. Where two
/// columns stand as far round either side, it goes on the counterclockwise
/// one, from either wire first.
#[test]
fn the_seam_column_is_ranked_by_both_rims_either_side_of_the_axis() {
    let thirds = |d: f64| [d, 2.0 * PI / 3.0, 4.0 * PI / 3.0];
    let cases = [
        (thirds(0.0), thirds(0.0), 0.0),
        (thirds(-1e-12), thirds(-1e-12), 0.0),
        (thirds(1e-12), thirds(-1e-12), 0.0),
        (thirds(-1e-12), thirds(1e-12), 0.0),
        (thirds(-1e-9), thirds(-1e-9), 0.0),
        (
            [-PI / 3.0, PI / 3.0, PI],
            [-PI / 3.0, PI / 3.0, PI],
            PI / 3.0,
        ),
    ];
    for (lo, hi, expected) in cases {
        for low_first in [true, false] {
            let label = format!("{lo:?} {hi:?} {low_first}");
            let mut m = Model::new();
            let low = arcs(&mut m, 0.0, &lo);
            let high = arcs(&mut m, 3.0, &hi);
            let high_back: Vec<Shape> = high.iter().rev().map(Shape::reversed).collect();
            let wires = if low_first {
                vec![low.clone(), high_back]
            } else {
                vec![high_back, low.clone()]
            };
            let band =
                ogeom_algo::make_face_with_pcurves(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &wires, T)
                    .unwrap()
                    .shape;
            let faces = [
                disc(&mut m, &low, 0.0, true),
                band,
                disc(&mut m, &high, 3.0, false),
            ];
            let solid = solid_of(&mut m, &faces);
            let fixed =
                ogeom_heal::fix_shape(&mut m, &solid, T).unwrap_or_else(|e| panic!("{label}: {e}"));
            assert_eq!(fixed.report.band_seams_made, 1, "{label}");
            let feet: Vec<Point> = explore_unique(&m, &fixed.shape, ShapeType::Edge)
                .unwrap()
                .into_iter()
                .filter(|e| {
                    let data = m.node(e).unwrap().data().as_edge().unwrap();
                    let Some(EdgeRepr::Curve3d { curve, .. }) = data.curve3d() else {
                        return false;
                    };
                    matches!(m.geometry().curve(*curve), Some(ogeom_geom::Curve::Line(_)))
                })
                .map(|e| {
                    let v = start_of(&m, &e);
                    let p = m.node(&v).unwrap().data().as_vertex().unwrap().point;
                    Point::new(p.x, p.y, 0.0)
                })
                .collect();
            assert_eq!(feet.len(), 1, "{label}");
            assert!(
                feet[0].distance(at(0.0, expected)) <= T.confusion(),
                "{label}: {:?}",
                feet[0]
            );
            assert_closed(&mut m, &fixed, 12.0 * PI);
        }
    }
}

/// A segmented rim below and a held rim above: both free circles between
/// them must take the held rim's column, which the segmented rim also has.
#[test]
fn segmented_and_held_rims_plan_every_free_circle_together() {
    for order in ORDERS {
        let mut m = Model::new();
        let r0 = arcs(&mut m, 0.0, &[0.0, 2.0 * PI / 3.0, 4.0 * PI / 3.0]);
        let r1 = ring(&mut m, 2.0, 3.0, PI / 2.0);
        let r2 = ring(&mut m, 2.0, 6.0, PI / 4.0);
        let r3 = ring(&mut m, 2.0, 9.0, 4.0 * PI / 3.0);
        let bands = [
            band_of(
                &mut m,
                carrier(2.0, 2.0, 0.0, 3.0),
                &r0,
                std::slice::from_ref(&r1),
            ),
            wall(&mut m, carrier(2.0, 2.0, 3.0, 3.0), &r1, &r2),
            wall(&mut m, carrier(2.0, 2.0, 6.0, 3.0), &r2, &r3),
        ];
        let mut faces = vec![disc(&mut m, &r0, 0.0, true)];
        faces.extend(order.map(|i| bands[i].clone()));
        faces.extend(collar(&mut m, &r3, 9.0, 12.0, 4.0 * PI / 3.0));
        let solid = solid_of(&mut m, &faces);
        let fixed =
            ogeom_heal::fix_shape(&mut m, &solid, T).unwrap_or_else(|e| panic!("{order:?}: {e}"));
        assert_eq!(fixed.report.band_seams_made, 3);
        assert_eq!(fixed.history.modified(&r1).len(), 2);
        assert_eq!(fixed.history.modified(&r2).len(), 2);
        assert!(fixed.history.modified(&r3).is_empty());
        // Four drums of radius two and height three.
        assert_closed(&mut m, &fixed, 48.0 * PI);
    }
}

/// One cut cannot put the free circle on both held columns.
#[test]
fn a_free_circle_between_two_held_columns_is_refused_unchanged() {
    let mut m = Model::new();
    let a = ring(&mut m, 2.0, 0.0, 0.0);
    let b = ring(&mut m, 2.0, 3.0, PI / 4.0);
    let c = ring(&mut m, 2.0, 6.0, PI / 2.0);
    let mut faces = collar(&mut m, &a, 0.0, -3.0, 0.0).to_vec();
    faces.push(wall(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &a, &b));
    faces.push(wall(&mut m, carrier(2.0, 2.0, 3.0, 3.0), &b, &c));
    faces.extend(collar(&mut m, &c, 6.0, 9.0, PI / 2.0));
    let solid = solid_of(&mut m, &faces);
    let before = snapshot(&m, &solid);
    let error = ogeom_heal::fix_shape(&mut m, &solid, T).unwrap_err();
    assert_unchanged(&m, &before);
    assert!(
        error
            .to_string()
            .contains("no rim cuts give every band a common column"),
        "{error}"
    );
}

/// Columns further apart than confusion but within a stated entity
/// tolerance can be neither shared nor cut: the piece would be shorter
/// than what its own vertex or edge claims to resolve. Past that, the cut
/// is made once, and a second repair finds nothing to collapse.
#[test]
fn a_stagger_inside_a_stated_tolerance_is_refused_by_name() {
    // Edge reach, vertex reach, stagger as arc length, refused.
    for (edge, vertex, arc, refused) in [
        (1e-6, 0.0, 5e-7, true),
        (1e-6, 0.0, 4e-6, false),
        (0.0, 1e-4, 4e-5, true),
        (0.0, 1e-4, 4e-4, false),
    ] {
        let mut m = Model::new();
        let low = ring(&mut m, 2.0, 0.0, 0.0);
        let high = ring(&mut m, 2.0, 3.0, arc / 2.0);
        for rim in [&low, &high] {
            if edge > 0.0 {
                m.widen(rim, ogeom_core::Tolerance::new_in(edge, T).unwrap())
                    .unwrap();
            }
            if vertex > 0.0 {
                let v = start_of(&m, rim);
                m.widen(&v, ogeom_core::Tolerance::new_in(vertex, T).unwrap())
                    .unwrap();
            }
        }
        let faces = [
            cap(&mut m, &low, 0.0, true),
            wall(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &low, &high),
            cap(&mut m, &high, 3.0, false),
        ];
        let solid = solid_of(&mut m, &faces);
        let before = snapshot(&m, &solid);
        let result = ogeom_heal::fix_shape(&mut m, &solid, T);
        if refused {
            let error = result.unwrap_err();
            assert_unchanged(&m, &before);
            assert!(
                error.to_string().contains("within a stated tolerance"),
                "{arc}: {error}"
            );
        } else {
            let fixed = result.unwrap_or_else(|e| panic!("{arc}: {e}"));
            assert_eq!(fixed.report.band_seams_made, 1);
            assert_closed(&mut m, &fixed, 12.0 * PI);
        }
    }
}

/// Widen the edge alone, as an edit of its data can leave it: building
/// or widening through the model would widen its vertex with it.
fn wider_than_its_vertex(m: &mut Model, edge: &Shape, reach: ogeom_core::Tolerance) {
    let Some(ogeom_topo::NodeData::Edge(data)) = m.node_mut(edge).map(|n| n.data_mut()) else {
        panic!("not an edge");
    };
    data.widen(reach);
    let v = start_of(m, edge);
    assert!(m.tolerance_of(&v).unwrap().unwrap().get() < reach.get());
}

/// The edge states more than its vertex: the rim is accepted at the
/// edge's reach, so the cut pieces must end within it too.
#[test]
fn a_short_turn_looser_than_its_vertex_is_cut() {
    let reach = ogeom_core::Tolerance::new_in(1e-6, T).unwrap();
    let short = 4e-7;
    let mut m = Model::new();
    let v = ogeom_algo::make_vertex(&mut m, at(3.0, 0.0)).shape;
    let c = CircleCurve::new(Circle::new(frame(3.0, 0.0), 2.0, T).unwrap());
    let data = {
        let wide = ogeom_algo::make_vertex(&mut m, at(3.0, 0.0)).shape;
        m.widen(&wide, reach).unwrap();
        let e =
            ogeom_algo::make_edge_between(&mut m, c.into(), (0.0, TAU - short), &wide, &wide, T)
                .unwrap()
                .shape;
        m.node(&e).unwrap().data().as_edge().unwrap().clone()
    };
    let high = m.add_edge(data, &[v.clone(), v]).unwrap();
    wider_than_its_vertex(&mut m, &high, reach);
    let low = halves(&mut m, 0.0, -short / 2.0);
    let faces = [
        disc(&mut m, &low, 0.0, true),
        band_of(
            &mut m,
            carrier(2.0, 2.0, 0.0, 3.0),
            &low,
            std::slice::from_ref(&high),
        ),
        cap(&mut m, &high, 3.0, false),
    ];
    let solid = solid_of(&mut m, &faces);
    let fixed = ogeom_heal::fix_shape(&mut m, &solid, T).unwrap();
    assert_eq!(fixed.report.band_seams_made, 1);
    assert_eq!(fixed.history.modified(&high).len(), 2);
    let v = ogeom_algo::volume_as_flagged(&m, &fixed.shape, Default::default(), None, T).unwrap();
    // Bound the missing sector by a strip one reach wide across the drum.
    approx::assert_abs_diff_eq!(v.mass, 12.0 * PI, epsilon = 4.0 * 3.0 * reach.get());
    assert_stable(&mut m, &fixed.shape);
}

/// A cap whose plane misses the rim cannot take the pieces of a cut, so
/// the other rim is cut. With both caps off, the repair is refused before
/// anything is changed.
#[test]
fn a_cap_off_its_rim_takes_no_cut() {
    for both in [true, false] {
        let mut m = Model::new();
        let low = ring(&mut m, 2.0, 0.0, 0.0);
        let high = ring(&mut m, 2.0, 3.0, PI);
        let bottom = cap(&mut m, &low, 0.0, true);
        let top = cap(&mut m, &high, 3.0, false);
        let band = wall(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &low, &high);
        let mut lift = vec![(top.clone(), 3.0)];
        if both {
            lift.push((bottom.clone(), 0.0));
        }
        for (face, z) in lift {
            let id = m.node(&face).unwrap().data().as_face().unwrap().surface;
            // A millimetre off, far past any stated reach.
            *m.geometry_mut().surface_mut(id).unwrap() =
                PlaneSurface::new(Plane::new(frame(z + 1e-3, 0.0))).into();
        }
        let solid = solid_of(&mut m, &[bottom, band, top]);
        let before = snapshot(&m, &solid);
        let result = ogeom_heal::fix_shape(&mut m, &solid, T);
        if both {
            let error = result.unwrap_err();
            assert_unchanged(&m, &before);
            assert!(error.to_string().contains("off-cap circle"), "{error}");
        } else {
            let fixed = result.unwrap();
            assert_eq!(fixed.report.band_seams_made, 1);
            assert_eq!(fixed.history.modified(&low).len(), 2);
            assert!(fixed.history.modified(&high).is_empty());
        }
    }
}

/// A quarter of the wall with a window in it has two wires and no seam,
/// but neither wire goes round: it is not a band the repair skipped.
#[test]
fn a_partial_wall_with_a_hole_is_not_a_skipped_band() {
    let mut m = Model::new();
    let quad = |m: &mut Model, (t0, t1): (f64, f64), (z0, z1): (f64, f64)| {
        let [a, b, c, d] = [(t0, z0), (t1, z0), (t1, z1), (t0, z1)]
            .map(|(t, z)| ogeom_algo::make_vertex(m, at(z, t)).shape);
        let arc = |m: &mut Model, z: f64, from: &Shape, to: &Shape| {
            let circle = CircleCurve::new(Circle::new(frame(z, 0.0), 2.0, T).unwrap());
            ogeom_algo::make_edge_between(m, circle.into(), (t0, t1), from, to, T)
                .unwrap()
                .shape
        };
        let line = |m: &mut Model, (t, from, to): (f64, &Shape, &Shape), (lo, hi): (f64, f64)| {
            let curve = ogeom_geom::LineCurve::segment(at(lo, t), at(hi, t), T).unwrap();
            ogeom_algo::make_edge_between(m, curve.into(), (0.0, hi - lo), from, to, T)
                .unwrap()
                .shape
        };
        vec![
            arc(m, z0, &a, &b),
            line(m, (t1, &b, &c), (z0, z1)),
            arc(m, z1, &d, &c).reversed(),
            line(m, (t0, &a, &d), (z0, z1)).reversed(),
        ]
    };
    let outer = quad(&mut m, (0.0, PI / 2.0), (0.0, 3.0));
    let window: Vec<Shape> = quad(&mut m, (PI / 8.0, 3.0 * PI / 8.0), (1.0, 2.0))
        .iter()
        .rev()
        .map(Shape::reversed)
        .collect();
    let face = ogeom_algo::make_face_with_pcurves(
        &mut m,
        carrier(2.0, 2.0, 0.0, 3.0),
        &[outer, window],
        T,
    )
    .unwrap()
    .shape;
    let diagnosis = ogeom_algo::check(&m, &face, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let fixed = ogeom_heal::fix_shape(&mut m, &face, T).unwrap();
    assert_eq!(fixed.report.band_seams_made, 0);
    assert_eq!(fixed.report.band_seams_skipped, 0);
    assert_stable(&mut m, &fixed.shape);
}

/// Cutting a short turn whose edge states more than its vertex: the
/// piece back to the vertex ends where the curve ends, within the edge's
/// reach, so the vertex widens to that reach rather than refusing it.
#[test]
fn splitting_a_short_turn_widens_its_vertex_to_the_edge() {
    let reach = ogeom_core::Tolerance::new_in(1e-6, T).unwrap();
    let short = 4e-7;
    let mut m = Model::new();
    let v = ogeom_algo::make_vertex(&mut m, at(3.0, 0.0)).shape;
    let c = CircleCurve::new(Circle::new(frame(3.0, 0.0), 2.0, T).unwrap());
    let data = {
        let wide = ogeom_algo::make_vertex(&mut m, at(3.0, 0.0)).shape;
        m.widen(&wide, reach).unwrap();
        let e =
            ogeom_algo::make_edge_between(&mut m, c.into(), (0.0, TAU - short), &wide, &wide, T)
                .unwrap()
                .shape;
        m.node(&e).unwrap().data().as_edge().unwrap().clone()
    };
    let high = m.add_edge(data, &[v.clone(), v.clone()]).unwrap();
    wider_than_its_vertex(&mut m, &high, reach);
    let anchor = ogeom_algo::make_vertex(&mut m, at(0.0, PI)).shape;
    let surface = carrier(2.0, 2.0, 0.0, 3.0);
    let built = ogeom_algo::split_ring_on_column(&mut m, &surface, &high, &anchor, T)
        .unwrap()
        .unwrap();
    assert!(m.tolerance_of(&v).unwrap().unwrap().get() >= reach.get());
    let pieces = m.ordered_children_of(&built.shape).unwrap();
    assert_eq!(pieces.len(), 2);
    let cut = start_of(&m, &pieces[0]);
    let p = m.node(&cut).unwrap().data().as_vertex().unwrap().point;
    assert!(p.distance(at(3.0, PI)) <= T.confusion());
}

/// The widest step in the chart, whole turns round the axis set aside,
/// from one edge's end to the next one's start round each wire of `face`.
fn widest_chart_gap(m: &Model, face: &Shape) -> f64 {
    use ogeom_geom::Curve2d as _;
    let sid = m.node(face).unwrap().data().as_face().unwrap().surface;
    let ((u0, u1), _) = m.geometry().surface(sid).unwrap().domain();
    let period = u1 - u0;
    let mut widest = 0.0_f64;
    for wire in m
        .ordered_children_of(&face.oriented(Orientation::Forward))
        .unwrap()
    {
        let ends: Vec<_> = m
            .ordered_children_of(&wire)
            .unwrap()
            .iter()
            .map(|e| {
                let forward = e.orientation() == Orientation::Forward;
                let (id, (a, b)) = match m.node(e).unwrap().data().as_edge().unwrap().pcurve_on(sid)
                {
                    Some(EdgeRepr::PCurve { curve, range, .. }) => (*curve, *range),
                    Some(EdgeRepr::Seam {
                        forward: f,
                        reversed: r,
                        range,
                        ..
                    }) => (if forward { *f } else { *r }, *range),
                    other => panic!("no trim: {other:?}"),
                };
                let c = m.geometry().pcurve(id).unwrap();
                let (p, q) = (c.point_at(a, T).unwrap(), c.point_at(b, T).unwrap());
                if forward { (p, q) } else { (q, p) }
            })
            .collect();
        for k in 0..ends.len() {
            let (end, next) = (ends[k].1, ends[(k + 1) % ends.len()].0);
            let du = (next.x - end.x) - ((next.x - end.x) / period).round() * period;
            widest = widest.max(du.hypot(next.y - end.y));
        }
    }
    widest
}

/// A refusal leaves the model as it was given, byte for byte.
fn assert_refused_unchanged(m: &mut Model, shape: &Shape, says: &str) {
    let before = format!("{m:?}");
    let error = ogeom_heal::fix_shape(m, shape, T).unwrap_err();
    assert!(error.to_string().contains(says), "{says}: {error}");
    assert!(format!("{m:?}") == before, "{says}: the model changed");
}

/// A circle at height `z` whose curve starts on column zero and whose
/// vertex stands `offset` radians along it, stating `stated`.
fn offset_ring(m: &mut Model, z: f64, offset: f64, stated: f64) -> Shape {
    let reach = ogeom_core::Tolerance::new_in(stated, T).unwrap();
    let c = CircleCurve::new(Circle::new(frame(z, 0.0), 2.0, T).unwrap());
    let data = {
        let wide = ogeom_algo::make_vertex(m, at(z, 0.0)).shape;
        m.widen(&wide, ogeom_core::Tolerance::new_in(1.0, T).unwrap())
            .unwrap();
        let e = ogeom_algo::make_edge_between(m, c.into(), (0.0, TAU), &wide, &wide, T)
            .unwrap()
            .shape;
        m.node(&e).unwrap().data().as_edge().unwrap().clone()
    };
    let v = ogeom_algo::make_vertex(m, at(z, offset)).shape;
    m.widen(&v, reach).unwrap();
    m.add_edge(data, &[v.clone(), v]).unwrap()
}

/// A rim vertex standing off its circle's start along the circle, within
/// what it states, shares its curve's column: the seam meets the curve's
/// start and the walk round the chart closes, whatever the offset.
#[test]
fn a_rim_vertex_off_along_its_circle_seams_with_a_closed_chart() {
    use SurfaceKind::{Cylinder, Plane};
    for (offset, stated) in [(2e-6, 1e-5), (2.5e-5, 1e-4)] {
        let mut m = Model::new();
        let low = ring(&mut m, 2.0, 0.0, 0.0);
        let high = offset_ring(&mut m, 3.0, offset, stated);
        let faces = [
            cap(&mut m, &low, 0.0, true),
            wall(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &low, &high),
            cap(&mut m, &high, 3.0, false),
        ];
        let solid = solid_of(&mut m, &faces);
        let fixed =
            ogeom_heal::fix_shape(&mut m, &solid, T).unwrap_or_else(|e| panic!("{offset}: {e}"));
        assert!(fixed.history.modified(&low).is_empty(), "{offset}");
        assert!(fixed.history.modified(&high).is_empty(), "{offset}");
        assert_repaired(&m, &fixed, &[Plane, Cylinder, Plane], 12.0 * PI);
        for face in explore_unique(&m, &fixed.shape, ShapeType::Face).unwrap() {
            // Roundoff in the turned chart, nothing like the offset.
            assert!(widest_chart_gap(&m, &face) <= 1e-12, "{offset}");
        }
        let vertex = explore_unique(&m, &fixed.shape, ShapeType::Vertex)
            .unwrap()
            .into_iter()
            .find(|v| {
                let p = m.node(v).unwrap().data().as_vertex().unwrap().point;
                p.distance(at(3.0, offset)) <= T.confusion()
            })
            .unwrap();
        // The vertex still reaches where its curve starts.
        let reach = m.tolerance_of(&vertex).unwrap().unwrap().get();
        assert!(reach >= at(3.0, offset).distance(at(3.0, 0.0)), "{offset}");
        assert_stable(&mut m, &fixed.shape);
    }
}

/// Each refusal, wherever in the repair it comes, leaves the caller's model
/// exactly as it was: trims attached, gaps stated and faces sewn before it
/// are undone with it.
#[test]
fn a_refused_repair_leaves_the_model_unchanged() {
    // A bare band whose rims wind the same way.
    let bare_same_winding = |m: &mut Model| {
        let low = ring(m, 2.0, 0.0, 0.0);
        let high = ring(m, 2.0, 3.0, PI);
        let id = m.geometry_mut().add_surface(carrier(2.0, 2.0, 0.0, 3.0));
        let wires = [m.add_wire(&[low]).unwrap(), m.add_wire(&[high]).unwrap()];
        ogeom_algo::make_face_on(m, id, &wires, T).unwrap().shape
    };
    {
        let mut m = Model::new();
        let band = bare_same_winding(&mut m);
        assert_refused_unchanged(&mut m, &band, "inconsistent rim winding");
    }
    // A stagger within the rims' stated tolerance, as a solid and as a
    // loose shell sewn first.
    for loose in [false, true] {
        let mut m = Model::new();
        let low = ring(&mut m, 2.0, 0.0, 0.0);
        let high = ring(&mut m, 2.0, 3.0, 2.5e-7);
        let band = wall(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &low, &high);
        let (a, b) = if loose {
            (ring(&mut m, 2.0, 0.0, 0.0), ring(&mut m, 2.0, 3.0, 2.5e-7))
        } else {
            (low.clone(), high.clone())
        };
        for rim in [&low, &high, &a, &b] {
            m.widen(rim, ogeom_core::Tolerance::new_in(1e-6, T).unwrap())
                .unwrap();
        }
        let faces = [
            cap(&mut m, &a, 0.0, true),
            band,
            cap(&mut m, &b, 3.0, false),
        ];
        let shape = if loose {
            m.add_shell(&faces).unwrap()
        } else {
            solid_of(&mut m, &faces)
        };
        assert_refused_unchanged(&mut m, &shape, "within a stated tolerance");
    }
    // A free circle between two held columns.
    {
        let mut m = Model::new();
        let a = ring(&mut m, 2.0, 0.0, 0.0);
        let b = ring(&mut m, 2.0, 3.0, PI / 4.0);
        let c = ring(&mut m, 2.0, 6.0, PI / 2.0);
        let mut faces = collar(&mut m, &a, 0.0, -3.0, 0.0).to_vec();
        faces.push(wall(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &a, &b));
        faces.push(wall(&mut m, carrier(2.0, 2.0, 3.0, 3.0), &b, &c));
        faces.extend(collar(&mut m, &c, 6.0, 9.0, PI / 2.0));
        let solid = solid_of(&mut m, &faces);
        assert_refused_unchanged(&mut m, &solid, "no rim cuts give every band");
    }
    // Two squares a hundredth apart, whose gap is stated and sewn, beside
    // a band the repair refuses.
    {
        let mut m = Model::new();
        let square = |m: &mut Model, x: f64| {
            let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
                .map(|(dx, y)| Point::new(x + dx, y, 10.0));
            let wire = ogeom_algo::make_polygon(m, &corners, true, T)
                .unwrap()
                .shape;
            let plane = PlaneSurface::new(Plane::new(frame(10.0, 0.0)));
            ogeom_algo::make_face(m, plane.into(), &[wire], T)
                .unwrap()
                .shape
        };
        let mut faces = vec![square(&mut m, 0.0), square(&mut m, 1.01)];
        faces.push(bare_same_winding(&mut m));
        let bag = ogeom_algo::make_compound(&mut m, &faces).unwrap().shape;
        assert_refused_unchanged(&mut m, &bag, "inconsistent rim winding");
    }
    // A rim vertex further along its circle than it or its edge states.
    {
        let mut m = Model::new();
        let low = ring(&mut m, 2.0, 0.0, 0.0);
        let high = offset_ring(&mut m, 3.0, 1e-4, 1e-5);
        let id = m.geometry_mut().add_surface(carrier(2.0, 2.0, 0.0, 3.0));
        let wires = [
            m.add_wire(&[low]).unwrap(),
            m.add_wire(&[high.reversed()]).unwrap(),
        ];
        let band = ogeom_algo::make_face_on(&mut m, id, &wires, T)
            .unwrap()
            .shape;
        assert_refused_unchanged(&mut m, &band, "rim vertex is off its arc");
    }
}

/// A repair with nothing to mend writes nothing, so it copies nothing: the
/// other bodies of a large model stay stored where they were, node for
/// node, and so does the body itself.
#[test]
fn a_repair_with_nothing_to_mend_copies_no_other_body() {
    let mut m = Model::new();
    let others: Vec<Shape> = (0..200)
        .map(|k| {
            let at = Frame::new(
                Point::new(f64::from(k) * 5.0, 0.0, 0.0),
                Direction::Z,
                Direction::X,
                T,
            )
            .unwrap();
            ogeom_algo::make_box(&mut m, at, (1.0, 2.0, 3.0), T)
                .unwrap()
                .shape
        })
        .collect();
    let body = ogeom_algo::make_cylinder(&mut m, Frame::WORLD, 2.0, 3.0, T)
        .unwrap()
        .shape;
    let stored = |m: &Model| -> Vec<*const ogeom_topo::TShape> {
        others
            .iter()
            .chain([&body])
            .flat_map(|s| explore_unique(m, s, ShapeType::Face).unwrap())
            .map(|f| std::ptr::from_ref(m.node(&f).unwrap()))
            .collect()
    };
    let before = stored(&m);
    let fixed = ogeom_heal::fix_shape(&mut m, &body, T).unwrap();
    assert!(fixed.shape.is_same(&body));
    assert!(fixed.history.is_empty());
    assert!(fixed.report.after.is_valid(), "{}", fixed.report.after);
    let after = stored(&m);
    assert!(before.iter().zip(&after).all(|(b, a)| std::ptr::eq(*b, *a)));
}

/// A cap may stand off its rim by its own tolerance, and the trims of a
/// cut's pieces on it then stand off as far: the cap's tolerance bounds
/// how short a piece the cut may leave, as it bounds what a second pass
/// collapses.
#[test]
fn a_loose_cap_bounds_the_shortest_cut_on_its_rim() {
    // The cap's tolerance and offset; the stagger as arc length.
    let (stated, off) = (1e-4, 5e-5);
    for (arc, refused) in [(5e-5, true), (4e-4, false)] {
        let mut m = Model::new();
        // Held below by a seamed drum, so only the top circle can be cut.
        let low = ring(&mut m, 2.0, 0.0, 0.0);
        let high = ring(&mut m, 2.0, 3.0, arc / 2.0);
        let mut faces = collar(&mut m, &low, 0.0, -3.0, 0.0).to_vec();
        faces.push(wall(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &low, &high));
        let top = cap(&mut m, &high, 3.0, false);
        let id = m.node(&top).unwrap().data().as_face().unwrap().surface;
        *m.geometry_mut().surface_mut(id).unwrap() =
            PlaneSurface::new(Plane::new(frame(3.0 + off, 0.0))).into();
        let Some(ogeom_topo::NodeData::Face(data)) = m.node_mut(&top).map(|n| n.data_mut()) else {
            panic!("not a face");
        };
        data.tolerance = ogeom_core::Tolerance::new_in(stated, T).unwrap();
        faces.push(top);
        let solid = solid_of(&mut m, &faces);
        if refused {
            assert_refused_unchanged(&mut m, &solid, "within a stated tolerance");
            continue;
        }
        let fixed = ogeom_heal::fix_shape(&mut m, &solid, T).unwrap();
        assert!(fixed.history.modified(&low).is_empty());
        assert_eq!(fixed.history.modified(&high).len(), 2);
        assert!(fixed.report.after.is_valid(), "{}", fixed.report.after);
        let v = ogeom_algo::volume_as_flagged(&m, &fixed.shape, Default::default(), None, T)
            .unwrap()
            .mass;
        // Two drums of radius two and height three; the cap's lift adds
        // at most its disc times the offset.
        approx::assert_abs_diff_eq!(v, 24.0 * PI, epsilon = 2.0 * 4.0 * PI * off);
        assert_stable(&mut m, &fixed.shape);
    }
}

/// On a circle a thousandth across, a cut is kept only where its chord
/// passes the reach, and a second pass then collapses nothing. A tenth of
/// a radian round, the arc runs four parts in ten thousand longer than
/// its chord: at an arc of 1.0001 times the reach the chord falls short,
/// at 1.01 times it passes.
#[test]
fn cuts_on_a_small_circle_outlast_a_second_pass() {
    let (r, stated): (f64, f64) = (0.001, 1e-4);
    for factor in [0.5, 1.0001, 1.01, 2.0] {
        let arc = factor * stated;
        let chord = 2.0 * r * (arc / r / 2.0).sin();
        let mut m = Model::new();
        let low = ring(&mut m, r, 0.0, 0.0);
        let high = ring(&mut m, r, 3.0, arc / r);
        for rim in [&low, &high] {
            let v = start_of(&m, rim);
            m.widen(&v, ogeom_core::Tolerance::new_in(stated, T).unwrap())
                .unwrap();
        }
        let faces = [
            cap(&mut m, &low, 0.0, true),
            wall(&mut m, carrier(r, r, 0.0, 3.0), &low, &high),
            cap(&mut m, &high, 3.0, false),
        ];
        let solid = solid_of(&mut m, &faces);
        if chord <= stated {
            assert!(factor < 1.0 || arc > stated, "{factor}");
            assert_refused_unchanged(&mut m, &solid, "within a stated tolerance");
            continue;
        }
        let fixed =
            ogeom_heal::fix_shape(&mut m, &solid, T).unwrap_or_else(|e| panic!("{factor}: {e}"));
        assert_eq!(fixed.report.band_seams_made, 1, "{factor}");
        assert_eq!(
            fixed.history.modified(&low).len() + fixed.history.modified(&high).len(),
            2
        );
        let again = ogeom_heal::fix_shape(&mut m, &fixed.shape, T).unwrap();
        assert_eq!(again.report.edges_collapsed, 0, "{factor}");
        assert!(again.shape.is_same(&fixed.shape), "{factor}");
        assert_closed(&mut m, &fixed, PI * r * r * 3.0);
    }
}

/// Whether a rim stands on a column is read on its own circle, the one a
/// cut moves along. A wide circle's vertex a hundred-thousandth of a radian
/// off a narrow held rim's column shares that column with the narrow rim,
/// but not with the wide circle beside it, which then takes the narrow
/// rim's column too.
#[test]
fn a_wide_circle_takes_a_narrow_rims_column_when_its_neighbour_needs_it() {
    let mut m = Model::new();
    let low = ring(&mut m, 0.005, 0.0, 0.0);
    let mid = ring(&mut m, 10.0, 2.0, PI / 2.0);
    let high = ring(&mut m, 10.0, 4.0, 1e-5);
    let mut faces = collar_of(&mut m, 0.005, &low, (0.0, -1.0), 0.0).to_vec();
    faces.push(wall(&mut m, carrier(0.005, 10.0, 0.0, 2.0), &low, &mid));
    faces.push(wall(&mut m, carrier(10.0, 10.0, 2.0, 2.0), &mid, &high));
    faces.push(cap(&mut m, &high, 4.0, false));
    let solid = solid_of(&mut m, &faces);
    let fixed = ogeom_heal::fix_shape(&mut m, &solid, T).unwrap();
    assert_eq!(fixed.report.band_seams_made, 2);
    assert!(fixed.history.modified(&low).is_empty());
    for (rim, z) in [(&mid, 2.0), (&high, 4.0)] {
        let pieces = fixed.history.modified(rim);
        assert_eq!(pieces.len(), 2);
        let on_zero = pieces.iter().any(|p| {
            let v = start_of(&m, p);
            let point = m.node(&v).unwrap().data().as_vertex().unwrap().point;
            point.distance(Point::new(10.0, 0.0, z)) <= T.confusion()
        });
        assert!(on_zero, "{z}");
    }
    // A drum of radius 0.005 one high, a frustum from it to radius 10 and
    // a drum of radius 10, both two high: pi (0.005^2 + 2/3 (100 + 0.05 +
    // 0.005^2) + 200).
    assert_closed(&mut m, &fixed, 837.862_891_612_091_7);
}

/// Three seamless bands between two seamed drums, their free circles a
/// few hundredths of the confusion distance wider than the held one below,
/// and the middle band a cone between them: which circle is cut, and
/// where, is the same whatever order the faces come in.
#[test]
fn a_flanked_stack_plans_the_same_cuts_in_every_order() {
    let wide = 2.0 + 2.5e-8;
    let mut cuts: Option<Vec<(usize, [f64; 3])>> = None;
    for order in ORDERS {
        for flip in [false, true] {
            let mut m = Model::new();
            let rims = [
                ring(&mut m, 2.0, -2.0, 0.0),
                ring(&mut m, 2.0, 0.0, 0.0),
                ring(&mut m, wide, 2.0, 0.0),
                ring(&mut m, wide, 4.0, PI / 2.0),
                ring(&mut m, wide, 6.0, PI / 2.0),
                ring(&mut m, wide, 8.0, PI / 2.0),
            ];
            let seamed = |m: &mut Model, r: f64, z: f64, low: &Shape, high: &Shape| {
                ogeom_algo::make_band_of_rings(
                    m,
                    &carrier(r, r, z, 2.0),
                    std::slice::from_ref(low),
                    &[high.reversed()],
                    T,
                )
                .unwrap()
            };
            let bands = [
                wall(&mut m, carrier(2.0, 2.0, 0.0, 2.0), &rims[1], &rims[2]),
                wall(
                    &mut m,
                    carrier(2.0 + 5e-8, wide, 2.0, 2.0),
                    &rims[2],
                    &rims[3],
                ),
                wall(&mut m, carrier(wide, wide, 4.0, 2.0), &rims[3], &rims[4]),
            ];
            let mut faces = vec![
                cap(&mut m, &rims[0], -2.0, true),
                seamed(&mut m, 2.0, -2.0, &rims[0], &rims[1]),
            ];
            faces.extend(order.map(|i| bands[i].clone()));
            faces.push(seamed(&mut m, wide, 6.0, &rims[4], &rims[5]));
            faces.push(cap(&mut m, &rims[5], 8.0, false));
            if flip {
                faces.reverse();
            }
            let solid = solid_of(&mut m, &faces);
            let fixed = ogeom_heal::fix_shape(&mut m, &solid, T)
                .unwrap_or_else(|e| panic!("{order:?} {flip}: {e}"));
            assert!(fixed.report.after.is_valid(), "{}", fixed.report.after);
            assert_eq!(fixed.report.band_seams_made, 3);
            let mut here: Vec<(usize, [f64; 3])> = rims
                .iter()
                .enumerate()
                .flat_map(|(k, rim)| fixed.history.modified(rim).iter().map(move |p| (k, p)))
                .map(|(k, p)| {
                    let v = start_of(&m, p);
                    let q = m.node(&v).unwrap().data().as_vertex().unwrap().point;
                    (k, [q.x, q.y, q.z])
                })
                .collect();
            here.sort_unstable_by(|p, q| p.partial_cmp(q).unwrap());
            match &cuts {
                // Cut points of different orders agree to confusion; any
                // two distinct columns stand far further apart.
                Some(first) => {
                    assert_eq!(here.len(), first.len(), "{order:?} {flip}");
                    for ((k, p), (l, q)) in here.iter().zip(first) {
                        assert_eq!(k, l, "{order:?} {flip}");
                        let gap = p
                            .iter()
                            .zip(q)
                            .map(|(x, y)| (x - y).abs())
                            .fold(0.0, f64::max);
                        assert!(gap <= 1e-9, "{order:?} {flip}: {p:?} against {q:?}");
                    }
                }
                None => {
                    // Only a free circle is cut, and one cut leaves two
                    // pieces.
                    assert_eq!(here.len(), 2);
                    assert!(here.iter().all(|(k, _)| [2, 3].contains(k)));
                    cuts = Some(here);
                }
            }
            // Every face lies between radius two and two plus 5e-8, from
            // height -2 to 8, so what it bounds lies between those drums.
            // Where two bands meet on different radii, the flux of p / 3
            // misses a ring at most that wide, at most |z| / 3 = 2 times
            // its area at each of the four inner rims.
            let v = ogeom_algo::volume_as_flagged(&m, &fixed.shape, Default::default(), None, T)
                .unwrap()
                .mass;
            let widest = 2.0 + 5e-8_f64;
            let slack = 4.0 * 2.0 * PI * (widest * widest - 4.0);
            assert!(40.0 * PI - slack <= v, "{v}");
            assert!(v <= 10.0 * PI * widest * widest + slack, "{v}");
            assert_stable(&mut m, &fixed.shape);
        }
    }
}

/// The trims a bare band takes before its tail is stripped go with the
/// band when its seam replaces it, so none of them is counted.
#[test]
fn a_bare_band_with_a_ruled_tail_counts_no_trims() {
    let mut m = Model::new();
    let whole = ring(&mut m, 2.0, 0.0, 0.0);
    let a = start_of(&m, &whole);
    let b = ogeom_algo::make_vertex(&mut m, at(1.0, 0.0)).shape;
    let ruling = ogeom_geom::LineCurve::segment(at(0.0, 0.0), at(1.0, 0.0), T).unwrap();
    let tail = ogeom_algo::make_edge_between(&mut m, ruling.into(), (0.0, 1.0), &a, &b, T)
        .unwrap()
        .shape;
    let high = ring(&mut m, 2.0, 3.0, PI);
    let id = m.geometry_mut().add_surface(carrier(2.0, 2.0, 0.0, 3.0));
    let wires = [
        m.add_wire(&[whole, tail.clone(), tail.reversed()]).unwrap(),
        m.add_wire(&[high.reversed()]).unwrap(),
    ];
    let band = ogeom_algo::make_face_on(&mut m, id, &wires, T)
        .unwrap()
        .shape;
    let fixed = ogeom_heal::fix_shape(&mut m, &band, T).unwrap();
    assert_eq!(fixed.report.tails_stripped, 1);
    assert_eq!(fixed.report.band_seams_made, 1);
    assert_eq!(fixed.report.edges_trimmed, 0);
    assert!(fixed.report.after.is_valid(), "{}", fixed.report.after);
    assert_stable(&mut m, &fixed.shape);
}

/// Six loose quads of a two by three by four box.
fn loose_box(m: &mut Model) -> Vec<Shape> {
    let p = |x: f64, y: f64, z: f64| Point::new(x, y, z);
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
            ogeom_algo::make_face(m, plane.into(), &[wire], T)
                .unwrap()
                .shape
        })
        .collect()
}

/// A loose drum whose cap rims are their own circles, or the loose box.
fn loose_body(m: &mut Model, drum: bool) -> (Vec<Shape>, f64) {
    if drum {
        let low = ring(m, 2.0, 0.0, 0.0);
        let high = ring(m, 2.0, 3.0, PI);
        let band = wall(m, carrier(2.0, 2.0, 0.0, 3.0), &low, &high);
        let a = ring(m, 2.0, 0.0, 0.0);
        let b = ring(m, 2.0, 3.0, PI);
        let faces = vec![cap(m, &a, 0.0, true), band, cap(m, &b, 3.0, false)];
        (faces, 12.0 * PI)
    } else {
        (loose_box(m), 24.0)
    }
}

/// A loose shell placed as a whole, face by face, or one face of it.
fn placed_shell(m: &mut Model, faces: &[Shape], at: &Location, placed: &str) -> Shape {
    match placed {
        "whole" => m.add_shell(faces).unwrap().moved(at),
        "each" => {
            let each: Vec<Shape> = faces.iter().map(|f| f.moved(at)).collect();
            m.add_shell(&each).unwrap()
        }
        _ => {
            let mut one = faces.to_vec();
            one[0] = one[0].moved(at);
            m.add_shell(&one).unwrap()
        }
    }
}

/// A loose shell placed as a whole or face by face, by a move, a turn, a
/// plane or a point mirror, heals where it stands: closed, facing out, of
/// its closed-form volume, centred where the placement puts its middle.
#[test]
fn placed_loose_shells_heal_where_they_stand() {
    use ogeom_math::{Axis, Transform};
    let placements = [
        Transform::translation(Vector::new(5.0, -2.0, 7.0)),
        Transform::rotation(
            Axis::new(
                Point::new(1.0, 0.0, 0.0),
                Direction::new(Vector::new(1.0, 1.0, 0.0), T).unwrap(),
            ),
            0.7,
        ),
        Transform::plane_mirror(Point::new(0.0, 3.0, 0.0), Direction::Y),
        Transform::point_mirror(Point::new(1.0, 1.0, 1.0)),
    ];
    for placement in placements {
        for placed in ["whole", "each"] {
            for drum in [false, true] {
                let mut m = Model::new();
                let (faces, volume) = loose_body(&mut m, drum);
                let at = Location::of(m.add_datum(placement));
                let loose = placed_shell(&mut m, &faces, &at, placed);
                let label = format!("{placement:?} {placed} {drum}");
                let fixed = ogeom_heal::fix_shape(&mut m, &loose, T)
                    .unwrap_or_else(|e| panic!("{label}: {e}"));
                assert_closed(&mut m, &fixed, volume);
                let middle = if drum {
                    Point::new(0.0, 0.0, 1.5)
                } else {
                    Point::new(1.0, 1.5, 2.0)
                };
                let measured =
                    ogeom_algo::volume_as_flagged(&m, &fixed.shape, Default::default(), None, T)
                        .unwrap();
                assert!(
                    measured.centre.distance(placement.apply(middle)) < 1e-9,
                    "{label}: centred at {:?}",
                    measured.centre
                );
            }
        }
    }
}

/// A placement that moves nothing, a datum holding the identity as a
/// reader makes for every instance or a move and its exact inverse, is no
/// placement: the loose shell under it heals as it does unplaced, closed,
/// facing out and of its closed-form volume, placed as a whole, face by
/// face, on one face, or by a move on the shell undone on each face.
#[test]
fn loose_shells_placed_where_they_stand_heal_as_unplaced() {
    use ogeom_math::Transform;
    for chain in ["identity", "there and back"] {
        for placed in ["whole", "each", "one", "split"] {
            for drum in [false, true] {
                let mut m = Model::new();
                let (faces, volume) = loose_body(&mut m, drum);
                let (there, back) = if chain == "identity" {
                    let held = Location::of(m.add_datum(Transform::IDENTITY));
                    (held.clone(), held)
                } else {
                    let step = Vector::new(1.0, -2.0, 4.0);
                    let there = Location::of(m.add_datum(Transform::translation(step)));
                    let back = Location::of(m.add_datum(Transform::translation(-step)));
                    (there, back)
                };
                let loose = if placed == "split" {
                    let each: Vec<Shape> = faces.iter().map(|f| f.moved(&back)).collect();
                    m.add_shell(&each).unwrap().moved(&there)
                } else {
                    let at = there.then(&back);
                    placed_shell(&mut m, &faces, &at, placed)
                };
                let label = format!("{chain} {placed} {drum}");
                let fixed = ogeom_heal::fix_shape(&mut m, &loose, T)
                    .unwrap_or_else(|e| panic!("{label}: {e}"));
                assert_eq!(fixed.report.sewn.map(|(_, free)| free), Some(0), "{label}");
                assert_eq!(fixed.report.band_seams_made, usize::from(drum), "{label}");
                assert_closed(&mut m, &fixed, volume);
            }
        }
    }
}

/// Two copies of one box in one place, told apart only by placements that
/// move nothing, stay two: dropping the placements would make them one
/// handle, and one body.
#[test]
fn copies_told_apart_by_placements_that_move_nothing_stay_two() {
    for both in [false, true] {
        let mut m = Model::new();
        let solid = ogeom_algo::make_box(&mut m, Frame::WORLD, (2.0, 3.0, 4.0), T)
            .unwrap()
            .shape;
        let still = |m: &mut Model| Location::of(m.add_datum(ogeom_math::Transform::IDENTITY));
        let first = if both {
            solid.moved(&still(&mut m))
        } else {
            solid.clone()
        };
        let second = solid.moved(&still(&mut m));
        let pair = m.add_compound(&[first, second]).unwrap();
        let fixed = ogeom_heal::fix_shape(&mut m, &pair, T).unwrap();
        let faces = explore(&m, &fixed.shape, Filter::OfType(ShapeType::Face)).unwrap();
        assert_eq!(faces.len(), 12, "{both}");
    }
}

/// Faces of a mirrored drum whose rims they already share, its caps facing
/// in, beside a box that sews or one that needs nothing, and beside a box
/// whose corner a rim vertex of the drum meets: the drum is baked where it
/// stands, its rims keeping the turn their curves start at, and faces out
/// of its closed-form volume beside the box's.
#[test]
fn a_placed_body_beside_another_heals_where_it_stands() {
    use ogeom_math::Transform;
    for partner in ["loose box", "made box", "touching box"] {
        for per_face in [false, true] {
            let mut m = Model::new();
            let low = ring(&mut m, 2.0, 0.0, 0.0);
            let high = ring(&mut m, 2.0, 3.0, PI);
            let band = wall(&mut m, carrier(2.0, 2.0, 0.0, 3.0), &low, &high);
            let faces = [
                cap(&mut m, &low, 0.0, false),
                band,
                cap(&mut m, &high, 3.0, true),
            ];
            // Mirrored about x = 1, the low rim's vertex lands on the
            // loose box's corner at the origin.
            let plane = if partner == "touching box" { 1.0 } else { 20.0 };
            let mirror = Transform::plane_mirror(Point::new(plane, 0.0, 0.0), Direction::X);
            let at = Location::of(m.add_datum(mirror));
            let drum: Vec<Shape> = if per_face {
                faces.iter().map(|f| f.moved(&at)).collect()
            } else {
                let placed = m.add_compound(&faces).unwrap().moved(&at);
                explore_unique(&m, &placed, ShapeType::Face).unwrap()
            };
            let mut all = drum;
            if partner == "made box" {
                let corner =
                    Frame::new(Point::new(-40.0, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap();
                let made = ogeom_algo::make_box(&mut m, corner, (2.0, 3.0, 4.0), T)
                    .unwrap()
                    .shape;
                all.extend(explore_unique(&m, &made, ShapeType::Face).unwrap());
            } else {
                all.extend(loose_box(&mut m));
            }
            let root = m.add_compound(&all).unwrap();
            let label = format!("{partner} {per_face}");
            let fixed =
                ogeom_heal::fix_shape(&mut m, &root, T).unwrap_or_else(|e| panic!("{label}: {e}"));
            assert!(
                fixed.report.after.is_valid(),
                "{label}: {}",
                fixed.report.after
            );
            let mut volumes: Vec<f64> = explore_unique(&m, &fixed.shape, ShapeType::Shell)
                .unwrap()
                .iter()
                .map(|shell| {
                    assert!(ogeom_algo::is_shell_closed(&m, shell).unwrap(), "{label}");
                    ogeom_algo::volume_as_flagged(&m, shell, Default::default(), None, T)
                        .unwrap_or_else(|e| panic!("{label}: {e}"))
                        .mass
                })
                .collect();
            volumes.sort_by(f64::total_cmp);
            assert_eq!(volumes.len(), 2, "{label}");
            approx::assert_relative_eq!(volumes[0], 24.0, max_relative = 1e-10);
            approx::assert_relative_eq!(volumes[1], 12.0 * PI, max_relative = 1e-10);
        }
    }
}
