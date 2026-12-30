use super::*;

/// A ring's turn is twice its area wherever it stands: a square 0.125 on
/// a side turns by 2 × 0.125² about its normal at the origin and 1e8 away
/// alike. The side is small against the offset, so a sum whose rounding
/// grows with the distance from the origin would swamp the area.
#[test]
fn a_small_ring_far_from_the_origin_turns_by_its_area() {
    let tol = ogeom_core::Tolerances::millimetres();
    let side = 0.125;
    for offset in [0.0, 1.0e6, 1.0e7, 1.0e8] {
        let mut model = Model::new();
        let corners = [(0.0, 0.0), (side, 0.0), (side, side), (0.0, side)]
            .map(|(x, y)| Point::new(offset + x, -offset + y, 0.0));
        let ring = make_polygon(&mut model, &corners, true, tol).unwrap().shape;
        let z = ogeom_math::Vector::new(0.0, 0.0, 1.0);
        // The corners and their differences are exact at every offset.
        approx::assert_relative_eq!(
            wire_turn(&model, &ring, z, tol).unwrap(),
            2.0 * side * side,
            max_relative = f64::EPSILON
        );
    }
}

/// Two short knot spans carry two whole sides of a 3-4-5 triangle.
/// Mirroring reverses the walk and doubling the size quadruples the area.
#[test]
fn a_placed_spline_turns_by_the_area_of_all_its_spans() {
    use ogeom_math::{Direction, KnotVector, Transform, Vector};

    let tol = Tolerances::millimetres();
    let mut model = Model::new();
    let knots = KnotVector::new(vec![0.0, 0.0, 0.01, 0.02, 1.0, 1.0], 1).unwrap();
    let points = vec![
        Point::ORIGIN,
        Point::new(3.0, 0.0, 0.0),
        Point::new(0.0, 4.0, 0.0),
        Point::ORIGIN,
    ];
    let curve = ogeom_geom::BSplineCurve::new(knots, points, tol).unwrap();
    let edge = make_edge(&mut model, Curve::BSpline(curve), (0.0, 1.0), tol)
        .unwrap()
        .shape;
    let motion = Transform::plane_mirror(Point::ORIGIN, Direction::X)
        * Transform::scaling(Point::ORIGIN, 2.0, tol).unwrap();
    let edge = edge.moved(&Location::of(model.add_datum(motion)));
    // Only rounding in the polynomial integral and placement.
    for (edge, expected) in [(edge.reversed(), 48.0), (edge, -48.0)] {
        let turn = edges_turn(&model, &[edge], Vector::Z, tol).unwrap();
        approx::assert_relative_eq!(turn, expected, max_relative = 1e-12);
    }
}

/// A plane keeps its normal and the face walks its rings about it:
/// an outline wound clockwise and a hole wound counter-clockwise are
/// both walked back.
#[test]
fn a_planar_face_walks_its_rings_about_its_plane() {
    let tol = ogeom_core::Tolerances::millimetres();
    let mut model = Model::new();
    let ring = |model: &mut Model, corners: &[(f64, f64)]| {
        let points: Vec<Point> = corners
            .iter()
            .map(|&(x, y)| Point::new(x, y, 0.0))
            .collect();
        make_polygon(model, &points, true, tol).unwrap().shape
    };
    let outline = ring(
        &mut model,
        &[(0.0, 0.0), (0.0, 4.0), (4.0, 4.0), (4.0, 0.0)],
    );
    let hole = ring(
        &mut model,
        &[(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 3.0)],
    );
    let plane = ogeom_math::Plane::new(ogeom_math::Frame::WORLD);
    let face = make_face(
        &mut model,
        ogeom_geom::PlaneSurface::new(plane).into(),
        &[outline.clone(), hole.clone()],
        tol,
    )
    .unwrap();
    let z = ogeom_math::Vector::new(0.0, 0.0, 1.0);
    let wires = model.children_of(&face.shape).unwrap();
    assert!(wire_turn(&model, &wires[0], z, tol).unwrap() > 0.0);
    assert!(wire_turn(&model, &wires[1], z, tol).unwrap() < 0.0);
    assert_eq!(
        face.history.generated(&outline),
        std::slice::from_ref(&face.shape)
    );
    assert_eq!(
        face.history.generated(&hole),
        std::slice::from_ref(&face.shape)
    );
    use ogeom_geom::Surface as _;
    let data = model.node(&face.shape).unwrap().data().as_face().unwrap();
    let normal = model
        .geometry()
        .surface(data.surface)
        .unwrap()
        .normal_at(0.0, 0.0, tol)
        .unwrap();
    assert!(normal.vector().dot(z) > 0.0);
}

/// The second hole is a scaled and translated occurrence of the first.
/// Both cuts have to follow the face when it moves.
#[test]
fn a_bare_face_trims_each_placement_of_a_hole_in_its_own_chart() {
    use ogeom_math::{Frame, Plane, Transform, Vector};

    let tol = Tolerances::millimetres();
    for (placed_first, scale) in [
        (false, 1.0),
        (true, 1.0),
        (false, 0.5),
        (true, 2.0),
        (false, -2.0),
    ] {
        let mut model = Model::new();
        let square = |model: &mut Model, x: f64, h: f64| {
            let corners =
                [(-h, -h), (-h, h), (h, h), (h, -h)].map(|(dx, y)| Point::new(x + dx, y, 0.0));
            make_polygon(model, &corners, true, tol).unwrap().shape
        };
        let outer = square(&mut model, 0.0, 4.0);
        let hole = square(&mut model, -2.0, 0.5);
        let motion = Transform::translation(Vector::new(4.0, 0.0, 0.0))
            * Transform::scaling(Point::new(-2.0, 0.0, 0.0), scale, tol).unwrap();
        let copy = model.placed(&hole, motion);
        let surface = ogeom_geom::PlaneSurface::new(Plane::new(Frame::WORLD));
        let face = make_face(&mut model, surface.into(), &[outer, hole, copy], tol)
            .unwrap()
            .shape;
        let shift = Vector::new(7.0, 3.0, 2.0);
        let moved = model.placed(&face, Transform::translation(shift));
        if placed_first {
            trimmed_where_bare(&mut model, &moved, tol).unwrap();
        } else {
            trimmed_or_fitted_where_bare(&mut model, &face, tol).unwrap();
        }
        // Subtract squares of areas 1 and scale² at x = -2 and +2.
        // Only rounding enters the planar area and first moment.
        let want = 63.0 - scale * scale;
        let dx = 2.0 * (1.0 - scale * scale) / want;
        for (profile, centre) in [(&face, Point::ORIGIN), (&moved, Point::ORIGIN + shift)] {
            let diagnosis = crate::check(&model, profile, tol).unwrap();
            assert!(diagnosis.is_valid(), "{diagnosis}");
            let area =
                crate::surface_properties(&model, profile, ogeom_mesh::Deflection::default(), tol)
                    .unwrap();
            assert!((area.mass - want).abs() < 1e-10, "{}", area.mass);
            let expected = centre + Vector::new(dx, 0.0, 0.0);
            assert!(area.centre.distance(expected) < 1e-10, "{:?}", area.centre);
        }
        // A chart that drops either hole leaves an open cap even when the
        // face integrals above are exact. Probe the bore near the far cap.
        let travel = Vector::new(1.0, 0.0, 5.0);
        let solid = crate::make_prism(&mut model, &moved, travel, tol)
            .unwrap()
            .shape;
        let mesh = ogeom_mesh::triangulate(&model, &solid, ogeom_mesh::Deflection::default(), tol)
            .unwrap();
        assert!(mesh.is_closed(), "scale {scale}");
        assert!(
            (mesh.volume() - 5.0 * want).abs() < 1e-10,
            "{}",
            mesh.volume()
        );
        let bore = Point::new(2.0, 0.0, 0.0) + shift + travel * 0.9;
        assert_eq!(
            crate::classify_in_solid_exact(&model, &solid, bore, tol).unwrap(),
            crate::Containment::Out
        );
    }
}

/// A face on a fitted surface builds with fitted trims: the closed-form
/// refusal falls back to the projected fit, which is what lets a
/// defeaturing rebuild stand a face on a spline neighbour.
#[test]
fn a_face_on_a_fitted_surface_gains_projected_pcurves() {
    let tol = ogeom_core::Tolerances::millimetres();
    let mut model = Model::new();
    // A gently wavy fitted patch, nothing analytic recognises.
    let rows: Vec<Vec<ogeom_math::Point>> = (0..5)
        .map(|j| {
            (0..5)
                .map(|i| {
                    let (x, y) = (f64::from(i) * 2.5, f64::from(j) * 2.5);
                    ogeom_math::Point::new(x, y, 0.4 * (x * 0.7).sin() * (y * 0.5).cos())
                })
                .collect()
        })
        .collect();
    let surface: ogeom_geom::SurfaceGeometry =
        ogeom_geom::fit::fit_surface_grid(&rows, 3, 1e-6, tol)
            .unwrap()
            .curve
            .into();
    // The border iso-curves, straight off the fitted chart.
    use ogeom_geom::Surface as _;
    let ((ua, ub), (va, vb)) = surface.domain();
    let iso = |fixed_u: Option<f64>, fixed_v: Option<f64>| -> Curve {
        const N: usize = 33;
        let pts: Vec<ogeom_math::Point> = (0..N)
            .map(|k| {
                let t =
                    f64::from(u32::try_from(k).unwrap()) / f64::from(u32::try_from(N - 1).unwrap());
                let (u, v) = match (fixed_u, fixed_v) {
                    (Some(u), None) => (u, va + (vb - va) * t),
                    (None, Some(v)) => (ua + (ub - ua) * t, v),
                    _ => unreachable!(),
                };
                surface.point_at(u, v, tol).unwrap()
            })
            .collect();
        Curve::BSpline(
            ogeom_geom::fit::fit_points(&pts, 3, 1e-9, tol)
                .unwrap()
                .curve,
        )
    };
    // Shared corner vertices, widened to absorb the border fits' own
    // slack, so the ring connects by node rather than by luck.
    let corners: Vec<Shape> = [(ua, va), (ub, va), (ub, vb), (ua, vb)]
        .into_iter()
        .map(|(u, v)| {
            let p = surface.point_at(u, v, tol).unwrap();
            let vertex = model.add_vertex(ogeom_topo::VertexData::new(p));
            if let Some(node) = model.node_mut(&vertex)
                && let ogeom_topo::NodeData::Vertex(data) = node.data_mut()
            {
                data.tolerance = data.tolerance.widen_to(1e-4);
            }
            vertex
        })
        .collect();
    let ring = [
        (iso(None, Some(va)), 0usize, 1usize),
        (iso(Some(ub), None), 1, 2),
        (iso(None, Some(vb)), 3, 2),
        (iso(Some(ua), None), 0, 3),
    ];
    let edges: Vec<Shape> = ring
        .into_iter()
        .enumerate()
        .map(|(k, (c, from, to))| {
            use ogeom_geom::Curve3d as _;
            let domain = c.domain();
            let edge = make_edge_between(&mut model, c, domain, &corners[from], &corners[to], tol)
                .unwrap()
                .shape;
            if k >= 2 { edge.reversed() } else { edge }
        })
        .collect();
    let built =
        make_face_with_pcurves(&mut model, surface, std::slice::from_ref(&edges), tol).unwrap();
    // Every edge carries a pcurve for the face's surface.
    let data = model
        .node(&built.shape)
        .unwrap()
        .data()
        .as_face()
        .unwrap()
        .clone();
    for edge in &edges {
        let e = model.node(edge).unwrap().data().as_edge().unwrap();
        assert!(
            e.pcurve_for(data.surface, edge.location()).is_some(),
            "a fitted trim was attached"
        );
    }
}

/// Two rings 2 mm apart on a drum of radius 3 mm whose starts differ
/// by 5e-10 rad, 1.5e-9 mm in space, well inside the confusion
/// distance: the seam runs down the start column as a straight iso,
/// in micrometres, millimetres, inches and metres alike.
#[test]
fn rings_starting_a_hair_apart_share_a_straight_seam_in_every_unit() {
    for mm_per_unit in [1e-3, 1.0, 25.4, 1e3] {
        let tol = ogeom_core::Tolerances::with_scale(mm_per_unit).unwrap();
        let u = |mm: f64| mm / mm_per_unit;
        let mut model = Model::with_tolerances(tol);
        let surface: SurfaceGeometry = ogeom_geom::CylinderSurface::new(
            ogeom_math::Cylinder::new(Frame::WORLD, u(3.0), tol).unwrap(),
            (u(-1.0), u(4.0)),
        )
        .unwrap()
        .into();
        let mut ring_at = |height: f64, phase: f64| {
            let x = ogeom_math::Direction::new(
                ogeom_math::Vector::new(phase.cos(), phase.sin(), 0.0),
                tol,
            )
            .unwrap();
            let frame = Frame::new(
                Point::new(0.0, 0.0, height),
                ogeom_math::Direction::Z,
                x,
                tol,
            )
            .unwrap();
            let curve: Curve = CircleCurve::new(Circle::new(frame, u(3.0), tol).unwrap()).into();
            let domain = curve.domain();
            let edge = make_edge(&mut model, curve, domain, tol).unwrap().shape;
            let pcurve: ogeom_geom::PlanarCurve = ogeom_geom::Line2d::over(
                ogeom_math::Axis2::new(
                    ogeom_math::Point2::new(phase, height),
                    ogeom_math::Direction2::new(ogeom_math::Vector2::new(1.0, 0.0), tol).unwrap(),
                ),
                0.0,
                core::f64::consts::TAU,
            )
            .unwrap()
            .into();
            (edge, pcurve)
        };
        let (lo, lo_pcurve) = ring_at(0.0, 0.0);
        let (hi, hi_pcurve) = ring_at(u(2.0), 5e-10);
        let band = make_band_between(
            &mut model,
            &surface,
            [(&lo, lo_pcurve), (&hi, hi_pcurve)],
            tol,
        )
        .unwrap();
        let straight = explore_unique(&model, &band, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .any(|e| {
                let Some(ogeom_topo::EdgeRepr::Curve3d { curve, .. }) =
                    model.node(&e).unwrap().data().as_edge().unwrap().curve3d()
                else {
                    return false;
                };
                matches!(model.geometry().curve(*curve), Some(Curve::Line(_)))
            });
        assert!(
            straight,
            "{mm_per_unit} mm per unit: the seam is not straight"
        );
    }
}

#[test]
fn a_band_whose_rings_start_apart_gets_a_helical_connector() {
    // Two circles at different heights whose parameter origins differ:
    // the seam has no single column to run down, so it runs the straight
    // chart segment: a helix on the cylinder, exactly.
    let mut model = Model::new();
    let radius = 2.0;
    let cylinder = ogeom_geom::CylinderSurface::new(
        ogeom_math::Cylinder::new(Frame::WORLD, radius, T).unwrap(),
        (-1.0, 4.0),
    )
    .unwrap();
    let surface: SurfaceGeometry = cylinder.into();

    let ring_at = |model: &mut Model, height: f64, phase: f64| {
        let x =
            ogeom_math::Direction::new(ogeom_math::Vector::new(phase.cos(), phase.sin(), 0.0), T)
                .unwrap();
        let frame =
            Frame::new(Point::new(0.0, 0.0, height), ogeom_math::Direction::Z, x, T).unwrap();
        let curve: Curve = CircleCurve::new(Circle::new(frame, radius, T).unwrap()).into();
        let domain = curve.domain();
        let edge = make_edge(model, curve, domain, T).unwrap().shape;
        let pcurve: ogeom_geom::PlanarCurve = ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(
                ogeom_math::Point2::new(phase, height),
                ogeom_math::Direction2::new(ogeom_math::Vector2::new(1.0, 0.0), T).unwrap(),
            ),
            0.0,
            core::f64::consts::TAU,
        )
        .unwrap()
        .into();
        (edge, pcurve)
    };
    let (lo, lo_pcurve) = ring_at(&mut model, 0.0, 0.0);
    let (hi, hi_pcurve) = ring_at(&mut model, 2.0, 0.4);

    let band = make_band_between(
        &mut model,
        &surface,
        [(&lo, lo_pcurve), (&hi, hi_pcurve)],
        T,
    )
    .unwrap();

    assert_eq!(
        explore_unique(&model, &band, ShapeType::Edge)
            .unwrap()
            .len(),
        3
    );
    // The connector's curve is a genuine helix through both starts.
    let helix = explore_unique(&model, &band, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find_map(|e| {
            let data = model.node(&e)?.data().as_edge()?;
            let ogeom_topo::EdgeRepr::Curve3d { curve, .. } = data.curve3d()? else {
                return None;
            };
            match model.geometry().curve(*curve)? {
                Curve::Helix(h) => Some(*h),
                _ => None,
            }
        })
        .expect("the connector is a helix");
    use ogeom_geom::Curve3d as _;
    let at_start = Curve::Helix(helix).point_at(0.0, T).unwrap();
    let at_end = Curve::Helix(helix).point_at(0.4, T).unwrap();
    assert!(at_start.distance(Point::new(2.0, 0.0, 0.0)) < 1e-9);
    assert!(at_end.distance(Point::new(2.0 * 0.4_f64.cos(), 2.0 * 0.4_f64.sin(), 2.0)) < 1e-9);
}

/// A boundary with more detail than the projected fit's samples, on a
/// patch no closed form speaks: each fitted trim, lifted, stands within
/// what its edge states.
#[test]
fn a_fitted_trim_states_its_gap_along_the_whole_edge() {
    let mut model = Model::new();
    let patch = ogeom_geom::BSplineSurface::new(
        ogeom_math::KnotVector::clamped_uniform(1, 2).unwrap(),
        ogeom_math::KnotVector::clamped_uniform(1, 2).unwrap(),
        &ogeom_math::ControlGrid::new(
            vec![
                Point::new(-1.0, -1.0, 0.0),
                Point::new(-1.0, 11.0, 0.0),
                Point::new(11.0, -1.0, 0.0),
                Point::new(11.0, 11.0, 0.0),
            ],
            2,
            2,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    const SPANS: usize = 300;
    let control: Vec<Point> = (0..SPANS + 3)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let x = 10.0 * i as f64 / (SPANS + 2) as f64;
            let y = if i == 0 || i == SPANS + 2 {
                0.0
            } else if i.is_multiple_of(2) {
                0.03
            } else {
                -0.03
            };
            Point::new(x, y, 0.0)
        })
        .collect();
    let wiggle: Curve = ogeom_geom::BSplineCurve::new(
        ogeom_math::KnotVector::clamped_uniform(3, control.len()).unwrap(),
        control,
        T,
    )
    .unwrap()
    .into();
    let corners = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(10.0, 0.0, 0.0),
        Point::new(10.0, 10.0, 0.0),
        Point::new(0.0, 10.0, 0.0),
    ];
    let v: Vec<Shape> = corners
        .iter()
        .map(|p| make_vertex(&mut model, *p).shape)
        .collect();
    let mut edges = vec![
        make_edge_between(&mut model, wiggle, (0.0, 1.0), &v[0], &v[1], T)
            .unwrap()
            .shape,
    ];
    for i in 1..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let line: Curve = LineCurve::segment(a, b, T).unwrap().into();
        edges.push(
            make_edge_between(
                &mut model,
                line,
                (0.0, a.distance(b)),
                &v[i],
                &v[(i + 1) % 4],
                T,
            )
            .unwrap()
            .shape,
        );
    }
    let face = make_face_with_pcurves(&mut model, SurfaceGeometry::BSpline(patch), &[edges], T)
        .unwrap()
        .shape;
    for edge in explore_unique(&model, &face, ShapeType::Edge).unwrap() {
        let stated = model
            .node(&edge)
            .unwrap()
            .data()
            .as_edge()
            .unwrap()
            .tolerance
            .get();
        let gap = crate::edge_pcurve_gap(&model, &edge, T).unwrap().unwrap();
        assert!(gap <= stated, "a trim {gap} off an edge stating {stated}");
    }
    let diagnosis = crate::check(&model, &face, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
}

/// On a sphere the chart segment between two starts lifts to a curve
/// with no closed form, and the connector is fitted through it: its
/// charts stand within what the edge states, everywhere along it.
#[test]
fn a_fitted_connector_states_its_charts_gap() {
    let mut model = Model::new();
    let radius = 5.0;
    let surface: SurfaceGeometry =
        ogeom_geom::SphereSurface::new(ogeom_math::Sphere::new(Frame::WORLD, radius, T).unwrap())
            .into();
    let ring_at = |model: &mut Model, lat: f64, phase: f64| {
        let x =
            ogeom_math::Direction::new(ogeom_math::Vector::new(phase.cos(), phase.sin(), 0.0), T)
                .unwrap();
        let frame = Frame::new(
            Point::new(0.0, 0.0, radius * lat.sin()),
            ogeom_math::Direction::Z,
            x,
            T,
        )
        .unwrap();
        let curve: Curve =
            CircleCurve::new(Circle::new(frame, radius * lat.cos(), T).unwrap()).into();
        let domain = curve.domain();
        let edge = make_edge(model, curve, domain, T).unwrap().shape;
        let pcurve: ogeom_geom::PlanarCurve = ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(
                ogeom_math::Point2::new(phase, lat),
                ogeom_math::Direction2::new(ogeom_math::Vector2::new(1.0, 0.0), T).unwrap(),
            ),
            0.0,
            core::f64::consts::TAU,
        )
        .unwrap()
        .into();
        (edge, pcurve)
    };
    let (lo, lo_pcurve) = ring_at(&mut model, -1.2, 0.0);
    let (hi, hi_pcurve) = ring_at(&mut model, 1.2, 3.0);
    let band = make_band_between(
        &mut model,
        &surface,
        [(&lo, lo_pcurve), (&hi, hi_pcurve)],
        T,
    )
    .unwrap();
    for edge in explore_unique(&model, &band, ShapeType::Edge).unwrap() {
        let stated = model
            .node(&edge)
            .unwrap()
            .data()
            .as_edge()
            .unwrap()
            .tolerance
            .get();
        let gap = crate::edge_pcurve_gap(&model, &edge, T).unwrap().unwrap();
        assert!(gap <= stated, "a chart {gap} off an edge stating {stated}");
    }
    let diagnosis = crate::check(&model, &band, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
}

#[test]
fn a_band_between_a_circle_and_a_fitted_wavy_ring_closes_with_its_seam() {
    use ogeom_geom::Curve2d as _;
    use ogeom_geom::Curve3d as _;
    use ogeom_geom::Surface as _;

    let mut model = Model::new();
    let radius = 2.0;
    let cylinder = ogeom_geom::CylinderSurface::new(
        ogeom_math::Cylinder::new(Frame::WORLD, radius, T).unwrap(),
        (-1.0, 4.0),
    )
    .unwrap();
    let surface: SurfaceGeometry = cylinder.into();

    // The lower ring: the exact circle at z = 0, its chart image the row.
    let lo_curve: Curve = CircleCurve::new(Circle::new(Frame::WORLD, radius, T).unwrap()).into();
    let lo_domain = lo_curve.domain();
    let lo = make_edge(&mut model, lo_curve, lo_domain, T).unwrap().shape;
    let lo_pcurve: ogeom_geom::PlanarCurve = ogeom_geom::Line2d::over(
        ogeom_math::Axis2::new(
            ogeom_math::Point2::new(0.0, 0.0),
            ogeom_math::Direction2::new(ogeom_math::Vector2::new(1.0, 0.0), T).unwrap(),
        ),
        lo_domain.0,
        lo_domain.1,
    )
    .unwrap()
    .into();

    // The upper ring: a wavy loop on the cylinder, fitted jointly with
    // its own chart image so curve and pcurve stay same-parameter.
    let tau = core::f64::consts::TAU;
    let samples = 96;
    let mut points = Vec::with_capacity(samples + 1);
    let mut chart = Vec::with_capacity(samples + 1);
    for i in 0..=samples {
        #[allow(clippy::cast_precision_loss)]
        let u = tau * (i as f64) / (samples as f64);
        let v = (3.0 * u).sin().mul_add(0.2, 1.5);
        points.push(Point::new(radius * u.cos(), radius * u.sin(), v));
        chart.push(ogeom_math::Point2::new(u, v));
    }
    let (fitted, hi_chart, _) =
        ogeom_geom::fit::fit_points_joint_closed(&points, &chart, &chart, 3, 1e-4, T).unwrap();
    assert!(fitted.met, "the wavy ring fit should meet its tolerance");
    let hi_curve: Curve = fitted.curve.into();
    let hi_domain = hi_curve.domain();
    let hi = make_edge(&mut model, hi_curve.clone(), hi_domain, T)
        .unwrap()
        .shape;

    let band = make_band_between(
        &mut model,
        &surface,
        [(&lo, lo_pcurve), (&hi, hi_chart.into())],
        T,
    )
    .unwrap();

    // Four traversals, three distinct edges: two rings and the seam,
    // used once per side.
    let occurrences =
        ogeom_topo::explore(&model, &band, ogeom_topo::Filter::OfType(ShapeType::Edge)).unwrap();
    assert_eq!(occurrences.len(), 4);
    assert_eq!(
        explore_unique(&model, &band, ShapeType::Edge)
            .unwrap()
            .len(),
        3
    );

    // The wavy ring's chart image lands on the curve itself: the fit is
    // same-parameter, and the surface evaluates the image back onto it.
    let hi_pcurve = {
        let data = model.node(&hi).unwrap().data().as_edge().unwrap();
        let repr = data
            .representations
            .iter()
            .find_map(|r| match r {
                ogeom_topo::EdgeRepr::PCurve { curve, .. } => Some(*curve),
                _ => None,
            })
            .expect("the ring carries its pcurve");
        model.geometry().pcurve(repr).unwrap().clone()
    };
    for i in 0..8 {
        #[allow(clippy::cast_precision_loss)]
        let t = hi_domain.0 + (hi_domain.1 - hi_domain.0) * (i as f64) / 8.0;
        let uv = hi_pcurve.point_at(t, T).unwrap();
        let through_chart = surface.point_at(uv.x, uv.y, T).unwrap();
        let direct = hi_curve.point_at(t, T).unwrap();
        assert!(
            through_chart.distance(direct) < 1e-4,
            "same-parameter drift at t = {t}"
        );
    }
}

use ogeom_geom::{CircleCurve, LineCurve, PlaneSurface};
use ogeom_math::{Circle, Frame, Plane};
use ogeom_topo::explore_unique;

const T: Tolerances = Tolerances::millimetres();

fn segment(a: Point, b: Point) -> Curve {
    LineCurve::segment(a, b, T).unwrap().into()
}

/// Four edges forming a closed square in the xy plane.
fn square_edges(model: &mut Model) -> Vec<Shape> {
    let corners = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(1.0, 0.0, 0.0),
        Point::new(1.0, 1.0, 0.0),
        Point::new(0.0, 1.0, 0.0),
    ];
    let mut vertices: Vec<Shape> = corners
        .iter()
        .map(|p| model.add_vertex(VertexData::new(*p)))
        .collect();
    vertices.push(vertices[0].clone());

    (0..4)
        .map(|i| {
            let curve = segment(corners[i], corners[(i + 1) % 4]);
            let length = corners[i].distance(corners[(i + 1) % 4]);
            make_edge_between(
                model,
                curve,
                (0.0, length),
                &vertices[i],
                &vertices[i + 1],
                T,
            )
            .unwrap()
            .shape
        })
        .collect()
}

/// A face on a patch whose chart spans a fortieth of a unit, its
/// pcurves meeting at one corner 6e-8 apart in the chart and less than
/// the confusion distance apart in space: the miss is fitting slop, as
/// a miss of a millionth of the chart's span is. It is too short in the
/// chart to be an edge of its own, so no pole is laid there, and the
/// wire comes back as it was.
#[test]
fn a_small_chart_miss_whose_ends_meet_in_space_lays_no_pole() {
    use ogeom_geom::{BSplineSurface, Line2d, SurfaceGeometry};
    use ogeom_math::{ControlGrid, KnotVector, Point2};
    let side = 0.025;
    let mut model = Model::new();
    // The patch p(u, v) = (u, v, 0) over [0, side] each way.
    let knots = || KnotVector::new(vec![0.0, 0.0, side, side], 1).unwrap();
    let grid = ControlGrid::new(
        vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(0.0, side, 0.0),
            Point::new(side, 0.0, 0.0),
            Point::new(side, side, 0.0),
        ],
        2,
        2,
    )
    .unwrap();
    let surface: SurfaceGeometry = BSplineSurface::new(knots(), knots(), &grid, T)
        .unwrap()
        .into();
    let surface_id = model.geometry_mut().add_surface(surface);
    let corners = [(0.0, 0.0), (side, 0.0), (side, side), (0.0, side)];
    let vertices: Vec<Shape> = corners
        .iter()
        .map(|&(x, y)| model.add_vertex(VertexData::new(Point::new(x, y, 0.0))))
        .collect();
    let miss = 6e-8;
    let edges: Vec<Shape> = (0..4)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            let (pa, pb) = (Point::new(a.0, a.1, 0.0), Point::new(b.0, b.1, 0.0));
            let edge = make_edge_between(
                &mut model,
                segment(pa, pb),
                (0.0, side),
                &vertices[i],
                &vertices[(i + 1) % 4],
                T,
            )
            .unwrap()
            .shape;
            // The second edge's pcurve starts a hair up the chart from
            // where the first one's ends.
            let start = if i == 1 {
                Point2::new(a.0, a.1 + miss)
            } else {
                Point2::new(a.0, a.1)
            };
            let end = Point2::new(b.0, b.1);
            attach_pcurve(
                &mut model,
                &edge,
                Line2d::segment(start, end, T).unwrap().into(),
                surface_id,
                Location::identity(),
                (0.0, start.distance(end)),
            )
            .unwrap();
            edge
        })
        .collect();
    let closed = closed_at_poles(&mut model, surface_id, &edges, T).unwrap();
    assert_eq!(closed.len(), 4, "no pole edge is laid in the miss");
    for (got, given) in closed.iter().zip(&edges) {
        assert!(got.is_same(given));
    }
}

#[test]
fn an_edge_takes_its_vertices_from_its_own_geometry() {
    // Deriving them means the topology and the geometry cannot disagree
    // about where the edge starts and stops.
    let mut model = Model::new();
    let built = make_edge(
        &mut model,
        segment(Point::ORIGIN, Point::new(3.0, 4.0, 0.0)),
        (0.0, 5.0),
        T,
    )
    .unwrap();

    let (start, end) = edge_vertices(&model, &built.shape).unwrap().unwrap();
    let point_of = |v: &Shape| model.node(v).unwrap().data().as_vertex().unwrap().point;
    assert!(point_of(&start).is_equal(Point::ORIGIN, T));
    assert!(point_of(&end).is_equal(Point::new(3.0, 4.0, 0.0), T));
    assert_eq!(built.history.generated(&built.shape).len(), 2);
}

#[test]
fn a_closed_edge_names_one_vertex_twice() {
    // Two coincident vertices would leave the wire looking open at the join,
    // and the gap only surfaces when something tries to walk the boundary.
    let mut model = Model::new();
    let circle: Curve = CircleCurve::new(Circle::new(Frame::WORLD, 2.0, T).unwrap()).into();
    let built = make_edge(&mut model, circle, (0.0, core::f64::consts::TAU), T).unwrap();

    let (start, end) = edge_vertices(&model, &built.shape).unwrap().unwrap();
    assert!(start.is_same(&end), "a closed edge starts where it ends");
    assert_eq!(
        explore_unique(&model, &built.shape, ShapeType::Vertex)
            .unwrap()
            .len(),
        1
    );
}

#[test]
fn an_edge_whose_curve_does_not_reach_its_vertices_is_refused() {
    // The gap would show up much later, in whatever first walks the
    // boundary, with nothing left to say where it came from.
    let mut model = Model::new();
    let a = model.add_vertex(VertexData::new(Point::ORIGIN));
    let b = model.add_vertex(VertexData::new(Point::new(10.0, 0.0, 0.0)));
    let curve = segment(Point::ORIGIN, Point::new(5.0, 0.0, 0.0));

    assert!(
        make_edge_between(&mut model, curve.clone(), (0.0, 5.0), &a, &b, T).is_err(),
        "the curve stops half way"
    );
    let c = model.add_vertex(VertexData::new(Point::new(5.0, 0.0, 0.0)));
    assert!(make_edge_between(&mut model, curve, (0.0, 5.0), &a, &c, T).is_ok());
}

#[test]
fn a_vertex_with_a_loose_tolerance_admits_a_curve_that_stops_short() {
    // The reach is the vertex's own tolerance, not a fixed epsilon: a
    // vertex that has been widened by an earlier repair genuinely does
    // occupy that much space.
    let mut model = Model::new();
    let a = model.add_vertex(VertexData::new(Point::ORIGIN));
    let b =
        model.add_vertex(VertexData::with_tolerance(Point::new(5.001, 0.0, 0.0), 1e-2).unwrap());
    let curve = segment(Point::ORIGIN, Point::new(5.0, 0.0, 0.0));
    assert!(make_edge_between(&mut model, curve, (0.0, 5.0), &a, &b, T).is_ok());
}

#[test]
fn edge_vertices_follow_the_direction_of_travel() {
    let mut model = Model::new();
    let built = make_edge(
        &mut model,
        segment(Point::ORIGIN, Point::new(1.0, 0.0, 0.0)),
        (0.0, 1.0),
        T,
    )
    .unwrap();

    let (forward_start, forward_end) = edge_vertices(&model, &built.shape).unwrap().unwrap();
    let (back_start, back_end) = edge_vertices(&model, &built.shape.reversed())
        .unwrap()
        .unwrap();

    assert!(back_start.is_same(&forward_end));
    assert!(back_end.is_same(&forward_start));
}

#[test]
fn a_wire_whose_edges_do_not_meet_is_refused() {
    // Model::add_wire cannot catch this: it has no geometry. This is the
    // check that keeps a face from being built on a boundary with a gap.
    let mut model = Model::new();
    let joined = make_edge(
        &mut model,
        segment(Point::ORIGIN, Point::new(1.0, 0.0, 0.0)),
        (0.0, 1.0),
        T,
    )
    .unwrap()
    .shape;
    let apart = make_edge(
        &mut model,
        segment(Point::new(5.0, 0.0, 0.0), Point::new(6.0, 0.0, 0.0)),
        (0.0, 1.0),
        T,
    )
    .unwrap()
    .shape;

    let err = make_wire(&mut model, &[joined.clone(), apart], T).unwrap_err();
    assert!(err.to_string().contains("gap"), "unexpected message: {err}");
    assert!(make_wire(&mut model, &[joined], T).is_ok());
}

#[test]
fn a_wire_of_edges_that_meet_is_accepted_and_reported_closed() {
    let mut model = Model::new();
    let edges = square_edges(&mut model);
    let wire = make_wire(&mut model, &edges, T).unwrap();
    assert!(is_wire_closed(&model, &wire.shape, T).unwrap());

    // The edges are generated into the wire, not consumed by it: an edge
    // between two faces belongs to both wires.
    for edge in &edges {
        assert!(!wire.history.is_deleted(edge));
        assert_eq!(wire.history.generated(edge).len(), 1);
    }
}

#[test]
fn an_open_wire_is_reported_open() {
    let mut model = Model::new();
    let edges = square_edges(&mut model);
    let open = make_wire(&mut model, &edges[..3], T).unwrap();
    assert!(!is_wire_closed(&model, &open.shape, T).unwrap());
}

#[test]
fn a_face_refuses_an_open_boundary() {
    let mut model = Model::new();
    let edges = square_edges(&mut model);
    let open = make_wire(&mut model, &edges[..3], T).unwrap().shape;
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();

    let err = make_face(&mut model, plane.clone(), &[open], T).unwrap_err();
    assert!(
        err.to_string().contains("open"),
        "unexpected message: {err}"
    );

    let closed = make_wire(&mut model, &edges, T).unwrap().shape;
    assert!(make_face(&mut model, plane, &[closed], T).is_ok());
}

#[test]
fn a_natural_face_needs_no_wires_at_all() {
    let mut model = Model::new();
    let built = make_natural_face(
        &mut model,
        PlaneSurface::new(Plane::new(Frame::WORLD)).into(),
    )
    .unwrap();
    let node = model.node(&built.shape).unwrap();
    assert!(node.data().as_face().unwrap().natural_restriction);
    assert!(built.history.is_empty());
}

#[test]
fn a_shell_of_one_face_is_not_closed() {
    // A single face has free edges all round, so it bounds nothing.
    let mut model = Model::new();
    let edges = square_edges(&mut model);
    let wire = make_wire(&mut model, &edges, T).unwrap().shape;
    let face = make_face(
        &mut model,
        PlaneSurface::new(Plane::new(Frame::WORLD)).into(),
        &[wire],
        T,
    )
    .unwrap()
    .shape;
    let shell = make_shell(&mut model, &[face]).unwrap();
    assert!(!is_shell_closed(&model, &shell.shape).unwrap());
}

#[test]
fn two_faces_sharing_every_edge_form_a_closed_shell() {
    // The degenerate closed shell: the same square from both sides. Every
    // edge is used exactly twice, which is what closure means.
    let mut model = Model::new();
    let edges = square_edges(&mut model);
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();

    let front_wire = make_wire(&mut model, &edges, T).unwrap().shape;
    let reversed: Vec<Shape> = edges.iter().rev().map(Shape::reversed).collect();
    let back_wire = make_wire(&mut model, &reversed, T).unwrap().shape;

    let front = make_face(&mut model, plane.clone(), &[front_wire], T)
        .unwrap()
        .shape;
    let back = make_face(&mut model, plane, &[back_wire], T).unwrap().shape;
    let shell = make_shell(&mut model, &[front, back]).unwrap().shape;

    assert!(is_shell_closed(&model, &shell).unwrap());
    assert_eq!(
        explore_unique(&model, &shell, ShapeType::Edge)
            .unwrap()
            .len(),
        4
    );
    assert!(make_solid(&mut model, &[shell]).is_ok());
}

#[test]
fn a_pcurve_can_be_attached_after_the_edge_exists() {
    // An edge learns about a face's parameter space when it joins that
    // face, not when it is created; it may join several.
    let mut model = Model::new();
    let edge = make_edge(
        &mut model,
        segment(Point::ORIGIN, Point::new(1.0, 0.0, 0.0)),
        (0.0, 1.0),
        T,
    )
    .unwrap()
    .shape;

    let surface = model
        .geometry_mut()
        .add_surface(PlaneSurface::new(Plane::new(Frame::WORLD)).into());
    let pcurve = ogeom_geom::Line2d::segment(
        ogeom_math::Point2::ORIGIN,
        ogeom_math::Point2::new(1.0, 0.0),
        T,
    )
    .unwrap()
    .into();
    attach_pcurve(
        &mut model,
        &edge,
        pcurve,
        surface,
        Location::identity(),
        (0.0, 1.0),
    )
    .unwrap();

    let data = model.node(&edge).unwrap().data().as_edge().unwrap();
    assert_eq!(data.representations.len(), 2, "the curve and now a pcurve");
    assert!(data.pcurve_on(surface).is_some());
    assert!(
        !data.same_parameter(),
        "the new representation has not been shown to agree with the curve"
    );
}

#[test]
fn degenerate_edge_ranges_are_refused() {
    let mut model = Model::new();
    let curve = segment(Point::ORIGIN, Point::new(1.0, 0.0, 0.0));
    assert!(make_edge(&mut model, curve.clone(), (1.0, 0.0), T).is_err());
    assert!(make_edge(&mut model, curve.clone(), (0.5, 0.5), T).is_err());
    assert!(make_edge(&mut model, curve.clone(), (0.0, f64::NAN), T).is_err());
    assert!(make_edge(&mut model, curve, (0.0, 1.0), T).is_ok());
}

#[test]
fn builders_reject_children_of_the_wrong_type() {
    let mut model = Model::new();
    let vertex = model.add_vertex(VertexData::new(Point::ORIGIN));
    assert!(make_wire(&mut model, std::slice::from_ref(&vertex), T).is_err());
    assert!(make_shell(&mut model, std::slice::from_ref(&vertex)).is_err());
    assert!(make_solid(&mut model, &[vertex]).is_err());
    assert!(make_wire(&mut model, &[], T).is_err());
}

#[test]
fn an_edges_vertices_record_where_they_came_from() {
    // Provenance is what a rebuild matches against; a vertex that does not
    // say which edge produced it cannot be found again.
    let mut model = Model::new();
    model.begin_operation();
    let built = make_edge(
        &mut model,
        segment(Point::ORIGIN, Point::new(1.0, 0.0, 0.0)),
        (0.0, 1.0),
        T,
    )
    .unwrap();

    let (start, end) = edge_vertices(&model, &built.shape).unwrap().unwrap();
    for (vertex, role) in [(start, roles::EDGE_START), (end, roles::EDGE_END)] {
        let provenance = model.provenance_of(&vertex).unwrap();
        assert!(
            matches!(provenance, ogeom_core::Provenance::Derived { role: r, .. } if *r == role),
            "expected a derived vertex with role {role:?}, got {provenance:?}"
        );
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod polygon_tests {
    use super::*;
    use ogeom_geom::{CircleCurve, PlaneSurface};
    use ogeom_math::{Circle, Frame, Plane};
    use ogeom_topo::explore_unique;

    const T: Tolerances = Tolerances::millimetres();

    fn square() -> Vec<Point> {
        vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(2.0, 0.0, 0.0),
            Point::new(2.0, 2.0, 0.0),
            Point::new(0.0, 2.0, 0.0),
        ]
    }

    #[test]
    fn a_closed_polygon_names_its_first_vertex_again_rather_than_a_second_one() {
        // Two coincident vertices would leave the wire looking open at the
        // join, and the gap only surfaces when something walks the boundary.
        let mut model = Model::new();
        let built = make_polygon(&mut model, &square(), true, T).unwrap();

        assert_eq!(
            explore_unique(&model, &built.shape, ShapeType::Edge)
                .unwrap()
                .len(),
            4
        );
        assert_eq!(
            explore_unique(&model, &built.shape, ShapeType::Vertex)
                .unwrap()
                .len(),
            4,
            "four corners, not five"
        );
        assert!(is_wire_closed(&model, &built.shape, T).unwrap());
    }

    #[test]
    fn an_open_polygon_is_one_edge_short_and_says_it_is_open() {
        let mut model = Model::new();
        let built = make_polygon(&mut model, &square(), false, T).unwrap();
        assert_eq!(
            explore_unique(&model, &built.shape, ShapeType::Edge)
                .unwrap()
                .len(),
            3
        );
        assert!(!is_wire_closed(&model, &built.shape, T).unwrap());
    }

    #[test]
    fn a_polygon_that_describes_nothing_is_refused() {
        let mut model = Model::new();
        assert!(make_polygon(&mut model, &[], false, T).is_err());
        assert!(make_polygon(&mut model, &square()[..1], false, T).is_err());
        assert!(
            make_polygon(&mut model, &square()[..2], true, T).is_err(),
            "two points do not enclose anything"
        );

        // A repeated point is a zero-length edge, which is not an edge.
        let mut doubled = square();
        doubled.insert(2, doubled[1]);
        assert!(make_polygon(&mut model, &doubled, true, T).is_err());

        // Repeating the first point at the end is refused either way. Closed,
        // it would add a zero-length segment; open, it would leave the wire
        // with two vertices in one place, which every later boundary walk
        // reads as a gap that happens to be zero wide.
        let mut wrapped = square();
        wrapped.push(wrapped[0]);
        for closed in [true, false] {
            let err = make_polygon(&mut model, &wrapped, closed, T).unwrap_err();
            assert!(
                err.to_string().contains("first and last points coincide"),
                "unexpected message: {err}"
            );
        }
    }

    #[test]
    fn a_planar_shape_reports_the_plane_it_lies_in() {
        let mut model = Model::new();
        let wire = make_polygon(&mut model, &square(), true, T).unwrap().shape;
        let plane = find_plane(&model, &wire, T)
            .unwrap()
            .expect("a flat square");
        assert!(
            plane.normal().is_parallel(ogeom_math::Direction::Z, T),
            "got {:?}",
            plane.normal()
        );
        for p in square() {
            assert!(plane.distance_to(p) < 1e-9);
        }
    }

    #[test]
    fn a_shape_that_is_not_planar_says_so_rather_than_fitting_one_anyway() {
        // Every set of three or more points has a best-fit plane, including a
        // set nowhere near one. Returning it would be a confident wrong answer.
        let mut model = Model::new();
        let mut skew = square();
        skew[2] = Point::new(2.0, 2.0, 1.0);
        let wire = make_polygon(&mut model, &skew, true, T).unwrap().shape;
        assert!(find_plane(&model, &wire, T).unwrap().is_none());
    }

    #[test]
    fn a_curved_edge_is_sampled_along_its_length_not_only_at_its_ends() {
        // An arc's endpoints lie in a great many planes the arc itself does
        // not. Checking only the vertices would call this shape planar.
        let mut model = Model::new();
        let circle = Circle::new(
            Frame::new(
                Point::ORIGIN,
                ogeom_math::Direction::Z,
                ogeom_math::Direction::X,
                T,
            )
            .unwrap(),
            2.0,
            T,
        )
        .unwrap();
        let arc = make_edge(
            &mut model,
            CircleCurve::new(circle).into(),
            (0.0, std::f64::consts::PI),
            T,
        )
        .unwrap()
        .shape;
        // In its own plane, it is planar.
        assert!(find_plane(&model, &arc, T).unwrap().is_some());

        // The two endpoints alone would admit the plane through them and the
        // z axis; the arc does not lie in it, and sampling catches that.
        let plane = find_plane(&model, &arc, T).unwrap().unwrap();
        assert!(plane.normal().is_parallel(ogeom_math::Direction::Z, T));
    }

    /// A short run leaves the plane and comes back before the long
    /// final side. A trim starting after the excursion is planar.
    #[test]
    fn a_spline_is_planar_only_over_the_spans_its_edge_uses() {
        let mut model = Model::new();
        let knots =
            ogeom_math::KnotVector::new(vec![0.0, 0.0, 0.01, 0.02, 0.03, 1.0, 1.0], 1).unwrap();
        let poles = vec![
            Point::ORIGIN,
            Point::new(3.0, 1.0, 0.0),
            Point::new(3.0, 0.0, 4.0),
            Point::new(0.0, 0.0, 4.0),
            Point::ORIGIN,
        ];
        let curve = Curve::BSpline(ogeom_geom::BSplineCurve::new(knots, poles, T).unwrap());
        let whole = make_edge(&mut model, curve.clone(), (0.0, 1.0), T)
            .unwrap()
            .shape;
        assert!(find_plane(&model, &whole, T).unwrap().is_none());
        let flat = make_edge(&mut model, curve, (0.02, 1.0), T).unwrap().shape;
        let plane = find_plane(&model, &flat, T).unwrap().unwrap();
        assert!(plane.normal().is_parallel(ogeom_math::Direction::Y, T));
    }

    #[test]
    fn a_face_is_planar_when_its_surface_is() {
        let mut model = Model::new();
        let wire = make_polygon(&mut model, &square(), true, T).unwrap().shape;
        let face = make_face(
            &mut model,
            PlaneSurface::new(Plane::new(Frame::WORLD)).into(),
            std::slice::from_ref(&wire),
            T,
        )
        .unwrap()
        .shape;
        assert!(find_plane(&model, &face, T).unwrap().is_some());

        let solid = crate::make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T)
            .unwrap()
            .shape;
        assert!(
            find_plane(&model, &solid, T).unwrap().is_none(),
            "a box is not planar"
        );
    }
}
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod compsolid_tests {
    use super::*;
    use ogeom_geom::PlaneSurface;
    use ogeom_math::{Frame, Plane, Point};

    const T: Tolerances = Tolerances::millimetres();

    /// Two unit cubes glued along one shared face node at `x = 1`.
    fn glued_cubes(model: &mut Model) -> (Shape, Shape) {
        let a = crate::make_box(model, Frame::WORLD, (1.0, 1.0, 1.0), T)
            .unwrap()
            .shape;
        // The face of `a` at x = 1: the one whose every vertex has x = 1.
        let shared = ogeom_topo::explore(model, &a, ogeom_topo::Filter::OfType(ShapeType::Face))
            .unwrap()
            .into_iter()
            .find(|f| {
                ogeom_topo::explore(model, f, ogeom_topo::Filter::OfType(ShapeType::Vertex))
                    .unwrap()
                    .iter()
                    .all(|v| {
                        let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                        let world = v.transform(model.datums()).unwrap().apply(p);
                        (world.x - 1.0).abs() < 1e-9
                    })
            })
            .expect("the box has a face at x = 1");

        // The second cube: the shared face seen from the other side, plus
        // five new faces over the shared boundary vertices.
        let corner = |x: f64, y: f64, z: f64| Point::new(x, y, z);
        let quad = |model: &mut Model, points: [Point; 4]| -> Shape {
            let wire = crate::make_polygon(model, &points, true, T).unwrap().shape;
            let plane = crate::find_plane(model, &wire, T).unwrap().unwrap();
            make_face(
                model,
                PlaneSurface::over(Plane::new(plane.frame()), (-4.0, 4.0), (-4.0, 4.0))
                    .unwrap()
                    .into(),
                std::slice::from_ref(&wire),
                T,
            )
            .unwrap()
            .shape
        };
        let faces = [
            quad(
                model,
                [
                    corner(2.0, 0.0, 0.0),
                    corner(2.0, 1.0, 0.0),
                    corner(2.0, 1.0, 1.0),
                    corner(2.0, 0.0, 1.0),
                ],
            ),
            quad(
                model,
                [
                    corner(1.0, 0.0, 0.0),
                    corner(2.0, 0.0, 0.0),
                    corner(2.0, 0.0, 1.0),
                    corner(1.0, 0.0, 1.0),
                ],
            ),
            quad(
                model,
                [
                    corner(1.0, 1.0, 0.0),
                    corner(1.0, 1.0, 1.0),
                    corner(2.0, 1.0, 1.0),
                    corner(2.0, 1.0, 0.0),
                ],
            ),
            quad(
                model,
                [
                    corner(1.0, 0.0, 0.0),
                    corner(1.0, 1.0, 0.0),
                    corner(2.0, 1.0, 0.0),
                    corner(2.0, 0.0, 0.0),
                ],
            ),
            quad(
                model,
                [
                    corner(1.0, 0.0, 1.0),
                    corner(2.0, 0.0, 1.0),
                    corner(2.0, 1.0, 1.0),
                    corner(1.0, 1.0, 1.0),
                ],
            ),
        ];
        let mut shell_faces = vec![shared.reversed()];
        shell_faces.extend(faces);
        let shell = make_shell(model, &shell_faces).unwrap().shape;
        let b = make_solid(model, std::slice::from_ref(&shell))
            .unwrap()
            .shape;
        (a, b)
    }

    #[test]
    fn glued_solids_build_a_compsolid_and_loose_ones_are_refused() {
        let mut model = Model::new();
        let (a, b) = glued_cubes(&mut model);
        let built = make_compsolid(&mut model, &[a.clone(), b.clone()]).unwrap();
        assert_eq!(model.kind_of(&built.shape).unwrap(), ShapeType::CompSolid);
        assert_eq!(
            built.history.generated(&a),
            std::slice::from_ref(&built.shape)
        );

        // Two boxes merely sitting apart share nothing and are refused.
        let mut model = Model::new();
        let a = crate::make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T)
            .unwrap()
            .shape;
        let far = Frame::new(
            Point::new(5.0, 0.0, 0.0),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let b = crate::make_box(&mut model, far, (1.0, 1.0, 1.0), T)
            .unwrap()
            .shape;
        assert!(make_compsolid(&mut model, &[a.clone(), b]).is_err());
        assert!(make_compsolid(&mut model, std::slice::from_ref(&a)).is_err());
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod band_tests {
    use super::*;
    use approx::assert_relative_eq;
    use ogeom_core::Tolerances;
    use ogeom_geom::CircleCurve;
    use ogeom_math::{Circle, Cone, Frame, Sphere};

    const T: Tolerances = Tolerances::millimetres();
    const TAU: f64 = core::f64::consts::TAU;

    fn mesh_area(model: &Model, face: &Shape) -> f64 {
        let fine = ogeom_mesh::Deflection {
            chord: 1e-3,
            ..ogeom_mesh::Deflection::default()
        };
        let mesh = ogeom_mesh::triangulate(model, face, fine, T).unwrap();
        mesh.triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
                (b - a).cross(c - a).magnitude() / 2.0
            })
            .sum()
    }

    /// A full circle edge at `frame`'s origin, radius `r`, single vertex.
    fn ring(model: &mut Model, frame: Frame, r: f64) -> Shape {
        let circle = Circle::new(frame, r, T).unwrap();
        let vertex = make_vertex(model, frame.origin() + frame.x() * r).shape;
        make_edge_between(
            model,
            CircleCurve::new(circle).into(),
            (0.0, TAU),
            &vertex,
            &vertex,
            T,
        )
        .unwrap()
        .shape
    }

    /// The area a face's stored rings enclose in its surface's chart,
    /// walked as stored: positive where they keep the face on their left.
    fn chart_area(model: &Model, face: &Shape) -> f64 {
        use ogeom_geom::Curve2d as _;
        let surface = model.node(face).unwrap().data().as_face().unwrap().surface;
        let mut points = Vec::new();
        for wire in model
            .ordered_children_of(&face.oriented(ogeom_topo::Orientation::Forward))
            .unwrap()
        {
            for edge in model.ordered_children_of(&wire).unwrap() {
                let data = model.node(&edge).unwrap().data().as_edge().unwrap();
                let forward = edge.orientation() == ogeom_topo::Orientation::Forward;
                let (curve, range) = match data.pcurve_for(surface, edge.location()).unwrap() {
                    EdgeRepr::PCurve { curve, range, .. } => (*curve, *range),
                    EdgeRepr::Seam {
                        forward: f,
                        reversed: r,
                        range,
                        ..
                    } => (if forward { *f } else { *r }, *range),
                    _ => unreachable!("a pcurve was asked for"),
                };
                let pcurve = model.geometry().pcurve(curve).unwrap();
                for k in 0..32 {
                    let f = f64::from(k) / 32.0;
                    let t = if forward {
                        range.0 + (range.1 - range.0) * f
                    } else {
                        range.1 + (range.0 - range.1) * f
                    };
                    points.push(pcurve.point_at(t, T).unwrap());
                }
            }
        }
        (0..points.len())
            .map(|i| {
                let (a, b) = (points[i], points[(i + 1) % points.len()]);
                a.x * b.y - b.x * a.y
            })
            .sum::<f64>()
            / 2.0
    }

    /// A drum's wall walked round its bottom rim, up its seam, back round
    /// its top rim and down the seam: the seam's two walks stand on the
    /// chart's two columns, a turn apart, and the edge carries both.
    #[test]
    fn a_wall_walked_up_and_down_its_seam_carries_both_columns() {
        use ogeom_geom::Curve2d as _;
        let mut model = Model::new();
        let cylinder = ogeom_math::Cylinder::new(Frame::WORLD, 2.0, T).unwrap();
        let surface: SurfaceGeometry = ogeom_geom::CylinderSurface::new(cylinder, (-1.0, 3.0))
            .unwrap()
            .into();
        let low = ring(&mut model, Frame::WORLD, 2.0);
        let high = ring(
            &mut model,
            Frame::WORLD.with_origin(Point::new(0.0, 0.0, 2.0)),
            2.0,
        );
        let (from, _) = edge_vertices(&model, &low).unwrap().unwrap();
        let (to, _) = edge_vertices(&model, &high).unwrap().unwrap();
        let line =
            ogeom_geom::LineCurve::segment(Point::new(2.0, 0.0, 0.0), Point::new(2.0, 0.0, 2.0), T)
                .unwrap();
        let seam = make_edge_between(&mut model, line.into(), (0.0, 2.0), &from, &to, T)
            .unwrap()
            .shape;
        let face = make_face_with_pcurves(
            &mut model,
            surface,
            &[vec![low, seam.clone(), high.reversed(), seam.reversed()]],
            T,
        )
        .unwrap()
        .shape;
        let surface = model.node(&face).unwrap().data().as_face().unwrap().surface;
        let data = model.node(&seam).unwrap().data().as_edge().unwrap();
        let Some(EdgeRepr::Seam {
            forward, reversed, ..
        }) = data.pcurve_on(surface)
        else {
            panic!("the seam holds one column: {:?}", data.pcurve_on(surface));
        };
        let column = |id| {
            model
                .geometry()
                .pcurve(id)
                .unwrap()
                .point_at(1.0, T)
                .unwrap()
        };
        let (up, down) = (column(*forward), column(*reversed));
        assert_relative_eq!(up.x - down.x, TAU, epsilon = 1e-9);
        assert_relative_eq!(up.y, down.y, epsilon = 1e-9);
    }

    /// A band keeps its face on the left of its ring in the surface's
    /// chart, whichever ring comes first and whichever way each circle
    /// turns: a drum's wall between two rims, a quarter turn of chart
    /// height two wide.
    #[test]
    fn a_band_keeps_its_face_on_the_left_whichever_way_its_rings_come() {
        let mut model = Model::new();
        let cylinder = ogeom_math::Cylinder::new(Frame::WORLD, 2.0, T).unwrap();
        let surface: SurfaceGeometry = ogeom_geom::CylinderSurface::new(cylinder, (-1.0, 3.0))
            .unwrap()
            .into();
        let at = |z: f64, up: bool| {
            let axis = if up {
                ogeom_math::Direction::Z
            } else {
                -ogeom_math::Direction::Z
            };
            Frame::new(Point::new(0.0, 0.0, z), axis, ogeom_math::Direction::X, T).unwrap()
        };
        for (first_up, second_up) in [(true, true), (false, true), (true, false)] {
            let low = ring(&mut model, at(0.0, first_up), 2.0);
            let high = ring(&mut model, at(2.0, second_up), 2.0);
            for (a, b) in [(&low, &high), (&high, &low)] {
                let face = make_revolution_band(&mut model, &surface, a, b, T).unwrap();
                let area = chart_area(&model, &face);
                assert_relative_eq!(area, TAU * 2.0, max_relative = 1e-9);
            }
        }
    }

    /// A band on a cylinder of either handedness, between rims spelled on
    /// frames of either handedness and either axis direction, each circle
    /// forward or reversed: each rim's pcurve lands on its circle at every
    /// parameter, and the face keeps its chart area `2π · 2` on its left.
    /// On a left-handed frame the angle turns about `-z`, and a reversed
    /// circle turns back, so a winding read from `z` alone runs such a
    /// rim's pcurve the wrong way round.
    #[test]
    fn a_band_follows_its_rims_on_frames_of_either_handedness() {
        use ogeom_geom::{Curve2d as _, Curve3d as _, Surface as _};
        let spellings = |f: Frame| {
            let (o, x, y, z) = (f.origin(), f.x(), f.y(), f.z());
            [
                f,
                f.mirrored(),
                Frame::from_axes(o, x, y, -z, T).unwrap(),
                Frame::from_axes(o, x, -y, -z, T).unwrap(),
            ]
        };
        for wall in spellings(Frame::WORLD) {
            let cylinder = ogeom_math::Cylinder::new(wall, 2.0, T).unwrap();
            let heights = if wall.z().vector().z > 0.0 {
                (-1.0, 3.0)
            } else {
                (-3.0, 1.0)
            };
            let surface: SurfaceGeometry = ogeom_geom::CylinderSurface::new(cylinder, heights)
                .unwrap()
                .into();
            let lows = spellings(Frame::WORLD);
            let highs = spellings(Frame::WORLD.with_origin(Point::new(0.0, 0.0, 2.0)));
            let pairs = lows.into_iter().zip(highs.into_iter().rev());
            for ((low, high), reversed) in pairs.flat_map(|p| [(p, false), (p, true)]) {
                let mut model = Model::new();
                let mut rim = |frame: Frame| {
                    use ogeom_geom::Reversible as _;
                    let circle: ogeom_geom::Curve =
                        CircleCurve::new(Circle::new(frame, 2.0, T).unwrap()).into();
                    let circle = if reversed { circle.reversed() } else { circle };
                    let vertex = make_vertex(&mut model, frame.origin() + frame.x() * 2.0).shape;
                    make_edge_between(&mut model, circle, (0.0, TAU), &vertex, &vertex, T)
                        .unwrap()
                        .shape
                };
                let (low, high) = (rim(low), rim(high));
                let face = make_revolution_band(&mut model, &surface, &low, &high, T).unwrap();
                let id = model.node(&face).unwrap().data().as_face().unwrap().surface;
                for rim in [&low, &high] {
                    let data = model.node(rim).unwrap().data().as_edge().unwrap();
                    let Some(EdgeRepr::Curve3d { curve, .. }) = data.curve3d() else {
                        unreachable!("a rim has a curve");
                    };
                    let curve = model.geometry().curve(*curve).unwrap();
                    let Some(EdgeRepr::PCurve { curve: p, .. }) =
                        data.pcurve_for(id, &Location::identity())
                    else {
                        unreachable!("a rim has a pcurve on the band");
                    };
                    let pcurve = model.geometry().pcurve(*p).unwrap();
                    for k in 0..=16 {
                        let t = TAU * f64::from(k) / 16.0;
                        let uv = pcurve.point_at(t, T).unwrap();
                        let lifted = surface.point_at(uv.x, uv.y, T).unwrap();
                        let on = curve.point_at(t, T).unwrap();
                        assert!(
                            lifted.distance(on) < 1e-9,
                            "wall {wall:?}: a rim's pcurve misses its circle by {}",
                            lifted.distance(on)
                        );
                    }
                }
                assert_relative_eq!(chart_area(&model, &face), TAU * 2.0, max_relative = 1e-9);
            }
        }
    }

    /// Two rims of a drum whose vertices stand half a turn apart: no seam
    /// along one column joins them, so the band is refused, and the rims
    /// come back with no pcurve on the surface. A pcurve left behind would
    /// start at the wrong vertex column, half a turn off its circle at
    /// every matched parameter, on a surface no face uses.
    #[test]
    fn a_refused_band_leaves_its_rings_without_pcurves() {
        let mut model = Model::new();
        let cylinder = ogeom_math::Cylinder::new(Frame::WORLD, 2.0, T).unwrap();
        let surface: SurfaceGeometry = ogeom_geom::CylinderSurface::new(cylinder, (-1.0, 3.0))
            .unwrap()
            .into();
        let at = |z: f64, x: ogeom_math::Direction| {
            Frame::new(Point::new(0.0, 0.0, z), ogeom_math::Direction::Z, x, T).unwrap()
        };
        let low = ring(&mut model, at(0.0, ogeom_math::Direction::X), 2.0);
        let high = ring(&mut model, at(2.0, -ogeom_math::Direction::X), 2.0);
        let refused = make_revolution_band(&mut model, &surface, &low, &high, T).unwrap_err();
        assert!(
            refused.to_string().contains("different columns"),
            "the refusal names why: {refused}"
        );
        for rim in [&low, &high] {
            let data = model.node(rim).unwrap().data().as_edge().unwrap();
            assert!(
                data.representations
                    .iter()
                    .all(|r| !matches!(r, EdgeRepr::PCurve { .. } | EdgeRepr::Seam { .. })),
                "a refused band left a pcurve on a rim"
            );
        }
    }

    /// A band of rings on a cylinder of either handedness, its rims'
    /// vertices a quarter turn round from the frame's `x`: the face's copy
    /// of the surface is turned so the seam stands at the start of its
    /// window, and every rim pcurve lies in the window and lands on its
    /// circle. On a left-handed frame the angle turns about `-z`, so a turn
    /// about `z` puts the seam half a turn off the window's start.
    #[test]
    fn a_band_of_rings_seams_at_its_window_start_on_either_handedness() {
        use ogeom_geom::{Curve2d as _, Curve3d as _, Surface as _};
        for wall in [Frame::WORLD, Frame::WORLD.mirrored()] {
            let mut model = Model::new();
            let cylinder = ogeom_math::Cylinder::new(wall, 2.0, T).unwrap();
            let surface: SurfaceGeometry = ogeom_geom::CylinderSurface::new(cylinder, (-1.0, 3.0))
                .unwrap()
                .into();
            let at = |z: f64| {
                Frame::new(
                    Point::new(0.0, 0.0, z),
                    ogeom_math::Direction::Z,
                    ogeom_math::Direction::Y,
                    T,
                )
                .unwrap()
            };
            let low = ring(&mut model, at(0.0), 2.0);
            let high = ring(&mut model, at(2.0), 2.0);
            let face = make_band_of_rings(
                &mut model,
                &surface,
                core::slice::from_ref(&low),
                core::slice::from_ref(&high),
                T,
            )
            .unwrap();
            let id = model.node(&face).unwrap().data().as_face().unwrap().surface;
            let band = model.geometry().surface(id).unwrap().clone();
            let ((ua, ub), _) = band.domain();
            for rim in [&low, &high] {
                let data = model.node(rim).unwrap().data().as_edge().unwrap();
                let Some(EdgeRepr::Curve3d { curve, .. }) = data.curve3d() else {
                    unreachable!("a rim has a curve");
                };
                let curve = model.geometry().curve(*curve).unwrap();
                let Some(EdgeRepr::PCurve { curve: p, .. }) =
                    data.pcurve_for(id, &Location::identity())
                else {
                    unreachable!("a rim has a pcurve on the band");
                };
                let pcurve = model.geometry().pcurve(*p).unwrap();
                for k in 0..=16 {
                    let t = TAU * f64::from(k) / 16.0;
                    let uv = pcurve.point_at(t, T).unwrap();
                    assert!(
                        uv.x >= ua - 1e-9 && uv.x <= ub + 1e-9,
                        "wall {wall:?}: u {} off the window",
                        uv.x
                    );
                    let lifted = band.point_at(uv.x, uv.y, T).unwrap();
                    assert!(lifted.distance(curve.point_at(t, T).unwrap()) < 1e-9);
                }
            }
            assert_relative_eq!(chart_area(&model, &face), TAU * 2.0, max_relative = 1e-9);
        }
    }

    /// A drum whose rims' vertices stand half a turn apart: the top rim is
    /// split on the bottom vertex's column, the band seams there, and the
    /// top cap takes both pieces, so the solid closes, checks valid and
    /// holds pi r^2 h. The history traces the top rim to its two pieces.
    #[test]
    fn a_rim_split_on_the_other_rims_column_closes_the_drum() {
        let mut model = Model::new();
        let (r, h) = (2.0, 3.0);
        let cylinder = ogeom_math::Cylinder::new(Frame::WORLD, r, T).unwrap();
        let surface: SurfaceGeometry = ogeom_geom::CylinderSurface::new(cylinder, (-1.0, 4.0))
            .unwrap()
            .into();
        let at = |z: f64, x: ogeom_math::Direction| {
            Frame::new(Point::new(0.0, 0.0, z), ogeom_math::Direction::Z, x, T).unwrap()
        };
        let low = ring(&mut model, at(0.0, ogeom_math::Direction::X), r);
        let high = ring(&mut model, at(h, -ogeom_math::Direction::X), r);
        let (anchor, _) = edge_vertices(&model, &low).unwrap().unwrap();

        let split = split_ring_on_column(&mut model, &surface, &high, &anchor, T)
            .unwrap()
            .expect("the rims stand on different columns");
        let pieces = model.ordered_children_of(&split.shape).unwrap();
        assert_eq!(pieces.len(), 2);
        assert_eq!(split.history.modified(&high).len(), 2);
        // The wire starts on the anchor's column: x = +r.
        let (start, _) = edge_vertices(&model, &pieces[0]).unwrap().unwrap();
        let start = model
            .node(&start)
            .unwrap()
            .data()
            .as_vertex()
            .unwrap()
            .point;
        assert!(start.distance(Point::new(r, 0.0, h)) <= T.confusion());
        // Aligned now: a second split has nothing to do.
        assert!(
            split_ring_on_column(&mut model, &surface, &low, &anchor, T)
                .unwrap()
                .is_none()
        );

        let band = make_band_of_rings(
            &mut model,
            &surface,
            core::slice::from_ref(&low),
            &pieces,
            T,
        )
        .unwrap();
        let down = Frame::new(
            Point::ORIGIN,
            -ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let bottom = make_face_with_pcurves(
            &mut model,
            ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(down)).into(),
            &[vec![low.reversed()]],
            T,
        )
        .unwrap()
        .shape;
        let top = make_face_with_pcurves(
            &mut model,
            ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(at(h, ogeom_math::Direction::X)))
                .into(),
            core::slice::from_ref(&pieces),
            T,
        )
        .unwrap()
        .shape;
        let shell = make_shell(&mut model, &[bottom, band, top]).unwrap().shape;
        assert!(is_shell_closed(&model, &shell).unwrap());
        let solid = make_solid(&mut model, &[shell]).unwrap().shape;
        let diagnosis = crate::check(&model, &solid, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let fine = ogeom_mesh::Deflection {
            chord: 1e-3,
            ..ogeom_mesh::Deflection::default()
        };
        let volume = crate::volume_properties(&model, &solid, fine, T)
            .unwrap()
            .mass;
        assert_relative_eq!(
            volume,
            core::f64::consts::PI * r * r * h,
            max_relative = 1e-3
        );
    }

    #[test]
    fn a_cone_cap_takes_its_apex_as_a_degenerate_ring() {
        // Half angle 45 degrees, reference radius 2: apex at z = -2, slant
        // length 2*sqrt(2), lateral area pi * r * slant.
        let mut model = Model::new();
        let cone = Cone::new(Frame::WORLD, 2.0, core::f64::consts::FRAC_PI_4, T).unwrap();
        let surface: SurfaceGeometry = ogeom_geom::ConeSurface::new(cone, (-3.0, 3.0))
            .unwrap()
            .into();
        let rim = ring(&mut model, Frame::WORLD, 2.0);
        let face = crate::make_apex_band(&mut model, &surface, &rim, T).unwrap();
        assert_relative_eq!(
            mesh_area(&model, &face),
            core::f64::consts::PI * 2.0 * 2.0 * core::f64::consts::SQRT_2,
            max_relative = 1e-2
        );
    }

    #[test]
    fn a_ring_square_to_the_axis_is_not_a_band_ring() {
        // A button head: a sphere whose chart runs along z, bounded by two
        // circles cut square to the screw along x. Each lies on the sphere
        // and is closed, but neither is a parallel; building a band on
        // them hands every rim a latitude line it never follows. Refused,
        // and the reader's question answers the same.
        let mut model = Model::new();
        let sphere = ogeom_math::Sphere::centred(Point::ORIGIN, 5.0, T).unwrap();
        let surface: SurfaceGeometry = ogeom_geom::SphereSurface::new(sphere).into();
        // Rims in planes x = 3 and x = 4: radii 4 and 3, axis along x.
        let rim_at = |model: &mut Model, x: f64| {
            let frame = Frame::new(
                Point::new(x, 0.0, 0.0),
                ogeom_math::Direction::X,
                ogeom_math::Direction::Z,
                T,
            )
            .unwrap();
            ring(model, frame, (25.0 - x * x).sqrt())
        };
        let lo = rim_at(&mut model, 3.0);
        let hi = rim_at(&mut model, 4.0);
        assert!(!crate::rings_are_parallels(&model, &surface, &[&lo, &hi], T).unwrap());
        assert!(make_revolution_band(&mut model, &surface, &lo, &hi, T).is_err());
        // The genuine article still passes: parallels of the same sphere.
        let p_lo = ring(
            &mut model,
            Frame::new(
                Point::new(0.0, 0.0, 3.0),
                ogeom_math::Direction::Z,
                ogeom_math::Direction::X,
                T,
            )
            .unwrap(),
            4.0,
        );
        let p_hi = ring(
            &mut model,
            Frame::new(
                Point::new(0.0, 0.0, 4.0),
                ogeom_math::Direction::Z,
                ogeom_math::Direction::X,
                T,
            )
            .unwrap(),
            3.0,
        );
        assert!(crate::rings_are_parallels(&model, &surface, &[&p_lo, &p_hi], T).unwrap());
    }

    #[test]
    fn a_degenerate_ring_is_accepted_whichever_side_it_is_passed_on() {
        let mut model = Model::new();
        let cone = Cone::new(Frame::WORLD, 2.0, core::f64::consts::FRAC_PI_4, T).unwrap();
        let surface: SurfaceGeometry = ogeom_geom::ConeSurface::new(cone, (-3.0, 3.0))
            .unwrap()
            .into();
        let rim = ring(&mut model, Frame::WORLD, 2.0);
        let apex = make_vertex(&mut model, cone.apex()).shape;
        let mut data = EdgeData::new();
        data.degenerate = true;
        let degenerate = model.add_edge(data, &[apex.clone(), apex]).unwrap();
        // Degenerate first: the band swaps it into place rather than asking
        // the caller to know which ring is real.
        let face = make_revolution_band(&mut model, &surface, &degenerate, &rim, T).unwrap();
        assert_relative_eq!(
            mesh_area(&model, &face),
            core::f64::consts::PI * 2.0 * 2.0 * core::f64::consts::SQRT_2,
            max_relative = 1e-2
        );
    }

    #[test]
    fn a_sphere_cap_closes_against_its_pole() {
        // The equator ring and the north pole: a hemisphere, area 2 pi r^2.
        let mut model = Model::new();
        let sphere = Sphere::new(Frame::WORLD, 3.0, T).unwrap();
        let surface: SurfaceGeometry = ogeom_geom::SphereSurface::new(sphere).into();
        let rim = ring(&mut model, Frame::WORLD, 3.0);
        let pole = make_vertex(&mut model, Point::new(0.0, 0.0, 3.0)).shape;
        let mut data = EdgeData::new();
        data.degenerate = true;
        let degenerate = model.add_edge(data, &[pole.clone(), pole]).unwrap();
        let face = make_revolution_band(&mut model, &surface, &rim, &degenerate, T).unwrap();
        assert_relative_eq!(
            mesh_area(&model, &face),
            2.0 * core::f64::consts::PI * 9.0,
            max_relative = 1e-2
        );
    }

    #[test]
    fn two_degenerate_rings_bound_nothing_and_are_refused() {
        let mut model = Model::new();
        let cone = Cone::new(Frame::WORLD, 2.0, core::f64::consts::FRAC_PI_4, T).unwrap();
        let surface: SurfaceGeometry = ogeom_geom::ConeSurface::new(cone, (-3.0, 3.0))
            .unwrap()
            .into();
        let apex = make_vertex(&mut model, cone.apex()).shape;
        let mut data = EdgeData::new();
        data.degenerate = true;
        let a = model
            .add_edge(data.clone(), &[apex.clone(), apex.clone()])
            .unwrap();
        let b = model.add_edge(data, &[apex.clone(), apex]).unwrap();
        assert!(make_revolution_band(&mut model, &surface, &a, &b, T).is_err());
    }

    #[test]
    fn an_apex_band_needs_a_cone() {
        let mut model = Model::new();
        let sphere = Sphere::new(Frame::WORLD, 3.0, T).unwrap();
        let surface: SurfaceGeometry = ogeom_geom::SphereSurface::new(sphere).into();
        let rim = ring(&mut model, Frame::WORLD, 3.0);
        assert!(crate::make_apex_band(&mut model, &surface, &rim, T).is_err());
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod solid_tests {
    use super::*;
    use ogeom_math::Frame;

    const T: Tolerances = Tolerances::millimetres();

    /// The one shell of a box `size` on a side with its corner at `corner`.
    fn box_shell(model: &mut Model, corner: f64, size: f64) -> Shape {
        let frame = Frame::new(
            Point::new(corner, corner, corner),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let solid = crate::make_box(model, frame, (size, size, size), T)
            .unwrap()
            .shape;
        model.children_of(&solid).unwrap()[0].clone()
    }

    /// A 10 mm cube with a 2 mm cubic void, the void given facing into
    /// its cavity or out of it and the outer shell facing out or in: the
    /// solid comes back with its outer shell facing out and its void
    /// facing in, valid, 992 mm3.
    #[test]
    fn a_solid_faces_out_and_its_void_faces_in_however_given() {
        for (outer_in, void_out) in [(false, false), (false, true), (true, false), (true, true)] {
            let mut model = Model::new();
            let outer = box_shell(&mut model, 0.0, 10.0);
            let void = box_shell(&mut model, 4.0, 2.0);
            let outer = if outer_in { outer.reversed() } else { outer };
            let void = if void_out { void } else { void.reversed() };
            let solid = make_solid(&mut model, &[outer, void]).unwrap().shape;
            let d = crate::check(&model, &solid, T).unwrap();
            assert!(d.is_valid(), "{outer_in} {void_out}: {d}");
            let shells = model.children_of(&solid).unwrap();
            assert!(enclosed_volume(&model, &shells[0]).unwrap() > 0.0);
            assert!(enclosed_volume(&model, &shells[1]).unwrap() < 0.0);
            let v = crate::volume_properties(&model, &solid, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass;
            assert!((v - 992.0).abs() < 1e-9, "{outer_in} {void_out}: {v}");
        }
    }
}

/// A pyramid's side as a degree-one patch over `u` in `[0, 4]` and `v` in
/// `[0, 1]`: its `v = 0` row is the apex, its `v = 1` row the square
/// `(±1, ±1, 1)` walked round once, its first column again last.
fn pyramid() -> ogeom_geom::BSplineSurface {
    use ogeom_math::{ControlGrid, KnotVector};
    let rim = [
        Point::new(1.0, 1.0, 1.0),
        Point::new(-1.0, 1.0, 1.0),
        Point::new(-1.0, -1.0, 1.0),
        Point::new(1.0, -1.0, 1.0),
        Point::new(1.0, 1.0, 1.0),
    ];
    let points: Vec<Point> = rim.iter().flat_map(|&q| [Point::ORIGIN, q]).collect();
    let u = KnotVector::new(vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0], 1).unwrap();
    let v = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap();
    ogeom_geom::BSplineSurface::new(u, v, &ControlGrid::new(points, 5, 2).unwrap(), T).unwrap()
}

/// A ring of one use round a pole, standing within a millionth of the
/// chart's span of the pole's row and far inside its vertex's tolerance
/// of the pole: its two ends are one image's, and a run between them
/// would walk back over the ring and leave a loop enclosing nothing. No
/// run is laid, on a patch or on a sphere, walked either way.
#[test]
fn a_ring_of_one_use_beside_a_pole_gets_no_run() {
    use ogeom_geom::{Line2d, SphereSurface, SurfaceGeometry};
    use ogeom_math::{Point2, Sphere};
    // On the pyramid, the square ring at `v0`; on a unit sphere, the
    // latitude circle `v0` short of the north pole.
    let v0 = 2e-6;
    let rings: [(SurfaceGeometry, Curve, (f64, f64), f64); 2] = {
        let patch = pyramid();
        let ring = patch.iso_v_curve(v0, T).unwrap();
        let latitude = core::f64::consts::FRAC_PI_2 - v0;
        let frame = Frame::new(
            Point::new(0.0, 0.0, latitude.sin()),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let circle = CircleCurve::new(Circle::new(frame, latitude.cos(), T).unwrap());
        [
            (patch.into(), ring.into(), (0.0, 4.0), v0),
            (
                SphereSurface::new(Sphere::new(Frame::WORLD, 1.0, T).unwrap()).into(),
                circle.into(),
                (0.0, core::f64::consts::TAU),
                latitude,
            ),
        ]
    };
    for (surface, ring, (u0, u1), v) in rings {
        for backwards in [false, true] {
            let mut model = Model::new();
            let start = ring.point_at(ring.domain().0, T).unwrap();
            let vertex = model.add_vertex(VertexData::with_tolerance(start, 1e-3).unwrap());
            let surface_id = model.geometry_mut().add_surface(surface.clone());
            let domain = ring.domain();
            let edge = make_edge_between(&mut model, ring.clone(), domain, &vertex, &vertex, T)
                .unwrap()
                .shape;
            attach_pcurve(
                &mut model,
                &edge,
                Line2d::segment(Point2::new(u0, v), Point2::new(u1, v), T)
                    .unwrap()
                    .into(),
                surface_id,
                Location::identity(),
                domain,
            )
            .unwrap();
            let used = if backwards { edge.reversed() } else { edge };
            let closed =
                closed_at_poles(&mut model, surface_id, std::slice::from_ref(&used), T).unwrap();
            assert_eq!(closed.len(), 1, "a run is laid round a ring of one use");
            assert!(closed[0].is_same(&used));
        }
    }
}

/// A wire down one end column of a degree-one patch to `v = 5e-7`, across
/// the chart to the other end column, back up and along the top, its
/// vertex at the bottom stating 1e-6. Whether the stretch between the two
/// bottom ends is the pole's is read off the control points: where the
/// `v = 0` row is one point, the run is laid and states as its tolerance
/// the farthest the patch strays from the vertex over it; where the row
/// alternates between that point
/// and one 1e-3 beside it, every even sixteenth of the side still at the
/// point, the side is not drawn to a point and no run is laid.
#[test]
fn a_run_beside_a_spline_pole_is_read_off_the_control_points() {
    use ogeom_geom::{BSplineSurface, Line2d, SurfaceGeometry};
    use ogeom_math::{ControlGrid, KnotVector, Point2};
    let y0 = 5e-7;
    for beside in [1e-3, 0.0] {
        let mut model = Model::new();
        // The top row: a circle of radius one half at height one, from
        // angle 0 to 2 pi in sixteenths, each control point on it.
        let top = |i: usize| {
            #[allow(clippy::cast_precision_loss)]
            let a = core::f64::consts::PI * i as f64 / 8.0;
            Point::new(0.5 * a.cos(), 0.5 * a.sin(), 1.0)
        };
        let bottom = |i: usize| Point::new(if i % 2 == 1 { beside } else { 0.0 }, 0.0, 0.0);
        let points: Vec<Point> = (0..17).flat_map(|i| [bottom(i), top(i)]).collect();
        let mut u_knots = vec![0.0];
        #[allow(clippy::cast_precision_loss)]
        u_knots.extend((0..17).map(|i| i as f64));
        u_knots.push(16.0);
        let patch = BSplineSurface::new(
            KnotVector::new(u_knots, 1).unwrap(),
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
            &ControlGrid::new(points, 17, 2).unwrap(),
            T,
        )
        .unwrap();
        let at = |u: f64, v: f64| {
            use ogeom_geom::Surface as _;
            patch.point_at(u, v, T).unwrap()
        };
        let surface_id = model
            .geometry_mut()
            .add_surface(SurfaceGeometry::from(patch.clone()));
        let low = model.add_vertex(VertexData::with_tolerance(at(0.0, y0), 1e-6).unwrap());
        let high = model.add_vertex(VertexData::new(at(0.0, 1.0)));
        let line = |model: &mut Model, s: (f64, f64), e: (f64, f64), a: &Shape, b: &Shape| {
            let (pa, pb) = (at(s.0, s.1), at(e.0, e.1));
            let length = pa.distance(pb);
            let edge = make_edge_between(model, segment(pa, pb), (0.0, length), a, b, T)
                .unwrap()
                .shape;
            attach_pcurve(
                model,
                &edge,
                Line2d::segment(Point2::new(s.0, s.1), Point2::new(e.0, e.1), T)
                    .unwrap()
                    .into(),
                surface_id,
                Location::identity(),
                (0.0, Point2::new(s.0, s.1).distance(Point2::new(e.0, e.1))),
            )
            .unwrap();
            edge
        };
        // Down the `u = 0` column, up the `u = 16` one, then back along
        // the top ring, which closes on itself.
        let down = line(&mut model, (0.0, 1.0), (0.0, y0), &high, &low);
        let up = line(&mut model, (16.0, y0), (16.0, 1.0), &low, &high);
        let ring = patch.iso_v_curve(1.0, T).unwrap();
        let top = make_edge_between(&mut model, ring.into(), (0.0, 16.0), &high, &high, T)
            .unwrap()
            .shape;
        attach_pcurve(
            &mut model,
            &top,
            Line2d::segment(Point2::new(0.0, 1.0), Point2::new(16.0, 1.0), T)
                .unwrap()
                .into(),
            surface_id,
            Location::identity(),
            (0.0, 16.0),
        )
        .unwrap();
        let edges = [down, up, top.reversed()];
        let closed = closed_at_poles(&mut model, surface_id, &edges, T).unwrap();
        if beside > 0.0 {
            assert_eq!(
                closed.len(),
                3,
                "a run is laid beside a side not drawn to a point"
            );
            continue;
        }
        assert_eq!(closed.len(), 4, "no run is laid beside the pole");
        let pole = model.node(&closed[1]).unwrap().data().as_edge().unwrap();
        assert!(pole.degenerate);
        // Over the run the patch is `t q(u)` for `t` up to `y0`, `q` the
        // top ring, and its distance from the vertex `y0 q(0)` is convex
        // in `t`: greatest at the pole, `y0 |q(0)|`, where `|q(0)|` is
        // the square root of 1.25.
        approx::assert_relative_eq!(
            pole.tolerance.get(),
            y0 * 1.25_f64.sqrt(),
            max_relative = 1e-9
        );
    }
}
