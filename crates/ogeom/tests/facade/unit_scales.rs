//! One part, stated in micrometres, millimetres, inches, metres and
//! kilometres, builds, cuts, checks, measures and reads back the same: the
//! unit scale moves every linear tolerance with the numbers.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{check, make_box, make_cylinder, volume_properties};
use ogeom::core::Tolerances;
use ogeom::io::native::{WriteOptions, read, write};
use ogeom::math::{Direction, Frame, Point};
use ogeom::mesh::Deflection;
use ogeom::topo::Model;

/// A 20 mm cube with a 4 mm square notch through one corner and a bore of
/// radius 3 mm through its middle, every length divided by `mm_per_unit`.
/// Returns the volume read back from a native round trip, over the closed
/// form, both in cubic model units.
fn drilled_cube(mm_per_unit: f64) -> (f64, f64) {
    let tol = Tolerances::with_scale(mm_per_unit).unwrap();
    let u = |mm: f64| mm / mm_per_unit;
    let mut model = Model::with_tolerances(tol);
    let cube = make_box(&mut model, Frame::WORLD, (u(20.0), u(20.0), u(20.0)), tol)
        .unwrap()
        .shape;
    let at = Frame::new(
        Point::new(u(16.0), u(16.0), u(-1.0)),
        Direction::Z,
        Direction::X,
        tol,
    )
    .unwrap();
    let notch = make_box(&mut model, at, (u(8.0), u(8.0), u(22.0)), tol)
        .unwrap()
        .shape;
    let at = Frame::new(
        Point::new(u(10.0), u(10.0), u(-1.0)),
        Direction::Z,
        Direction::X,
        tol,
    )
    .unwrap();
    let drill = make_cylinder(&mut model, at, u(3.0), u(22.0), tol)
        .unwrap()
        .shape;
    let notched = ogeom::boolean::cut(&mut model, &cube, &notch, tol)
        .unwrap()
        .shape;
    let part = ogeom::boolean::cut(&mut model, &notched, &drill, tol)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &part, tol).unwrap();
    assert!(
        diagnosis.is_valid(),
        "{mm_per_unit} mm per unit: {diagnosis:?}"
    );

    let text = write(&model, &[part], WriteOptions::default()).unwrap();
    let (back, roots) = read(&text).unwrap();
    assert_eq!(back.tolerances(), tol);
    let diagnosis = check(&back, &roots[0], tol).unwrap();
    assert!(
        diagnosis.is_valid(),
        "{mm_per_unit} mm per unit, read back: {diagnosis:?}"
    );
    let chord = Deflection::with_chord(u(1e-3)).unwrap();
    let volume = volume_properties(&back, &roots[0], chord, tol)
        .unwrap()
        .mass;
    let want = u(20.0).powi(3)
        - u(4.0) * u(4.0) * u(20.0)
        - core::f64::consts::PI * u(3.0) * u(3.0) * u(20.0);
    (volume, want)
}

#[test]
fn one_part_measures_the_same_in_every_unit() {
    for mm_per_unit in [1e-3, 1.0, 25.4, 1e3, 1e6] {
        let (volume, want) = drilled_cube(mm_per_unit);
        assert!(
            ((volume - want) / want).abs() < 1e-12,
            "{mm_per_unit} mm per unit: {volume} against {want}"
        );
    }
}

/// The greatest tolerance an edge of `shape` states, in millimetres.
fn widest_edge_mm(model: &Model, shape: &ogeom::topo::Shape, mm_per_unit: f64) -> f64 {
    ogeom::topo::explore_unique(model, shape, ogeom::topo::ShapeType::Edge)
        .unwrap()
        .iter()
        .filter_map(|e| model.node(e)?.data().as_edge().map(|d| d.tolerance.get()))
        .fold(0.0, f64::max)
        * mm_per_unit
}

/// A slab with a post leaning twenty degrees out of it, fused, and the
/// post's elliptical seat on the top filleted at 1 mm: a marched blend.
/// Returns the greatest edge tolerance of the result, in millimetres, and
/// its volume, in cubic millimetres.
fn filleted_leaning_post(mm_per_unit: f64) -> (f64, f64) {
    let tol = Tolerances::with_scale(mm_per_unit).unwrap();
    let u = |mm: f64| mm / mm_per_unit;
    let mut model = Model::with_tolerances(tol);
    let slab = make_box(&mut model, Frame::WORLD, (u(20.0), u(20.0), u(2.0)), tol)
        .unwrap()
        .shape;
    let lean = 20.0_f64.to_radians();
    let axis = ogeom::math::Vector::new(lean.sin(), 0.0, lean.cos());
    let frame = Frame::new(
        Point::new(u(10.0), u(10.0), u(-1.0)),
        Direction::new(axis, tol).unwrap(),
        Direction::from_cross(axis, ogeom::math::Vector::Y, tol).unwrap(),
        tol,
    )
    .unwrap();
    let post = make_cylinder(&mut model, frame, u(3.0), u(10.0), tol)
        .unwrap()
        .shape;
    let joined = ogeom::boolean::fuse(&mut model, &slab, &post, tol)
        .unwrap()
        .shape;
    let seat = ogeom::topo::explore_unique(&model, &joined, ogeom::topo::ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let elliptical = model
                .node(e)
                .and_then(|n| n.data().as_edge())
                .and_then(|d| d.curve3d())
                .and_then(|r| match r {
                    ogeom::topo::EdgeRepr::Curve3d { curve, .. } => model.geometry().curve(*curve),
                    _ => None,
                })
                .is_some_and(|c| matches!(c, ogeom::geom::Curve::Ellipse(_)));
            elliptical
                && ogeom::algo::edge_vertices(&model, e)
                    .unwrap()
                    .and_then(|(a, _)| model.node(&a)?.data().as_vertex().map(|d| d.point))
                    .is_some_and(|p| (p.z - u(2.0)).abs() < u(1e-6))
        })
        .expect("the fused part has its elliptical seat on the top");
    let round = ogeom::fillet::BlendRequest::new()
        .round([seat.clone()], u(1.0))
        .build(&mut model, &joined, tol)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &round, tol).unwrap();
    assert!(
        diagnosis.is_valid(),
        "{mm_per_unit} mm per unit: {diagnosis:?}"
    );
    let chord = Deflection::with_chord(u(1e-3)).unwrap();
    let volume = volume_properties(&model, &round, chord, tol).unwrap().mass * mm_per_unit.powi(3);
    (widest_edge_mm(&model, &round, mm_per_unit), volume)
}

/// The marched band's edges are widened to its fit target, two tenths of a
/// micron in every unit, and the rounded part holds the same volume.
#[test]
fn a_marched_fillet_states_the_same_tolerance_in_every_unit() {
    let (at_mm, volume_at_mm) = filleted_leaning_post(1.0);
    for mm_per_unit in [1e-3, 25.4, 1e3] {
        let (widest, volume) = filleted_leaning_post(mm_per_unit);
        assert!(
            (widest - at_mm).abs() <= at_mm * 1e-3,
            "{mm_per_unit} mm per unit: edges stated to {widest:e} mm, \
             against {at_mm:e} mm for the part in millimetres"
        );
        assert!(
            (volume - volume_at_mm).abs() <= volume_at_mm * 1e-9,
            "{mm_per_unit} mm per unit: {volume} mm³, against {volume_at_mm} mm³"
        );
    }
}

/// A 20 by 8 by 10 mm slab whose front wall is a sine-wave spline extruded
/// along z, that wall drafted by a tenth of a radian about the bottom.
/// Returns the drafted wall's control net size.
fn drafted_spline_wall(mm_per_unit: f64) -> (usize, usize) {
    use ogeom::geom::{Curve, Curve3d as _, LineCurve, PlaneSurface};
    let tol = Tolerances::with_scale(mm_per_unit).unwrap();
    let u = |mm: f64| mm / mm_per_unit;
    let mut model = Model::with_tolerances(tol);
    let points: Vec<Point> = (0..=16)
        .map(|i| {
            let x = 20.0 * f64::from(i) / 16.0;
            Point::new(u(x), u((x * 0.4).sin() * 1.5), 0.0)
        })
        .collect();
    let spline = Curve::BSpline(
        ogeom::geom::fit::fit_points(&points, 3, u(1e-6), tol)
            .unwrap()
            .curve,
    );
    let corners = [
        points[0],
        points[16],
        Point::new(u(20.0), u(-8.0), 0.0),
        Point::new(0.0, u(-8.0), 0.0),
    ];
    let v: Vec<_> = corners
        .iter()
        .map(|p| ogeom::algo::make_vertex(&mut model, *p).shape)
        .collect();
    let domain = spline.domain();
    let front = ogeom::algo::make_edge_between(&mut model, spline, domain, &v[0], &v[1], tol)
        .unwrap()
        .shape;
    let mut sides = Vec::new();
    for (i, j) in [(1, 2), (2, 3), (3, 0)] {
        let line = Curve::Line(LineCurve::segment(corners[i], corners[j], tol).unwrap());
        let domain = line.domain();
        sides.push(
            ogeom::algo::make_edge_between(&mut model, line, domain, &v[i], &v[j], tol)
                .unwrap()
                .shape,
        );
    }
    let plane = ogeom::math::Plane::through(Point::ORIGIN, Direction::Z);
    let face = ogeom::algo::make_face_with_pcurves(
        &mut model,
        PlaneSurface::over(plane, (u(-40.0), u(40.0)), (u(-40.0), u(40.0)))
            .unwrap()
            .into(),
        &[vec![
            sides[2].reversed(),
            sides[1].reversed(),
            sides[0].reversed(),
            front.reversed(),
        ]],
        tol,
    )
    .unwrap()
    .shape;
    let slab = ogeom::algo::make_prism(
        &mut model,
        &face,
        ogeom::math::Vector::new(0.0, 0.0, u(10.0)),
        tol,
    )
    .unwrap()
    .shape;
    let faces = ogeom::topo::explore(
        &model,
        &slab,
        ogeom::topo::Filter::OfType(ogeom::topo::ShapeType::Face),
    )
    .unwrap();
    let surface_of = |model: &Model, f: &ogeom::topo::Shape| {
        model
            .node(f)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface))
            .cloned()
    };
    let wall = faces
        .iter()
        .find(|f| {
            matches!(
                surface_of(&model, f),
                Some(ogeom::geom::SurfaceGeometry::Extrusion(_))
            )
        })
        .expect("the slab has an extruded wall")
        .clone();
    let drafted = ogeom::offset::apply_draft(
        &mut model,
        &slab,
        std::slice::from_ref(&wall),
        plane,
        Direction::Z,
        0.1,
        tol,
    )
    .unwrap()
    .shape;
    let diagnosis = check(&model, &drafted, tol).unwrap();
    assert!(
        diagnosis.is_valid(),
        "{mm_per_unit} mm per unit: {diagnosis:?}"
    );
    ogeom::topo::explore(
        &model,
        &drafted,
        ogeom::topo::Filter::OfType(ogeom::topo::ShapeType::Face),
    )
    .unwrap()
    .iter()
    .find_map(|f| match surface_of(&model, f)? {
        ogeom::geom::SurfaceGeometry::BSpline(b) => Some((b.grid().u_count(), b.grid().v_count())),
        _ => None,
    })
    .expect("the drafted wall is fitted")
}

#[test]
fn a_drafted_spline_wall_is_fitted_the_same_in_every_unit() {
    let at_mm = drafted_spline_wall(1.0);
    for mm_per_unit in [1e-3, 25.4, 1e3] {
        assert_eq!(
            drafted_spline_wall(mm_per_unit),
            at_mm,
            "{mm_per_unit} mm per unit: the drafted wall's control net"
        );
    }
}

/// A 10 mm cube and a ball of radius 1 mm whose centre stands 2 mm over
/// the top, half a millimetre in from one edge. Returns the distance
/// between them, in millimetres.
fn ball_over_a_cube_edge(mm_per_unit: f64) -> f64 {
    let tol = Tolerances::with_scale(mm_per_unit).unwrap();
    let u = |mm: f64| mm / mm_per_unit;
    let mut model = Model::with_tolerances(tol);
    let cube = make_box(&mut model, Frame::WORLD, (u(10.0), u(10.0), u(10.0)), tol)
        .unwrap()
        .shape;
    let centre = Frame::new(
        Point::new(u(0.5), u(5.0), u(12.0)),
        Direction::Z,
        Direction::X,
        tol,
    )
    .unwrap();
    let ball = ogeom::algo::make_sphere(&mut model, centre, u(1.0), tol)
        .unwrap()
        .shape;
    let found = ogeom::algo::distance_between_shapes(
        &model,
        &cube,
        &ball,
        ogeom::intersect::ExtremaOptions::default(),
        tol,
    )
    .unwrap();
    found.distance * mm_per_unit
}

/// The ball's nearest point on the cube is on its top face, half a
/// millimetre from the edge. The face's trim test holds a band of the
/// same width in every unit, so the face's answer counts.
#[test]
fn a_distance_near_a_face_edge_is_the_same_in_every_unit() {
    for mm_per_unit in [1e-3, 1.0, 25.4, 1e3] {
        let distance = ball_over_a_cube_edge(mm_per_unit);
        assert!(
            (distance - 1.0).abs() <= 1e-6,
            "{mm_per_unit} mm per unit: {distance} mm, against 1 mm"
        );
    }
}

/// A frustum of radius 6 mm at its foot and 3 mm at its top, 6 mm tall,
/// cut in half through its axis, the cut face's two rulings on the cone
/// rounded at 0.5 mm: strips fitted through their exact sections. Returns
/// the fitted strips' control net sizes and every edge's stated tolerance,
/// in millimetres.
fn rounded_cone_rulings(mm_per_unit: f64) -> (Vec<(usize, usize)>, Vec<f64>) {
    let tol = Tolerances::with_scale(mm_per_unit).unwrap();
    let u = |mm: f64| mm / mm_per_unit;
    let mut model = Model::with_tolerances(tol);
    let cone = ogeom::algo::make_cone(&mut model, Frame::WORLD, u(6.0), u(3.0), u(6.0), tol)
        .unwrap()
        .shape;
    let at = Frame::new(
        Point::new(u(-10.0), 0.0, u(-1.0)),
        Direction::Z,
        Direction::X,
        tol,
    )
    .unwrap();
    let tool = make_box(&mut model, at, (u(20.0), u(10.0), u(8.0)), tol)
        .unwrap()
        .shape;
    let half = ogeom::boolean::cut(&mut model, &cone, &tool, tol)
        .unwrap()
        .shape;
    let rulings: Vec<_> = ogeom::topo::explore_unique(&model, &half, ogeom::topo::ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            ogeom::algo::edge_vertices(&model, e)
                .unwrap()
                .is_some_and(|(a, b)| {
                    let p = |v: &ogeom::topo::Shape| {
                        model.node(v).unwrap().data().as_vertex().unwrap().point
                    };
                    let (a, b) = (p(&a), p(&b));
                    a.y.abs() < u(1e-9) && b.y.abs() < u(1e-9) && (a.z - b.z).abs() > u(1.0)
                })
        })
        .collect();
    assert_eq!(rulings.len(), 2);
    let round = ogeom::fillet::BlendRequest::new()
        .round(rulings.iter().cloned(), u(0.5))
        .build(&mut model, &half, tol)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &round, tol).unwrap();
    assert!(
        diagnosis.is_valid(),
        "{mm_per_unit} mm per unit: {diagnosis:?}"
    );
    let stated = edge_tolerances_mm(&model, &round, mm_per_unit);
    let mut nets: Vec<(usize, usize)> =
        ogeom::topo::explore_unique(&model, &round, ogeom::topo::ShapeType::Face)
            .unwrap()
            .iter()
            .filter_map(|f| match face_surface(&model, f)? {
                ogeom::geom::SurfaceGeometry::BSpline(b) => {
                    Some((b.grid().u_count(), b.grid().v_count()))
                }
                _ => None,
            })
            .collect();
    nets.sort_unstable();
    (nets, stated)
}

/// The strips are fitted to twice the confusion distance, the same length
/// in every unit, so each comes out with the same control net.
#[test]
fn a_cone_ruling_round_is_fitted_the_same_in_every_unit() {
    let (at_mm, _) = rounded_cone_rulings(1.0);
    assert_eq!(at_mm.len(), 2, "two fitted strips: {at_mm:?}");
    for mm_per_unit in [1e-3, 25.4, 1e3, 1e6] {
        assert_eq!(
            rounded_cone_rulings(mm_per_unit).0,
            at_mm,
            "{mm_per_unit} mm per unit"
        );
    }
}

/// The round states its edges at the same lengths in every unit: the four
/// edges it leaves exact at the confusion distance, and the eight along the
/// strips at their fit target, two hundredths of a micron. The spread
/// between units is rounding, under a millionth of each value.
#[test]
fn a_cone_ruling_round_states_the_same_edge_tolerances_in_every_unit() {
    let measured: Vec<f64> = [1e-7; 4].into_iter().chain([2e-5; 8]).collect();
    for mm_per_unit in [1e-3, 1.0, 25.4, 1e3, 1e6] {
        let (_, stated) = rounded_cone_rulings(mm_per_unit);
        assert_eq!(
            stated.len(),
            measured.len(),
            "{mm_per_unit} mm per unit: {stated:?}"
        );
        assert!(
            stated
                .iter()
                .zip(&measured)
                .all(|(t, m)| (t - m).abs() <= m * 1e-6),
            "{mm_per_unit} mm per unit: {stated:?} mm, against {measured:?} mm"
        );
    }
}

/// The surface a face lies on.
fn face_surface(model: &Model, f: &ogeom::topo::Shape) -> Option<ogeom::geom::SurfaceGeometry> {
    model
        .node(f)
        .and_then(|n| n.data().as_face())
        .and_then(|d| model.geometry().surface(d.surface))
        .cloned()
}

/// Two drums 4 mm tall, one of radius 2 mm and one 2 mm higher, either
/// `radius` mm wide or with its axis `offset` mm off: the wider cap leaves
/// an annulus or a crescent that thin. Fuse, common and cut keep their
/// volumes to the closed forms, in cubic millimetres, at `mm_per_unit`.
fn drums_keep_their_volumes(radius: f64, offset: f64, mm_per_unit: f64) {
    use core::f64::consts::PI;
    let tol = Tolerances::with_scale(mm_per_unit).unwrap();
    let u = |mm: f64| mm / mm_per_unit;
    let mut model = Model::with_tolerances(tol);
    let at = |x: f64, z: f64| {
        Frame::new(Point::new(u(x), 0.0, u(z)), Direction::Z, Direction::X, tol).unwrap()
    };
    let low = make_cylinder(&mut model, at(0.0, 0.0), u(2.0), u(4.0), tol)
        .unwrap()
        .shape;
    let high = make_cylinder(&mut model, at(offset, 2.0), u(radius), u(4.0), tol)
        .unwrap()
        .shape;
    let chord = Deflection::with_chord(u(1e-3)).unwrap();
    let mm3 = |model: &Model, shape: &ogeom::topo::Shape| {
        volume_properties(model, shape, chord, tol).unwrap().mass * mm_per_unit.powi(3)
    };
    let case = format!("radius {radius}, offset {offset}, {mm_per_unit} mm per unit");
    let fuse = ogeom::boolean::fuse(&mut model, &low, &high, tol)
        .unwrap_or_else(|e| panic!("{case}: fuse: {e}"));
    let common = ogeom::boolean::common(&mut model, &low, &high, tol)
        .unwrap_or_else(|e| panic!("{case}: common: {e}"));
    let cut = ogeom::boolean::cut(&mut model, &low, &high, tol)
        .unwrap_or_else(|e| panic!("{case}: cut: {e}"));
    let (f, c, k) = (
        mm3(&model, &fuse.shape),
        mm3(&model, &common.shape),
        mm3(&model, &cut.shape),
    );
    let (va, vb) = (16.0 * PI, 4.0 * PI * radius * radius);
    let lens = 8.0 * (offset / 4.0).acos() - offset / 2.0 * (16.0 - offset * offset).sqrt();
    assert!((f + c - va - vb).abs() < 1e-6, "{case}: {f} + {c}");
    assert!((k + c - va).abs() < 1e-6, "{case}: {k} + {c}");
    assert!((c - 2.0 * lens.min(4.0 * PI)).abs() < 1e-6, "{case}: {c}");
}

#[test]
fn drums_a_thousandth_apart_keep_their_volumes_in_every_unit() {
    for (radius, offset) in [(2.001, 0.0), (2.0001, 0.0), (2.0, 1e-3)] {
        for mm_per_unit in [1e-3, 1.0, 25.4, 1e3] {
            drums_keep_their_volumes(radius, offset, mm_per_unit);
        }
    }
}

/// Annuli and a crescent a few hundred times the confusion distance wide.
/// The edges' least tolerance is that distance in every unit, so the
/// arrangement does not weld them shut in metres. The crescent in
/// micrometres is refused (the kept pieces do not close), with or without
/// the floor, so that unit is not in its list.
#[test]
fn drums_a_few_hundredths_of_a_micron_apart_keep_their_volumes_in_every_unit() {
    for radius in [2.00003, 2.00002] {
        for mm_per_unit in [1e-3, 1.0, 25.4, 1e3] {
            drums_keep_their_volumes(radius, 0.0, mm_per_unit);
        }
    }
    for mm_per_unit in [1.0, 25.4, 1e3] {
        drums_keep_their_volumes(2.0, 1e-4, mm_per_unit);
    }
}

/// Every edge's stated tolerance in `shape`, in millimetres, in increasing
/// order.
fn edge_tolerances_mm(model: &Model, shape: &ogeom::topo::Shape, mm_per_unit: f64) -> Vec<f64> {
    let mut stated: Vec<f64> =
        ogeom::topo::explore_unique(model, shape, ogeom::topo::ShapeType::Edge)
            .unwrap()
            .iter()
            .filter_map(|e| model.node(e)?.data().as_edge().map(|d| d.tolerance.get()))
            .map(|t| t * mm_per_unit)
            .collect();
    stated.sort_by(f64::total_cmp);
    stated
}

/// A frustum of radius 6 mm at its foot and 3 mm at its top, 6 mm tall,
/// cut in half through its axis: the part whose two rulings a round
/// takes. Returns its edges' stated tolerances, in millimetres.
fn half_cone(mm_per_unit: f64) -> Vec<f64> {
    let tol = Tolerances::with_scale(mm_per_unit).unwrap();
    let u = |mm: f64| mm / mm_per_unit;
    let mut model = Model::with_tolerances(tol);
    let cone = ogeom::algo::make_cone(&mut model, Frame::WORLD, u(6.0), u(3.0), u(6.0), tol)
        .unwrap()
        .shape;
    let at = Frame::new(
        Point::new(u(-10.0), 0.0, u(-1.0)),
        Direction::Z,
        Direction::X,
        tol,
    )
    .unwrap();
    let tool = make_box(&mut model, at, (u(20.0), u(10.0), u(8.0)), tol)
        .unwrap()
        .shape;
    let half = ogeom::boolean::cut(&mut model, &cone, &tool, tol)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &half, tol).unwrap();
    assert!(
        diagnosis.is_valid(),
        "{mm_per_unit} mm per unit: {diagnosis:?}"
    );
    edge_tolerances_mm(&model, &half, mm_per_unit)
}

/// The cut states its edges at the confusion distance, the same length in
/// every unit: a tenth of a nanometre, not a model unit's ten-millionth.
/// Each section piece ends where its line is found nearest the edge it
/// crosses, to a length in the model's unit, so no piece owns a gap to the
/// junction it is welded into.
#[test]
fn a_cut_cone_states_its_edges_at_the_same_length_in_every_unit() {
    for mm_per_unit in [1e-3, 1.0, 25.4, 1e3, 1e6] {
        let stated = half_cone(mm_per_unit);
        assert_eq!(stated.len(), 6, "{mm_per_unit} mm per unit: {stated:?}");
        assert!(
            stated.iter().all(|t| (t - 1e-7).abs() <= 1e-16),
            "{mm_per_unit} mm per unit: {stated:?} mm"
        );
    }
}
