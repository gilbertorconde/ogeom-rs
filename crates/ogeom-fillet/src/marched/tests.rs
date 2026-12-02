use super::*;

/// A crease bowed off the line its two plane hosts meet along, so its
/// continuation as itself strays off them, between hosts that end five
/// radii past the crease's ends: the meeting cannot be followed over
/// the eight-radius continuation, and the continuation is kept whole,
/// on its own parameters out to both its ends, rather than refitted
/// over the stretch the hosts hold.
#[test]
#[allow(clippy::unwrap_used, reason = "test code")]
fn a_crease_continuation_its_hosts_end_short_of_is_kept_whole() {
    use ogeom_math::{Direction, Frame, KnotVector, Plane};
    let tol = Tolerances::default();
    let radius = 1.0;
    let crease = ogeom_geom::BSplineCurve::new(
        KnotVector::clamped_uniform(3, 4).unwrap(),
        vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(7.0, 0.0, 1e-3),
            Point::new(13.0, 0.0, 1e-3),
            Point::new(20.0, 0.0, 0.0),
        ],
        tol,
    )
    .unwrap();
    let floor: SurfaceGeometry =
        ogeom_geom::PlaneSurface::over(Plane::XY, (-5.0, 25.0), (-5.0, 5.0))
            .unwrap()
            .into();
    let wall_frame = Frame::new(Point::ORIGIN, -Direction::Y, Direction::X, tol).unwrap();
    let wall: SurfaceGeometry =
        ogeom_geom::PlaneSurface::over(Plane::new(wall_frame), (-5.0, 25.0), (-5.0, 5.0))
            .unwrap()
            .into();
    let longer = continued_curve(crease.clone(), radius * CREASE_REACH, tol);
    let continued =
        crease_continued(&crease, longer.clone(), [&floor, &wall], radius, tol).unwrap();
    assert_eq!(continued.domain(), longer.domain());
    for t in [longer.domain().0, longer.domain().1] {
        let (kept, own) = (
            continued.point_at(t, tol).unwrap(),
            longer.point_at(t, tol).unwrap(),
        );
        assert!(
            kept.distance(own) <= tol.confusion(),
            "{kept:?} against {own:?}"
        );
    }
}

/// A strip one long and a hundredth wide, closed on its first point,
/// encloses its own area wherever it stands in its chart, up to 2e7
/// from the chart's origin.
#[test]
fn a_ring_far_out_in_its_chart_encloses_its_own_area() {
    for o in [0.0, 1e6, 1e7, 2e7] {
        let (x, y) = (o, -0.7 * o);
        let ring = [(0.0, 0.0), (1.0, 0.0), (1.0, 0.01), (0.0, 0.01), (0.0, 0.0)]
            .map(|(dx, dy)| Point2::new(x + dx, y + dy));
        let area = chart_area(&ring);
        assert!((area - 0.01).abs() < 1e-9, "o {o:e}: area {area}");
    }
}
