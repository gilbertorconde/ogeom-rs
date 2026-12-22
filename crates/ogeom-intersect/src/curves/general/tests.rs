use super::*;
use ogeom_geom::LineCurve;

const T: Tolerances = Tolerances::millimetres();

// Keep the polishing line away from the samples so a closer point on it
// cannot hide a missed segment. The foot's next hint records the winner.
fn check(points: Vec<Point>, p: Point, hint: usize, winner: usize, gap: f64) -> OgeomResult<()> {
    let samples = Sampled {
        parameters: (0..).map(f64::from).take(points.len()).collect(),
        points,
    };
    let segments = Segments::of(&samples);
    segments.last.set(hint);
    let a = Point::new(p.x, 0.0, 100.0);
    let b = Point::new(p.x, 0.0, 110.0);
    let curve = LineCurve::segment(a, b, T)?.into();
    let distance = distance_to_curve_3d(&curve, &samples, &segments, p, T);
    assert_eq!(distance.to_bits(), gap.to_bits(), "distance {distance}");
    let foot = foot_via_samples(&curve, &samples, &segments, p, T);
    assert_eq!(foot.is_some(), winner != 0);
    assert_eq!(segments.last.get(), winner);
    Ok(())
}

#[test]
fn the_last_endpoint_can_win_in_a_full_or_partial_block() -> OgeomResult<()> {
    check(vec![Point::ORIGIN], Point::ORIGIN, 0, 0, f64::INFINITY)?;
    for n in [1_u8, 8, 9] {
        let point = |i| Point::new(f64::from(i), 0.0, 0.0);
        check(
            (0..=n).map(point).collect(),
            point(n),
            0,
            usize::from(n),
            0.0,
        )?;
    }
    Ok(())
}

#[test]
fn the_last_hint_does_not_win_a_zero_distance_tie() -> OgeomResult<()> {
    check(vec![Point::ORIGIN; 10], Point::ORIGIN, 9, 1, 0.0)
}

#[test]
fn a_rounded_endpoint_can_be_closer_than_its_box() -> OgeomResult<()> {
    let mut points: Vec<_> = (0..8)
        .map(|y| Point::new(1.000_000_000_000_012_4, f64::from(y), 0.0))
        .collect();
    points.push(Point::new(-100.0, 0.0, 0.0));
    points.push(Point::new(1.000_000_000_000_007_3, 0.0, 0.0));
    // The last chord reconstructs its endpoint at 1 + 2^-46, one ulp
    // nearer the query than the first chord at the scale of the gap.
    let gap = 9.0 - 2.0_f64.powi(-46);
    check(points, Point::new(10.0, 0.0, 0.0), 0, 9, gap)
}

#[test]
fn nonfinite_samples_leave_finite_candidates_in_order() -> OgeomResult<()> {
    for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut points = vec![Point::new(x, 0.0, 0.0); 8];
        points.extend([Point::new(2.0, 0.0, 0.0), Point::new(1.0, 0.0, 0.0)]);
        check(points, Point::ORIGIN, 1, 9, 1.0)?;
    }
    Ok(())
}

#[test]
fn subnormal_squares_do_not_hide_the_nearest_segment() -> OgeomResult<()> {
    let x = 1.571_727_784_702_628_8e-162;
    let y = 1e-150 * 0.999_999_999_999_997_3;
    let ends = [Point::new(y, y, y), Point::new(x, x, x)];
    // Each x² rounds up to the smallest subnormal, but the reconstructed
    // endpoint's components square to zero. Even its own hint can hide it.
    check(ends.to_vec(), Point::ORIGIN, 1, 1, 0.0)?;
    let mut points = vec![Point::new(x, 0.0, 0.0); 8];
    points.extend(ends);
    check(points, Point::ORIGIN, 0, 9, 0.0)
}

#[test]
fn an_overflowing_box_distance_can_hide_the_first_of_two_ties() -> OgeomResult<()> {
    // At the largest ordinate whose square is finite, the first chord's
    // rounded endpoint gives a finite gap even though its box norm overflows.
    let s = 1.340_780_792_994_259_6e154;
    let p = Point::new(1.730_248_680_163_966e146, s, 0.0);
    let mut points = vec![Point::new(8.931_394_244_144_417e137, 0.0, 0.0); 9];
    points[0] = Point::new(-1.3e154, 0.0, 0.0);
    points.push(Point::new(p.x, 0.0, 0.0));
    check(points, p, 9, 1, s)
}
