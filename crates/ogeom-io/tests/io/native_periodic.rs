//! Periodic splines through the native format: every operation on one
//! writes a curve that reads back as the same curve, one smooth across its
//! seam reads whether or not its knots repeat a period on, and one torn at
//! its seam is refused by name.
#![allow(clippy::unwrap_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::{BSplineCurve, Curve, Curve3d as _, Reversible as _};
use ogeom_io::native::{WriteOptions, read, write};
use ogeom_math::{Point, bspline};
use ogeom_topo::Model;

const T: Tolerances = Tolerances::millimetres();

fn ring() -> BSplineCurve {
    let ring = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(3.0, -0.5, 0.25),
        Point::new(6.0, 1.0, -0.5),
        Point::new(6.5, 4.0, 0.0),
        Point::new(3.0, 6.0, 1.0),
        Point::new(-0.5, 3.5, 0.5),
    ];
    BSplineCurve::periodic(&ring, 3, T).unwrap()
}

fn written(curve: &BSplineCurve) -> String {
    let mut model = Model::new();
    model
        .geometry_mut()
        .add_curve(Curve::BSpline(curve.clone()));
    write(&model, &[], WriteOptions::default()).unwrap()
}

fn read_back(text: &str) -> BSplineCurve {
    let (model, _) = read(text).unwrap();
    let curves: Vec<_> = model
        .geometry()
        .curves()
        .filter_map(|(_, c)| match c {
            Curve::BSpline(b) => Some(b.clone()),
            _ => None,
        })
        .collect();
    assert_eq!(curves.len(), 1);
    curves[0].clone()
}

/// The curve read back is the curve written: the same flag, domain and
/// points over a period and a half past its domain where it wraps.
fn round_trips(curve: &BSplineCurve) {
    let back = read_back(&written(curve));
    assert_eq!(back.is_periodic(), curve.is_periodic());
    assert_eq!(back.domain(), curve.domain());
    let (a, b) = curve.domain();
    let reach = if curve.is_periodic() { 1.5 } else { 0.0 };
    for i in 0..=60 {
        let t = a + (b - a) * (1.0 + reach) * f64::from(i) / 60.0;
        let (x, y) = (back.point_at(t, T).unwrap(), curve.point_at(t, T).unwrap());
        assert_eq!(x, y, "{t}");
    }
}

#[test]
fn every_operation_on_a_periodic_spline_reads_back_as_written() {
    let spline = ring();
    let (a, b) = spline.domain();
    round_trips(&spline);
    round_trips(&spline.with_knot_inserted(a + 0.25, 2, T).unwrap());
    round_trips(&spline.with_knot_inserted(b - 0.1, 1, T).unwrap());
    round_trips(&spline.elevated(T).unwrap());
    let (left, right) = spline.split_at(a + 1.5, T).unwrap();
    round_trips(&left);
    round_trips(&right);
    round_trips(&spline.segment((b - 1.0, b + 2.0), T).unwrap());
    round_trips(&spline.segment((a + 0.5, b + 0.5), T).unwrap());
    let Curve::BSpline(reversed) = Curve::BSpline(spline.clone()).reversed() else {
        unreachable!()
    };
    assert!(reversed.is_periodic());
    round_trips(&reversed);
    // A knot beside the seam with no image a period on: still periodic,
    // and it reads back so.
    let (knots, control) =
        bspline::insert_knot(spline.knots(), spline.control_points(), a + 0.25, 1, T).unwrap();
    let refined = BSplineCurve::periodic_from_parts(knots, control, T).unwrap();
    round_trips(&refined);
}

/// A periodic spline's knot before the domain moved off its period: a
/// file that states it is refused by name, not read as a curve that jumps.
#[test]
fn a_periodic_spline_torn_at_its_seam_in_a_file_is_refused_by_name() {
    let text = written(&ring());
    let at = text.find("bspline_periodic").unwrap();
    let mut tokens: Vec<&str> = text[at..].split_whitespace().collect();
    // The record's name, the degree, the knot count, then the knots.
    assert_eq!(tokens[1], "3");
    let moved = format!("{:?}", tokens[4].parse::<f64>().unwrap() + 1e-2);
    tokens[4] = &moved;
    let torn = format!("{}{}", &text[..at], tokens.join(" "));
    let err = read(&torn).unwrap_err().to_string();
    assert!(err.contains("tears at its seam"), "{err}");
}

/// A ring smooth across its seam whose span beside the seam is a millionth
/// of the others and whose centre stands a thousand out: the narrow
/// piece's rounding is its own, so the file reads, and reads back as the
/// curve written.
#[test]
fn a_ring_with_a_narrow_span_at_its_seam_far_from_zero_reads_back() {
    use ogeom_math::{KnotVector, Weighted};
    let ring: Vec<Weighted<Point>> = (0..6)
        .map(|i| {
            let a = f64::from(i) * std::f64::consts::TAU / 6.0;
            let r = 10.0 + 0.5 * f64::from(i % 2);
            Weighted::new(
                Point::new(
                    1000.0 + r * a.cos(),
                    1000.0 + r * a.sin(),
                    0.25 * f64::from(i),
                ),
                1.0,
                T,
            )
            .unwrap()
        })
        .collect();
    let spacing = [1.0, 1.0, 1e-6, 1.0, 1.0, 1.0];
    let mut knots = vec![0.0];
    for i in 0..12 {
        knots.push(knots[i] + spacing[i % 6]);
    }
    let mut control = ring.clone();
    control.extend_from_slice(&ring[..3]);
    let curve =
        BSplineCurve::periodic_from_parts(KnotVector::new(knots, 3).unwrap(), control, T).unwrap();
    round_trips(&curve);
}

/// A ring of 512 controls on a unit circle a million out, built periodic
/// over integer knots: the file it writes reads back as the same ring.
#[test]
fn a_dense_ring_far_from_zero_reads_back() {
    let tilt: f64 = 0.3;
    let ring: Vec<Point> = (0..512)
        .map(|i| {
            let a = f64::from(i) * std::f64::consts::TAU / 512.0;
            Point::new(
                1e6 + a.cos(),
                5e5 + a.sin() * tilt.cos(),
                2.5e5 + a.sin() * tilt.sin(),
            )
        })
        .collect();
    round_trips(&BSplineCurve::periodic(&ring, 3, T).unwrap());
}
