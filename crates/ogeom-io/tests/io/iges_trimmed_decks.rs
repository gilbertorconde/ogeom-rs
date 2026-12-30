//! Solids stated as trimmed surfaces in decks, read and measured against
//! their closed forms.
//!
//! `iges_trimmed_decks/ball.igs` states a ball of radius 1.5 as one
//! trimmed sphere whose boundary walks its seam meridian down and back up
//! as two arcs, each its own entity. `iges_trimmed_decks/elliptic_prism.igs`
//! states a prism of the ellipse with radii 2 and 1, 2 high, as a wall and
//! two caps: each rim is a whole ellipse whose stated end stands 2.4e-16
//! off its start, and the wall's boundary walks its seam line up and back
//! down as two lines.

#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;
use ogeom_core::Tolerances;
use ogeom_math::Point;
use ogeom_mesh::Deflection;

const T: Tolerances = Tolerances::millimetres();

/// The one solid `deck` states, checked valid, with its volume and centre.
fn solid_of(deck: &str) -> (f64, Point) {
    let import = ogeom_io::read_iges(deck, T).unwrap();
    assert_eq!(import.solids.len(), 1, "{:?}", import.report.warnings);
    let model = import.document.model();
    let solid = &import.solids[0];
    let report = ogeom_algo::check(model, solid, T).unwrap();
    assert!(report.is_valid(), "{report}");
    let mass = ogeom_algo::volume_properties(model, solid, Deflection::default(), T).unwrap();
    assert_eq!(mass.deflection, 0.0);
    (mass.mass, mass.centre)
}

#[test]
fn a_ball_whose_seam_is_walked_both_ways_by_two_arcs_reads_back_whole() {
    let (volume, centre) = solid_of(include_str!("iges_trimmed_decks/ball.igs"));
    let exact = 4.0 / 3.0 * PI * 1.5_f64.powi(3);
    assert!(
        (volume - exact).abs() <= 1e-9 * exact,
        "{volume} against {exact}"
    );
    assert!(centre.distance(Point::ORIGIN) <= 1e-9, "{centre:?}");
}

#[test]
fn an_elliptic_prism_whose_rims_end_a_rounding_short_reads_back_whole() {
    let (volume, centre) = solid_of(include_str!("iges_trimmed_decks/elliptic_prism.igs"));
    let exact = PI * 2.0 * 1.0 * 2.0;
    assert!(
        (volume - exact).abs() <= 1e-9 * exact,
        "{volume} against {exact}"
    );
    assert!(
        centre.distance(Point::new(0.0, 0.0, 1.0)) <= 1e-9,
        "{centre:?}"
    );
}
