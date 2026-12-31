use super::grid::{CELL_ASPECT, spread_to_aspect};
use super::*;
use ogeom_core::Fast;

/// A triangle with one very long, very nearly diagonal edge.
///
/// The configuration where a naive crossing test goes wrong. Subtracting
/// the edge's ends from a query point close to the line cancels almost
/// every significant digit, and what is left is rounding rather than
/// geometry.
fn sliver() -> Vec<Vec<Point2>> {
    vec![vec![
        Point2::new(0.5, 0.5),
        Point2::new(1000.0, 1000.0),
        Point2::new(1000.0, 0.5),
    ]]
}

#[test]
fn the_two_implementations_are_a_real_choice_and_not_a_decoration() {
    // The point of the seam. In a band of near-degenerate queries the two
    // answer differently, and if they never did, routing through the trait
    // would be ceremony rather than a design.
    //
    // The query points straddle the long edge at a spacing far below what
    // the subtraction can resolve, which is exactly the case a mesh hits
    // when a face's boundary passes close to a triangulation vertex.
    let rings = sliver();
    let step = 2.0_f64.powi(-48);
    let mut disagreements = 0;
    for i in 0..256i32 {
        for j in 0..256i32 {
            let p = Point2::new(
                250.0 + f64::from(i - 128) * step,
                250.0 + f64::from(j - 128) * step,
            );
            if inside_boundary_with::<Exact>(&rings, p) != inside_boundary_with::<Fast>(&rings, p) {
                disagreements += 1;
            }
        }
    }
    assert!(
        disagreements > 0,
        "the exact and fast predicates never disagreed, so the seam is not \
         carrying anything"
    );
}

#[test]
fn the_exact_predicate_is_the_one_that_is_right_near_the_edge() {
    // Disagreeing is not enough; the exact one has to be the *correct*
    // one, and that needs points whose side is known without asking either
    // implementation.
    //
    // Stepped in units of the last place rather than by a small distance.
    // A distance below the spacing of `f64` at 250 rounds away entirely,
    // leaving two points that are both exactly *on* the diagonal, where
    // either answer is defensible and the test would be asserting nothing.
    let rings = sliver();
    let base = 250.0_f64;
    let mut off = base;
    for k in 1..64 {
        off = off.next_up();
        assert_ne!(off, base, "step {k} did not move the point at all");
        // Inside this triangle is below the diagonal `y = x`: larger x.
        assert!(
            inside_boundary_with::<Exact>(&rings, Point2::new(off, base)),
            "a point {k} ulps below the diagonal was reported outside"
        );
        assert!(
            !inside_boundary_with::<Exact>(&rings, Point2::new(base, off)),
            "a point {k} ulps above the diagonal was reported inside"
        );
    }
}

#[test]
fn the_exact_answer_is_the_one_the_geometry_supports() {
    // Points placed by construction, so the right answer is known without
    // asking either implementation.
    let square = vec![vec![
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(1.0, 1.0),
        Point2::new(0.0, 1.0),
    ]];
    assert!(inside_boundary_with::<Exact>(
        &square,
        Point2::new(0.5, 0.5)
    ));
    assert!(!inside_boundary_with::<Exact>(
        &square,
        Point2::new(1.5, 0.5)
    ));
    assert!(!inside_boundary_with::<Exact>(
        &square,
        Point2::new(-0.5, 0.5)
    ));
    assert!(!inside_boundary_with::<Exact>(
        &square,
        Point2::new(0.5, 1.5)
    ));

    // A vertex exactly on the sampling ray is counted once, not twice or
    // not at all, which is what the half-open comparison is for.
    let diamond = vec![vec![
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 1.0),
        Point2::new(2.0, 0.0),
        Point2::new(1.0, -1.0),
    ]];
    assert!(inside_boundary_with::<Exact>(
        &diamond,
        Point2::new(1.0, 0.0)
    ));
    assert!(!inside_boundary_with::<Exact>(
        &diamond,
        Point2::new(3.0, 0.0)
    ));
    assert!(!inside_boundary_with::<Exact>(
        &diamond,
        Point2::new(-1.0, 0.0)
    ));
}

/// A cylinder's grid has as many rows as its length needs, not as
/// many as its sag asks for.
#[test]
fn rows_are_spread_until_no_cell_is_taller_than_its_aspect() {
    // Sixteen columns a millimetre wide over a region a hundred long:
    // sag left one interior row, the aspect wants cells six tall.
    let sagged = vec![0.0, 50.0, 100.0];
    let spread = spread_to_aspect(
        sagged.clone(),
        CELL_ASPECT,
        0.0,
        16.0,
        |_| 17,
        |i| (sagged[i + 1] - sagged[i]).abs(),
        |a, b, _| (b - a).abs(),
    );
    assert_eq!(
        spread.len(),
        2 * 9 + 1,
        "each 50 mm half in nine 6 mm pieces: {spread:?}"
    );
    assert_eq!(spread[0], 0.0);
    assert_eq!(spread[9], 50.0, "the rows sag chose stay where they were");
    assert_eq!(spread[18], 100.0);
    assert!(spread.windows(2).all(|w| w[1] > w[0]));

    // Three columns is flat along `u` as well; nothing to hold to.
    let flat = spread_to_aspect(
        sagged.clone(),
        CELL_ASPECT,
        0.0,
        16.0,
        |_| 3,
        |i| (sagged[i + 1] - sagged[i]).abs(),
        |a, b, _| (b - a).abs(),
    );
    assert_eq!(flat, sagged);

    // Cells already shorter than the aspect are left alone.
    let fine = vec![0.0, 4.0, 8.0];
    let same = spread_to_aspect(
        fine.clone(),
        CELL_ASPECT,
        0.0,
        16.0,
        |_| 17,
        |i| (fine[i + 1] - fine[i]).abs(),
        |a, b, _| (b - a).abs(),
    );
    assert_eq!(same, fine);
}

/// A ring's slop-duplicates and spikes come off before it is
/// triangulated.
#[test]
fn a_ring_is_cleaned_of_duplicates_and_spikes() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    // A square whose closing point repeats its first a hair off, and
    // whose right side steps out to a point and straight back.
    let mut ring = vec![
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 5.0),
        p(10.2, 5.0),
        p(10.0, 5.0 + 1e-9),
        p(10.0, 10.0),
        p(0.0, 10.0),
        p(1e-9, 1e-9),
    ];
    let mut anchors = vec![None; ring.len()];
    let reach = chart_reach(&ring);
    merge_near_duplicates(&mut ring, &mut anchors, reach, 1e-7).unwrap();
    assert_eq!(ring.len(), 7, "the closing duplicate is gone: {ring:?}");
    remove_spikes(&mut ring, &mut anchors, reach, 1e-7).unwrap();
    assert_eq!(
        ring,
        vec![
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 5.0),
            p(10.0, 10.0),
            p(0.0, 10.0)
        ],
        "the spike is gone and the ring is the square with a point on one side"
    );
    assert_eq!(anchors.len(), ring.len());
}

/// A ring a ten-thousandth of a radian across a drum's chart and 365
/// along it (a strip of a radius-32 drum a few microns wide) keeps its
/// width: the points across it are a millionth of the ring's extent
/// across apart many times over, though not a millionth of its length.
/// Its closing point repeated a hair off along both directions still
/// goes.
#[test]
fn a_ring_narrow_in_one_chart_direction_keeps_its_width() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let w = 1.77e-4;
    let strip = vec![
        p(0.0, 0.0),
        p(w / 2.0, 0.0),
        p(w, 0.0),
        p(w, 365.0),
        p(w / 2.0, 365.0),
        p(0.0, 365.0),
    ];
    let mut ring = strip.clone();
    ring.push(p(w * 1e-9, 1e-9));
    let mut anchors = vec![None; ring.len()];
    let reach = chart_reach(&ring);
    merge_near_duplicates(&mut ring, &mut anchors, reach, 1e-7).unwrap();
    remove_spikes(&mut ring, &mut anchors, reach, 1e-7).unwrap();
    assert_eq!(ring, strip, "the strip keeps every corner");
    assert_eq!(anchors.len(), ring.len());
}

#[test]
fn a_hole_is_outside_however_either_ring_is_wound() {
    // Even-odd does not depend on the wires being wound consistently, which
    // is what makes it survive imported geometry.
    let outer = vec![
        Point2::new(0.0, 0.0),
        Point2::new(4.0, 0.0),
        Point2::new(4.0, 4.0),
        Point2::new(0.0, 4.0),
    ];
    let hole: Vec<Point2> = vec![
        Point2::new(1.0, 1.0),
        Point2::new(3.0, 1.0),
        Point2::new(3.0, 3.0),
        Point2::new(1.0, 3.0),
    ];
    let backwards: Vec<Point2> = hole.iter().rev().copied().collect();
    for inner in [hole, backwards] {
        let rings = vec![outer.clone(), inner];
        assert!(!inside_boundary_with::<Exact>(
            &rings,
            Point2::new(2.0, 2.0)
        ));
        assert!(inside_boundary_with::<Exact>(&rings, Point2::new(0.5, 0.5)));
    }
}

/// A loose vertex between the steps taken beside it along its two edges,
/// all three a hair apart in a large chart, keeps its place in the ring:
/// the three are different points of the edges, not one point drawn
/// twice, nor a run out and back.
#[test]
fn ring_points_tied_to_different_points_stay_however_close_in_the_chart() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let mut ring = vec![
        p(0.0, 0.0),
        p(1000.0, 0.0),
        p(1000.0, 500.0 - 1e-4),
        p(1000.0, 500.0),
        p(1000.0, 500.0 + 1e-4),
        p(1000.0, 1000.0),
        p(0.0, 1000.0),
    ];
    let lift = |q: &Point2| Some(Point::new(q.x, q.y, 0.0));
    let mut anchors: Vec<Option<Point>> = ring.iter().map(lift).collect();
    anchors[3] = Some(Point::new(1000.0025, 500.0, 0.0));
    let (kept, tied) = (ring.clone(), anchors.clone());
    let reach = chart_reach(&ring);
    merge_near_duplicates(&mut ring, &mut anchors, reach, 1e-7).unwrap();
    remove_spikes(&mut ring, &mut anchors, reach, 1e-7).unwrap();
    assert_eq!((ring, anchors), (kept, tied));
}
