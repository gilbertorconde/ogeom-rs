//! Which region of its chart a face's loops bound, where some of them wind
//! round a chart that closes.
//!
//! A loop that closes as its ends stand bounds a region on its own. A loop
//! that closes only whole periods over (a rim running a whole turn round a
//! band) does not: it bounds a strip together with another such loop, and
//! on a chart that closes across the band as well (a torus) two rims bound
//! two strips, either of which they could be the boundary of. Which strip
//! the face is follows from its edges' senses and the face's orientation,
//! never from the period a pcurve happens to be stated in. The face's chart
//! rings are paired by this reading, and so is everything read off them.

use ogeom_math::Vector2;

/// What [`chart_regions`] reads off a face's loops.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct ChartRegions {
    /// The sign that turns each loop round its region.
    pub signs: Vec<f64>,
    /// How many whole cells of the chart the face's region takes beyond
    /// its loops as they stand: nonzero only for a band between two rims
    /// on a chart that closes across it, whose rims as stated bound the
    /// other strip, or a strip a whole cell over.
    pub cells: f64,
    /// Whether the edges' senses chose the region between two rims, on a
    /// chart that closes across them.
    pub sensed: bool,
    /// The winding loops in pairs, each pair bounding one strip of the
    /// face: in order across the band where there are several. Empty
    /// where no loop winds.
    pub bands: Vec<(usize, usize)>,
}

/// How much of a chart cell a band's strip must leave either side of it
/// for the strip to be told from nothing and from the whole cell.
pub(crate) const BAND_MARGIN: f64 = 1e-9;

/// Each loop's sign round its region, and how the winding loops pair into
/// bands, from each loop's chart area signed as it is walked (`areas`) and
/// the whole periods it is closed across (`windings`), the chart's periods
/// `periods` (zero along a direction that does not close), and `flip`,
/// `-1` where the face uses its surface reversed; `None` where the loops
/// bound no one region this reading can say.
///
/// A loop's walked area is `∮ x dy` round it as its pieces run, each
/// junction closed by its step less the whole periods it is closed across,
/// and a junction closed `n` periods along `u` at height `y` adding
/// `n p_u (y - y_0)` for one `y_0` shared by every loop of the face: the
/// loop's area in the chart unrolled along `u`.
///
/// Where no loop winds, the boundary encloses the most chart, whichever
/// way each was wound, and its winding says which side of the walk the
/// face lies on; every other loop is a hole. Where loops wind, each winds
/// once round along the same direction, and the face is the band, or the
/// bands, between them; every loop that does not wind is a hole in it.
///
/// On a chart that does not close across the band (a cylinder's along its
/// axis), two rims bound one strip, and the band is it: both rims are
/// turned alike so that the strip counts positive. On a chart that closes
/// across the band as well (a torus), two rims cut the chart into two
/// strips, and the face is the one its edges' senses name: to the left of
/// its walk where the face uses its surface forward, to the right where
/// reversed. Moving one rim whole periods across the band moves the strip
/// between the rims by whole cells of the chart, and the walked area of
/// the strip with it; the strip the senses name is the one whose area,
/// signed by `flip`, lies strictly between nothing and one cell. `cells`
/// says how many cells that is from the rims as they stand. A strip within
/// [`BAND_MARGIN`] of a cell of nothing or of the whole is refused: its
/// rims cannot be told apart.
///
/// More rims than two, on a chart that does not close across them, bound
/// several bands: each rim's walked area, signed by its sense, grows with
/// how far across it stands, so the areas order the rims, and the face is
/// taken only where the senses name the strips between alternate pairs,
/// the first rim's side the one past it.
///
/// A loop winding along both `u` and `v`, more than once round, or rims
/// whose windings do not cancel, bound none; nor do more than two rims on
/// a chart that closes across them.
#[must_use]
pub(crate) fn chart_regions(
    areas: &[f64],
    windings: &[Vector2],
    periods: Vector2,
    flip: f64,
) -> Option<ChartRegions> {
    if areas.len() != windings.len() {
        return None;
    }
    let winds = |k: usize| windings[k].x != 0.0 || windings[k].y != 0.0;
    let hole = |k: usize| -areas[k].signum();
    let wound: Vec<usize> = (0..areas.len()).filter(|&k| winds(k)).collect();
    if wound.is_empty() {
        let outer = (0..areas.len()).max_by(|a, b| areas[*a].abs().total_cmp(&areas[*b].abs()))?;
        return Some(ChartRegions {
            signs: (0..areas.len())
                .map(|k| {
                    if k == outer {
                        areas[k].signum()
                    } else {
                        hole(k)
                    }
                })
                .collect(),
            cells: 0.0,
            sensed: false,
            bands: Vec::new(),
        });
    }
    // Each winding loop once round, all along the one direction, with its
    // sense: `1` where it runs against `u` (a loop winding along `u`) or
    // along `v` (winding along `v`), so that its walked area grows with
    // how far across the band it stands.
    let once = |w: f64, p: f64| if p > 0.0 { (w / p).round() } else { 0.0 };
    let mut along_u = None;
    let mut senses = Vec::with_capacity(wound.len());
    for &k in &wound {
        let (on_u, sense) = match (
            once(windings[k].x, periods.x),
            once(windings[k].y, periods.y),
        ) {
            (n, 0.0) if n.abs() == 1.0 => (true, n),
            (0.0, n) if n.abs() == 1.0 => (false, -n),
            _ => return None,
        };
        if along_u.is_some_and(|held| held != on_u) {
            return None;
        }
        along_u = Some(on_u);
        senses.push(sense);
    }
    if senses.iter().sum::<f64>() != 0.0 {
        return None;
    }
    let across = if along_u == Some(true) {
        periods.y
    } else {
        periods.x
    };
    let (turn, cells, sensed, bands) = if let [a, b] = wound[..] {
        let strip = areas[a] + areas[b];
        if !strip.is_finite() {
            return None;
        }
        if across > 0.0 {
            let share = flip * strip / (periods.x * periods.y);
            let cells = -share.floor();
            let left = share + cells;
            if !(BAND_MARGIN..=1.0 - BAND_MARGIN).contains(&left) {
                return None;
            }
            (flip, cells, true, vec![(a, b)])
        } else {
            if strip == 0.0 {
                return None;
            }
            (strip.signum(), 0.0, false, vec![(a, b)])
        }
    } else {
        // Several bands on a chart that does not close across them: the
        // rims, disjoint and each winding once, stand one past another
        // across the band, in the order of their walked areas signed by
        // their senses, and the face is the strips between alternate
        // pairs, each the face's side of both its rims.
        if across > 0.0 {
            return None;
        }
        let mut order: Vec<(f64, f64, usize)> = wound
            .iter()
            .zip(&senses)
            .map(|(&k, &sense)| (areas[k] * sense, flip * sense, k))
            .collect();
        if order.iter().any(|(at, ..)| !at.is_finite()) {
            return None;
        }
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let alternate = order
            .iter()
            .enumerate()
            .all(|(k, &(_, sense, _))| sense == if k % 2 == 0 { -1.0 } else { 1.0 });
        if !alternate || order.windows(2).any(|w| w[0].0 >= w[1].0) {
            return None;
        }
        let bands = order
            .as_chunks::<2>()
            .0
            .iter()
            .map(|[a, b]| (a.2, b.2))
            .collect();
        (flip, 0.0, false, bands)
    };
    Some(ChartRegions {
        signs: (0..areas.len())
            .map(|k| if winds(k) { turn } else { hole(k) })
            .collect(),
        cells,
        sensed,
        bands,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    const P: f64 = std::f64::consts::TAU;

    /// A rim at height `y` running along `u` (`forward`) or against it: its
    /// walked area about `y_0 = 0` and the period it is closed across.
    fn rim(y: f64, forward: bool) -> (f64, Vector2) {
        let whole = if forward { -P } else { P };
        (whole * y, Vector2::new(whole, 0.0))
    }

    fn read(rims: &[(f64, Vector2)], periods: Vector2, flip: f64) -> Option<ChartRegions> {
        let (areas, windings): (Vec<f64>, Vec<Vector2>) = rims.iter().copied().unzip();
        chart_regions(&areas, &windings, periods, flip)
    }

    #[test]
    fn a_torus_band_names_the_strip_its_senses_bound_wherever_a_rim_is_stated() {
        let torus = Vector2::new(P, P);
        for shift in [-2.0, -1.0, 0.0, 1.0, 2.0] {
            let high = 1.2 + shift * P;
            let got = read(&[rim(0.3, true), rim(high, false)], torus, 1.0).unwrap();
            assert!(got.sensed);
            assert_eq!(got.bands, vec![(0, 1)]);
            // The strip as stated is `high - 0.3` periods' worth of cells
            // over; the face's is 0.9 high.
            assert_eq!(got.cells, -shift, "shift {shift}");
            // Turned, the face is the complement, one cell less the strip.
            let got = read(&[rim(0.3, true), rim(high, false)], torus, -1.0).unwrap();
            assert_eq!(got.cells, shift + 1.0, "turned, shift {shift}");
        }
    }

    #[test]
    fn rims_on_a_wall_pair_in_order_across_it() {
        let wall = Vector2::new(P, 0.0);
        let rims = [
            rim(2.0, true),
            rim(1.0, false),
            rim(0.0, true),
            rim(3.0, false),
        ];
        let got = read(&rims, wall, 1.0).unwrap();
        assert_eq!(got.bands, vec![(2, 1), (0, 3)]);
        assert!(!got.sensed);
        // Senses that do not alternate across the wall bound no bands.
        let rims = [
            rim(0.0, true),
            rim(1.0, true),
            rim(2.0, false),
            rim(3.0, false),
        ];
        assert_eq!(read(&rims, wall, 1.0), None);
    }

    #[test]
    fn a_strip_of_no_width_or_of_the_whole_cell_is_refused() {
        let torus = Vector2::new(P, P);
        assert_eq!(read(&[rim(0.3, true), rim(0.3, false)], torus, 1.0), None);
        assert_eq!(
            read(&[rim(0.3, true), rim(0.3 + P, false)], torus, 1.0),
            None
        );
    }
}
