//! Whether two surfaces the closed forms decline are one surface, measured.

use super::*;

/// Whether two surfaces are one surface wherever they overlap, measured to
/// `reach`.
///
/// The closed forms answer this for the pairs they know. Where there is no
/// closed form it does not stop being a fair question (two patches restated
/// from one plane are the same surface, and nothing in their control points
/// says so), but it stops being answerable exactly, so it is measured, and
/// only for the pairs the analytic layer has declined.
///
/// Sampled on the *smaller* window, because the answer is about the region
/// the two share and a stated window is not that region: a plane's own
/// extends for a billion units either way, and a grid over it samples
/// nothing. A sample whose foot lands on the rim of the other is skipped
/// rather than counted against: the other patch simply does not reach that
/// far, and a distance measured to its rim is about the window, not the
/// surface.
///
/// The samples that agree must spread over an area, not lie along one
/// line of either chart: samples along one curve prove only that the curve
/// lies in both surfaces, as a wall's border does in the plane it leaves.
/// Where they do lie along one line, each is stepped off it in the sampled
/// chart, by half a grid step and then by halves of that until its foot
/// lands inside the other's window; one such sample must agree, and none
/// may stand off.
///
/// One-sided by construction: a pair that crosses puts interior samples well
/// off the other, so it cannot pass, and a pair this cannot resolve is
/// marched.
pub(super) fn surfaces_coincide(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    reach: f64,
    tol: Tolerances,
) -> bool {
    /// Samples per direction over the window, and how many must land inside
    /// the other before agreement means anything.
    const GRID: i32 = 6;
    const EVIDENCE: usize = 4;
    /// How many times a step off a line of samples is halved looking for
    /// the other's window: down to a millionth of a grid step.
    const HALVINGS: u32 = 20;

    let span = |s: &SurfaceGeometry| -> f64 {
        let ((ua, ub), (va, vb)) = s.domain();
        (ub - ua).abs().max((vb - va).abs())
    };
    let (sampled, against) = if span(a) <= span(b) { (a, b) } else { (b, a) };
    let ((ua, ub), (va, vb)) = sampled.domain();
    if !(ua.is_finite() && ub.is_finite() && va.is_finite() && vb.is_finite()) {
        return false;
    }
    let ((wu0, wu1), (wv0, wv1)) = against.domain();
    // A twentieth of the window in from each rim: enough that a foot the
    // search pinned to the rim is not read as one the surface truly reaches.
    let (mu, mv) = ((wu1 - wu0) * 0.05, (wv1 - wv0) * 0.05);
    let (du, dv) = ((ub - ua) / f64::from(GRID), (vb - va) / f64::from(GRID));

    // The foot on the other of the sample at `(u, v)`: `Some(None)` where it
    // lands on the window's rim, `None` where the sample stands off the
    // other or cannot be measured.
    let measure = |u: f64, v: f64| -> Option<Option<(f64, f64)>> {
        let p = sampled.point_at(u, v, tol).ok()?;
        let foot = ogeom_geom::project_on_surface(against, p, 16, tol).ok()?;
        let (fu, fv) = foot.parameters;
        if fu <= wu0 + mu || fu >= wu1 - mu || fv <= wv0 + mv || fv >= wv1 - mv {
            return Some(None);
        }
        (foot.distance <= reach).then_some(Some(foot.parameters))
    };
    let mut agreeing: Vec<((i32, i32), (f64, f64))> = Vec::new();
    for i in 0..=GRID {
        for j in 0..=GRID {
            let (u, v) = (du.mul_add(f64::from(i), ua), dv.mul_add(f64::from(j), va));
            match measure(u, v) {
                None => return false,
                Some(None) => {}
                Some(Some(foot)) => agreeing.push(((i, j), foot)),
            }
        }
    }
    if agreeing.len() < EVIDENCE {
        return false;
    }

    // Along one line of the sampled grid, exactly; and of the other's
    // chart, to the parametric confusion of the feet's spread.
    let (first, _) = agreeing[0];
    let lined_up = agreeing
        .iter()
        .find(|(at, _)| *at != first)
        .map(|&(at, _)| (at.0 - first.0, at.1 - first.1))
        .filter(|&(di, dj)| {
            agreeing
                .iter()
                .all(|&((i, j), _)| di * (j - first.1) == dj * (i - first.0))
        });
    let feet_lined_up = {
        let mut far = (agreeing[0].1, agreeing[0].1, 0.0_f64);
        for (x, (_, p)) in agreeing.iter().enumerate() {
            for (_, q) in &agreeing[x + 1..] {
                let d = (q.0 - p.0).hypot(q.1 - p.1);
                if d > far.2 {
                    far = (*p, *q, d);
                }
            }
        }
        let (p, q, d) = far;
        agreeing.iter().all(|(_, r)| {
            ((q.0 - p.0) * (r.1 - p.1) - (q.1 - p.1) * (r.0 - p.0)).abs()
                <= tol.parametric() * d * d
        })
    };
    if lined_up.is_none() && !feet_lined_up {
        return true;
    }

    // Off the line: across it in the sampled chart, or either way where only
    // the feet line up.
    let across: &[(f64, f64)] = match lined_up {
        Some((0, _)) => &[(1.0, 0.0)],
        Some(_) => &[(0.0, 1.0)],
        None => &[(1.0, 0.0), (0.0, 1.0)],
    };
    let mut spread = false;
    for &((i, j), _) in &agreeing {
        for &(ku, kv) in across {
            for sign in [-1.0, 1.0] {
                let mut h = 0.5 * sign;
                for _ in 0..HALVINGS {
                    let (u, v) = (
                        du.mul_add(ku.mul_add(h, f64::from(i)), ua),
                        dv.mul_add(kv.mul_add(h, f64::from(j)), va),
                    );
                    if !(ua..=ub).contains(&u) || !(va..=vb).contains(&v) {
                        break;
                    }
                    match measure(u, v) {
                        None => return false,
                        Some(None) => h *= 0.5,
                        Some(Some(_)) => {
                            spread = true;
                            break;
                        }
                    }
                }
            }
        }
    }
    spread
}
