//! Fitting the open band and the conic bands through their stations.

use super::*;

/// Two tenths of a micron in every unit: what the march's own stations
/// hold to, and what a marched band's edges are widened to say.
pub(crate) fn band_fit_target(tol: Tolerances) -> f64 {
    2e-4 / tol.scale()
}

/// Each station's exact normals along its arc, none at a pinched end.
type ArcNormals = Vec<Vec<Option<Vector>>>;

/// The widest turn a marched band's fitted normal may make from its exact
/// ball's at the stations: the band joins its hosts G1 within it.
const BAND_TURN_TARGET: f64 = 5e-5;

/// Widen an edge to at least `by`, its vertices with it, so no vertex is
/// held tighter than an edge meeting it. A non-finite `by` leaves it.
pub(super) fn widen_edge(model: &mut Model, edge: &Shape, by: f64) -> OgeomResult<()> {
    if !by.is_finite() {
        return Ok(());
    }
    let tol = model.tolerances();
    model.widen(edge, ogeom_core::Tolerance::new_in(by.max(0.0), tol)?)
}

/// The open band through each station's exact ball arc, fitted along the
/// stations: `u` runs across each arc from the first support's touch point
/// to the second's, `v` along the stations in their order. An end that is
/// `pinched` collapses its row to the first touch point.
///
/// Sampled finely across: the widest sections sweep well past a right
/// angle, and the knot refinement can only split spans that still hold
/// data.
pub(crate) fn fit_open_band(
    blend: &crate::march::MarchedBlend,
    radius: f64,
    pinched: [bool; 2],
    tol: Tolerances,
) -> OgeomResult<ogeom_geom::BSplineSurface> {
    fit_open_band_by(blend, Some(radius), pinched, tol)
}

/// [`fit_open_band`] at one radius, or with `radius` `None` at each
/// station's own: its centre's distance from its touch on the first host,
/// as a ball under a law seats.
pub(super) fn fit_open_band_by(
    blend: &crate::march::MarchedBlend,
    radius: Option<f64>,
    pinched: [bool; 2],
    tol: Tolerances,
) -> OgeomResult<ogeom_geom::BSplineSurface> {
    fit_open_band_to(blend, radius, pinched, band_fit_target(tol), tol)
}

fn fit_open_band_to(
    blend: &crate::march::MarchedBlend,
    radius: Option<f64>,
    pinched: [bool; 2],
    fit_target: f64,
    tol: Tolerances,
) -> OgeomResult<ogeom_geom::BSplineSurface> {
    let n = blend.len();
    let pole = |at: usize| (at == 0 && pinched[0]) || (at == n - 1 && pinched[1]);
    // Each station's exact arc at `across` points, with its normals (none
    // at a pinched end).
    let sections = |across: usize| -> OgeomResult<(Vec<Vec<Point>>, ArcNormals)> {
        let mut stations = Vec::with_capacity(n);
        let mut normals = Vec::with_capacity(n);
        for at in 0..n {
            if pole(at) {
                stations.push(vec![blend.touch_first[at]; across]);
                normals.push(vec![None; across]);
                continue;
            }
            let centre = blend.spine[at];
            let radius = radius.unwrap_or_else(|| blend.touch_first[at].distance(centre));
            let a = (blend.touch_first[at] - centre) / radius;
            let b = (blend.touch_second[at] - centre) / radius;
            let cross = a.cross(b);
            let m = cross.magnitude();
            if m <= tol.angular() {
                ogeom_bail!(
                    Construction,
                    "a blend section collapsed; the radius wedges rather than \
                     seats at station {at}"
                );
            }
            let axis = cross / m;
            let sweep = a.dot(b).clamp(-1.0, 1.0).acos();
            let mut row = Vec::with_capacity(across);
            let mut normal = Vec::with_capacity(across);
            for k in 0..across {
                #[allow(clippy::cast_precision_loss)]
                let theta = sweep * (k as f64) / ((across - 1) as f64);
                let dir = a * theta.cos() + axis.cross(a) * theta.sin();
                row.push(centre + dir * radius);
                normal.push(Some(dir));
            }
            stations.push(row);
            normals.push(normal);
        }
        Ok((stations, normals))
    };
    // How far the fitted surface tilts off the exact ball's normal at the
    // stations' points: across the arcs (its `u` derivative leaning off the
    // tangent plane) and along the band (its `v` derivative).
    let tilts = |surface: &ogeom_geom::BSplineSurface,
                 stations: &[Vec<Point>],
                 normals: &ArcNormals|
     -> OgeomResult<(f64, f64)> {
        use ogeom_geom::Surface as _;
        let (u_at, v_at) = ogeom_geom::fit::grid_parameters(stations, (true, true))?;
        let (mut across, mut along) = (0.0_f64, 0.0_f64);
        for (row, v) in normals.iter().zip(&v_at) {
            for (want, u) in row.iter().zip(&u_at) {
                let Some(want) = want else { continue };
                let (du, dv) = surface.d1_at(*u, *v, tol)?;
                let (mu, mv) = (du.magnitude(), dv.magnitude());
                if mu > tol.confusion() {
                    across = across.max((du.dot(*want) / mu).abs().min(1.0).asin());
                }
                if mv > tol.confusion() {
                    along = along.max((dv.dot(*want) / mv).abs().min(1.0).asin());
                }
            }
        }
        Ok((across, along))
    };
    // Each pass first at a quarter of the target: the two passes each hold
    // their share, but the assembled surface's honest error is measured
    // across both, and an open band lands near their sum where the closed
    // band's wrap absorbs it. The acceptance stays the caller's target.
    // Where the fit tilts off the ball's normal, that direction is refined:
    // across, sampled more finely as well, since an arc's end tangent,
    // where the band meets its host, is read from its points and is off by
    // the cube of their spacing; along, held tighter between the stations.
    let mut across = if fit_target < band_fit_target(tol) {
        33
    } else {
        17
    };
    let (mut aim_u, mut aim_v) = (fit_target * 0.25, fit_target * 0.25);
    let mut best: Option<(ogeom_geom::BSplineSurface, f64, f64)> = None;
    for _ in 0..4 {
        let (stations, normals) = sections(across)?;
        let fitted = ogeom_geom::fit::fit_surface_grid_chordal_by(
            &stations,
            3,
            (aim_u, aim_v),
            fit_target,
            tol,
        )?;
        let (tilt_u, tilt_v) = tilts(&fitted.curve, &stations, &normals)?;
        let turn = tilt_u.max(tilt_v);
        let met = fitted.error <= fit_target;
        let better = match &best {
            None => true,
            Some((_, error, t)) => met && (*error > fit_target || turn < *t),
        };
        if better {
            best = Some((fitted.curve, fitted.error, turn));
        }
        if met && turn <= BAND_TURN_TARGET {
            break;
        }
        if tilt_u > BAND_TURN_TARGET {
            across = (2 * across - 1).min(65);
            aim_u *= 0.1;
        }
        if tilt_v > BAND_TURN_TARGET {
            aim_v *= 0.1;
        }
    }
    let Some((surface, error, _)) = best else {
        ogeom_bail!(Construction, "a band has no fit");
    };
    if error > fit_target {
        ogeom_bail!(
            NotDone,
            "the blend surface reached {error} against a target of {fit_target}"
        );
    }
    Ok(surface)
}

/// The open ruled band through each station's chord from the first
/// support's touch to the second's, as [`fit_open_band`] fits the ball's
/// arcs, and held to the same target.
pub(crate) fn fit_open_ruled(
    blend: &crate::march::MarchedBlend,
    tol: Tolerances,
) -> OgeomResult<ogeom_geom::BSplineSurface> {
    const ACROSS_OPEN: usize = 17;
    let fit_target = band_fit_target(tol);
    let mut stations: Vec<Vec<Point>> = Vec::with_capacity(blend.len());
    for at in 0..blend.len() {
        let (a, b) = (blend.touch_first[at], blend.touch_second[at]);
        if a.distance(b) <= tol.confusion() {
            ogeom_bail!(Construction, "a bevel's section collapsed at station {at}");
        }
        stations.push(
            (0..ACROSS_OPEN)
                .map(|k| {
                    #[allow(clippy::cast_precision_loss)]
                    let s = (k as f64) / ((ACROSS_OPEN - 1) as f64);
                    a + (b - a) * s
                })
                .collect(),
        );
    }
    let fitted = ogeom_geom::fit::fit_surface_grid_chordal(&stations, 3, fit_target * 0.5, tol)?;
    if fitted.error > fit_target {
        ogeom_bail!(
            NotDone,
            "the bevel's surface reached {} against a target of {fit_target}",
            fitted.error
        );
    }
    Ok(fitted.curve)
}

/// Whether the band through `blend`'s conic sections holds the target
/// `aim`, closed round the loop where `loops`.
pub(crate) fn conic_fit_met(
    blend: &crate::march::MarchedBlend,
    hosts: [&SurfaceGeometry; 2],
    guide: &Curve,
    weight: ConicWeight,
    loops: bool,
    aim: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let sections = conic_sections(blend, hosts, guide, weight, tol)?;
    Ok(if loops {
        fit_closed_conic(&sections, aim, tol)?.0.met
    } else {
        fit_open_conic(&sections, false, tol).is_ok()
    })
}

/// The open band through each station's conic section, as
/// [`fit_open_ruled`] fits the chords, held to the same target.
///
/// Held to the position target alone, a polynomial fit of the conics may
/// still lean off them by far more than its distance, and a band meeting
/// another at a junction parts from it by that lean. With `in_angle`, where
/// the fitted slope across a station leaves the conic's own by more than
/// [`BAND_TURN_TARGET`], the band is refitted sampled more finely across
/// and with both passes held tighter: the slope along a station is not
/// read off one conic, and the end rows' is the fit's own. Each refit is
/// kept only while the lean falls; a pass fine enough to ring between
/// samples ends the search.
pub(super) fn fit_open_conic(
    sections: &[([Point; 3], f64)],
    in_angle: bool,
    tol: Tolerances,
) -> OgeomResult<ogeom_geom::BSplineSurface> {
    let fit_target = band_fit_target(tol);
    let aim = fit_target * 0.5 * CONIC_AIM;
    let stations = conic_stations(sections, ACROSS_CONIC, false);
    let fitted = ogeom_geom::fit::fit_surface_grid_chordal(&stations, 3, aim, tol)?;
    if fitted.error > fit_target {
        ogeom_bail!(
            NotDone,
            "the asymmetric round's surface reached {} against a target of {fit_target}",
            fitted.error
        );
    }
    if !in_angle {
        return Ok(fitted.curve);
    }
    let lean = conic_lean(&fitted.curve, sections, ACROSS_CONIC, tol)?;
    let mut best = (fitted.curve, lean);
    let (mut across, mut aim) = (ACROSS_CONIC, aim);
    while best.1 > BAND_TURN_TARGET && across < ACROSS_CONIC_FINEST {
        across = 2 * across - 1;
        aim *= 0.1;
        let stations = conic_stations(sections, across, false);
        let fitted = ogeom_geom::fit::fit_surface_grid_chordal_by(
            &stations,
            3,
            (aim, aim),
            fit_target,
            tol,
        )?;
        if fitted.error > fit_target {
            break;
        }
        let lean = conic_lean(&fitted.curve, sections, across, tol)?;
        if lean >= best.1 {
            break;
        }
        best = (fitted.curve, lean);
    }
    Ok(best.0)
}

/// The most samples [`fit_open_conic`] crosses a section with: two
/// refinements of [`ACROSS_CONIC`].
const ACROSS_CONIC_FINEST: usize = 4 * ACROSS_CONIC - 3;

/// The widest angle, over the stations' samples, by which `surface`'s
/// slope across a section leaves the slope of the exact conic there.
fn conic_lean(
    surface: &ogeom_geom::BSplineSurface,
    sections: &[([Point; 3], f64)],
    across: usize,
    tol: Tolerances,
) -> OgeomResult<f64> {
    use ogeom_geom::Surface as _;
    let samples = conic_samples(sections, across, false);
    let stations: Vec<Vec<Point>> = samples
        .iter()
        .map(|row| row.iter().map(|(q, _)| *q).collect())
        .collect();
    let (u_at, v_at) = ogeom_geom::fit::grid_parameters(&stations, (true, true))?;
    let mut worst = 0.0_f64;
    for (((p, w), row), v) in sections.iter().zip(&samples).zip(&v_at) {
        for ((_, t), u) in row.iter().zip(&u_at) {
            let want = conic_tangent(*p, *w, *t);
            let (du, _) = surface.d1_at(*u, *v, tol)?;
            let (mu, mw) = (du.magnitude(), want.magnitude());
            if mu > tol.confusion() && mw > tol.confusion() {
                let cos = du.dot(want) / (mu * mw);
                worst = worst.max(cos.clamp(-1.0, 1.0).acos());
            }
        }
    }
    Ok(worst)
}

/// The derivative of [`conic_point`] in `t`.
fn conic_tangent(p: [Point; 3], w: f64, t: f64) -> Vector {
    let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t);
    let (d0, d1, d2) = (-2.0 * (1.0 - t), 2.0 * w * (1.0 - 2.0 * t), 2.0 * t);
    let sum = b0 + b1 + b2;
    let dsum = d0 + d1 + d2;
    let at = (p[0].to_vector() * b0 + p[1].to_vector() * b1 + p[2].to_vector() * b2) / sum;
    let rate = p[0].to_vector() * d0 + p[1].to_vector() * d1 + p[2].to_vector() * d2;
    (rate - at * dsum) / sum
}

/// The closed band through each station's conic section round the loop,
/// fitted closed as the ball's arcs are: the fit and the rows across.
pub(super) fn fit_closed_conic(
    sections: &[([Point; 3], f64)],
    aim: f64,
    tol: Tolerances,
) -> OgeomResult<(
    ogeom_geom::fit::Fitted<ogeom_geom::BSplineSurface>,
    Vec<Vec<Point>>,
)> {
    let aim = aim * CONIC_AIM;
    let loops = conic_stations(sections, ACROSS_CONIC, true);
    let rows: Vec<Vec<Point>> = (0..ACROSS_CONIC)
        .map(|k| loops.iter().map(|station| station[k]).collect())
        .collect();
    let fitted = ogeom_geom::fit::fit_surface_grid_closed_v_chordal(&loops, 3, aim, tol)?;
    Ok((fitted, rows))
}
