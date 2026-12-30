//! The general path: seed, trace, fit.

use super::*;

/// The general path: seed, trace, fit.
pub(super) fn marched(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    windows: (Option<ParameterWindow>, Option<ParameterWindow>),
    options: IntersectOptions,
    tol: Tolerances,
) -> OgeomResult<SurfaceIntersection> {
    // Seeding and tracing walk the windowed views; everything after reads
    // the surfaces as given, whose chart the views share.
    let view_a = windows.0.and_then(|w| windowed(a, w, tol));
    let view_b = windows.1.and_then(|w| windowed(b, w, tol));
    let mut pole_reach = 0.0;
    let (mut out, mut contacts, touched) = loop {
        let (traced, touched) = branches_from_touches(
            view_a.as_ref().unwrap_or(a),
            view_b.as_ref().unwrap_or(b),
            options.marching,
            pole_reach,
            tol,
        )?;
        if traced.is_empty() && touched.is_empty() {
            return Ok(SurfaceIntersection::Apart);
        }
        let mut out = Vec::with_capacity(traced.len());
        let mut contacts: Vec<crate::march::Traced> = Vec::new();
        let mut again: Option<f64> = None;
        // A stretch of a border of either chart lying in the other surface
        // runs on that border, each point at the border's own parameter. It
        // was kept only where the surface leaves the other at an angle there,
        // which it is not asked again.
        let domains = (
            view_a.as_ref().unwrap_or(a).domain(),
            view_b.as_ref().unwrap_or(b).domain(),
        );
        let on_border = |params: &[(f64, f64)], ((u0, u1), (v0, v1)): ((f64, f64), (f64, f64))| {
            let Some(&(u, v)) = params.first() else {
                return false;
            };
            ((u == u0 || u == u1) && params.iter().all(|p| p.0 == u))
                || ((v == v0 || v == v1) && params.iter().all(|p| p.1 == v))
        };
        for (branch, crossing) in &traced {
            // A branch along which the two surfaces share their normal is a
            // tangency, not a crossing: the marcher's seeding cannot tell the
            // noise floor of a tangential valley from a genuine sign change, and
            // what it traces there is a stalled fragment of the valley, not a
            // section. The valley is still a curve, though, and the tangential
            // walker is the one that can follow it, so the fragment becomes a
            // seed rather than a discard, and what comes back is marked as
            // contact so nobody classifies by it. A branch leaving a touch
            // along an arm, where the section crosses itself, is a crossing
            // however shallow: near the touch no sample of it crosses
            // measurably, and the valley walker would follow some other curve
            // within its reach of both.
            let lying = on_border(&branch.on_a, domains.0) || on_border(&branch.on_b, domains.1);
            if !lying && !crossing && branch_is_tangential(a, b, branch, tol)? {
                if let Some(contact) = walk_contact(a, b, branch, &contacts, options.marching, tol)?
                {
                    contacts.push(contact);
                }
                continue;
            }
            if branch.stopped == crate::march::Stopped::RanOut {
                ogeom_bail!(
                    NotDone,
                    "a marched section ran out of its point budget before \
                 finishing; the seam is longer than the chord affords and \
                 fitting the truncation would state a curve that is not there"
                );
            }
            // A fit past its budget is still honest data: the error it reached
            // is carried on the record and every consumer widens by it: an
            // imported part's ragged pair can trace branches nothing fits, and
            // those sections fall outside every trim downstream. Only a trace
            // cut off by the point budget, refused above, states a curve that
            // is not there. (A boolean marching an *exact* pair whose image has
            // no closed form holds its own marched sections to a budget, in
            // its own fallback, where a miss is a miss.)
            let fitted = fitted_in_pieces(a, b, branch, options, tol)?;
            // Fitted whole past a pole of either chart within its stated
            // tolerance, the section passes through the pole as far as the fit
            // can say: the pair is traced again, cut there as within the chord.
            if pole_reach == 0.0 {
                for f in &fitted {
                    let stated = options.marching.chord + f.fit_error;
                    if crate::march::passes_a_pole(&f.curve.clone().into(), [a, b], stated, tol) {
                        again = Some(again.map_or(stated, |r: f64| r.max(stated)));
                    }
                }
            }
            for fitted in fitted {
                out.push(SectionCurve {
                    curve: fitted.curve.into(),
                    on_a: Some(fitted.on_a.into()),
                    on_b: Some(fitted.on_b.into()),
                    // The sum of the stated parts: the trace is within its chord of
                    // the truth, the fit within its error of the trace. Cut at a
                    // pole within a reach, the trace passes the pole up to that
                    // reach off the truth.
                    tolerance: (options.marching.chord + fitted.fit_error).max(pole_reach),
                    exact: false,
                    closed: fitted.closed,
                    tangential: false,
                });
            }
        }
        if let Some(reach) = again {
            pole_reach = reach;
            continue;
        }
        break (out, contacts, touched);
    };
    // The contacts walked through isolated touches, after those walked from
    // fragments, each kept unless it lies on one already.
    for walked in touched {
        let on_one = walked
            .points
            .get(walked.points.len() / 2)
            .is_some_and(|&p| on_one_already(p, &contacts, options.marching, tol));
        if !on_one {
            contacts.push(walked);
        }
    }
    for contact in &contacts {
        // A walk that ran out of its point budget folding back on itself
        // wandered a sheet where the two surfaces stay within the chord of
        // each other (two rounds of one radius on all but one axis), not a
        // contact curve: fitted, it states a curve that is not there, off
        // the trace by the sheet's size. It was kept above only so the
        // fragments on it are not walked again.
        if contact.stopped == crate::march::Stopped::RanOut && covers_an_area(&contact.points) {
            continue;
        }
        let fitted = approximate_branch(a, b, contact, options.tolerance, tol)?;
        out.push(SectionCurve {
            curve: fitted.curve.into(),
            on_a: Some(fitted.on_a.into()),
            on_b: Some(fitted.on_b.into()),
            tolerance: options.marching.chord + fitted.fit_error,
            exact: false,
            closed: fitted.closed,
            tangential: true,
        });
    }
    if out.is_empty() {
        return Ok(SurfaceIntersection::Apart);
    }
    Ok(SurfaceIntersection::Along(out))
}

/// A surface narrowed to a window of its parameters, or `None` where the
/// window leaves it whole: see [`intersect_surfaces_within`].
fn windowed(
    surface: &SurfaceGeometry,
    window: ParameterWindow,
    tol: Tolerances,
) -> Option<SurfaceGeometry> {
    let (du, dv) = surface.domain();
    let eps = tol.parametric();
    // The part of `want` inside `have`, or `None` where a periodic
    // direction's window spans a period. A periodic window may straddle the
    // seam: the trim holds the parameter inside the window and the basis
    // wraps it, so the walk reads the window in the face's own terms.
    let narrow = |want: (f64, f64), have: (f64, f64), periodic: bool| -> Option<(f64, f64)> {
        if periodic {
            return (want.1 - want.0 < have.1 - have.0 - eps).then_some(want);
        }
        Some((want.0.max(have.0), want.1.min(have.1)))
    };
    let finite = |w: (f64, f64)| w.0.is_finite() && w.1.is_finite() && w.1 > w.0;
    if !finite(window.0) || !finite(window.1) {
        return None;
    }
    let narrower = |got: (f64, f64), have: (f64, f64)| {
        got.1 - got.0 < have.1 - have.0 - eps || got.0 > have.0 + eps || got.1 < have.1 - eps
    };
    let u = narrow(window.0, du, surface.is_periodic_u()).filter(|&u| narrower(u, du));
    let v = narrow(window.1, dv, surface.is_periodic_v()).filter(|&v| narrower(v, dv));
    if u.is_some_and(|u| u.1 - u.0 <= eps) || v.is_some_and(|v| v.1 - v.0 <= eps) {
        return None;
    }
    // A drum's height narrows in its own terms, keeping the turn periodic
    // where the window cannot cut it: a trim does not wrap.
    let base: Option<SurfaceGeometry> = match (surface, v) {
        (SurfaceGeometry::Cylinder(c), Some(v)) => {
            ogeom_geom::CylinderSurface::new(c.cylinder(), v)
                .ok()
                .map(Into::into)
        }
        (SurfaceGeometry::Cone(c), Some(v)) => ogeom_geom::ConeSurface::new(c.cone(), v)
            .ok()
            .map(Into::into),
        _ => None,
    };
    let trim = |basis: SurfaceGeometry, u: (f64, f64), v: (f64, f64)| {
        ogeom_geom::TrimmedSurface::new(basis, u, v, tol)
            .ok()
            .map(Into::into)
    };
    match (base, u) {
        (Some(base), Some(u)) => {
            let v = base.domain().1;
            trim(base, u, v)
        }
        (Some(base), None) => Some(base),
        (None, _) => {
            // A periodic direction the window leaves whole would stop
            // wrapping under a trim.
            let wraps_u = surface.is_periodic_u() && u.is_none();
            let wraps_v = surface.is_periodic_v() && v.is_none();
            if (u.is_none() && v.is_none()) || wraps_u || wraps_v {
                return None;
            }
            trim(surface.clone(), u.unwrap_or(du), v.unwrap_or(dv))
        }
    }
}

/// A traced branch fitted, in pieces where whole it will not fit.
///
/// A trace winding several turns round a drum (a thread's flank meeting a
/// bore) is long and turns the same way throughout, and one fit of it can
/// run out of room and come back with an error of the drum's size. An open
/// branch whose fit misses by more than a hundred times its tolerance, or
/// strays farther from the trace than the finest step the marcher took
/// along it, is split at its middle sample and each half fitted the same
/// way, down to a floor of samples and depth; the pieces meet at the shared
/// sample. The marcher shortens its step where the section turns sharply
/// (round a neck a thousandth wide where a drill all but touches a torus),
/// and a fit missing by more than that step there wobbles across the neck.
/// A closed branch is split the same way, its two halves open and meeting
/// at both ends: a loop round a thin drum lying all but tangent inside a
/// wider one turns sharply at its tip, and fitted whole it can come back
/// off the trace by the drum's size. A fit that misses its tolerance by
/// less stands whole, its error stated: a caller takes one curve per branch
/// where it can, and a few microns do not warrant more. So does a branch no
/// split helps. Either is fitted again from the section filled in between
/// its samples where that brings it closer ([`filled_in`]).
fn fitted_in_pieces(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    branch: &crate::march::Traced,
    options: IntersectOptions,
    tol: Tolerances,
) -> OgeomResult<Vec<crate::approx::IntersectionCurve>> {
    const DEPTH: u32 = 6;
    const FLOOR: usize = 16;
    fn go(
        a: &SurfaceGeometry,
        b: &SurfaceGeometry,
        branch: &crate::march::Traced,
        options: IntersectOptions,
        depth: u32,
        tol: Tolerances,
    ) -> OgeomResult<Vec<crate::approx::IntersectionCurve>> {
        let tolerance = options.tolerance;
        let whole = approximate_branch(a, b, branch, tolerance, tol)?;
        // The finest step the marcher took between the branch's ends: the
        // first and last steps land on a patch edge or close the loop, and
        // their length says nothing of how sharply the section turns.
        let points = &branch.points;
        let inner = points.get(1..points.len().saturating_sub(1)).unwrap_or(&[]);
        let step = inner
            .windows(2)
            .map(|w| w[0].distance(w[1]))
            .fold(f64::INFINITY, f64::min);
        if whole.met
            || whole.fit_error <= step.min(tolerance * 1e2)
            || depth == 0
            || branch.points.len() < 2 * FLOOR
        {
            return Ok(vec![filled_in(a, b, branch, whole, options, tol)?]);
        }
        let middle = branch.points.len() / 2;
        // A half of a loop is open: it stops where the other half starts.
        let stopped = if branch.closed() {
            crate::march::Stopped::Stalled
        } else {
            branch.stopped
        };
        let half = |range: core::ops::RangeInclusive<usize>| crate::march::Traced {
            points: branch.points[range.clone()].to_vec(),
            on_a: branch.on_a[range.clone()].to_vec(),
            on_b: branch.on_b[range].to_vec(),
            stopped,
        };
        let mut pieces = go(a, b, &half(0..=middle), options, depth - 1, tol)?;
        pieces.extend(go(
            a,
            b,
            &half(middle..=branch.points.len() - 1),
            options,
            depth - 1,
            tol,
        )?);
        // Worse in pieces than whole (a trace that is noise, not length):
        // the whole stands.
        let worst = pieces.iter().map(|p| p.fit_error).fold(0.0_f64, f64::max);
        Ok(if worst < whole.fit_error {
            pieces
        } else {
            vec![whole]
        })
    }
    go(a, b, branch, options, DEPTH, tol)
}

/// A branch's fit, fitted again from the section filled in between its
/// samples where it misses its tolerance, the closer standing.
///
/// The marcher spaces its samples by how far a chord sags, which bounds the
/// polyline, not a cubic laid through it: on a short branch with a few
/// samples spread unevenly, the fit can pass every sample within its
/// tolerance and stray past it between two far apart, where nothing holds
/// it. Each round solves the section at the middle of every chord
/// ([`crate::march::with_middles`]) and fits again, while the fit misses
/// and each round brings it closer. Every fit's error is measured against
/// the surfaces' crossing as before: filling in states nothing it does not
/// measure.
fn filled_in(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    branch: &crate::march::Traced,
    whole: crate::approx::IntersectionCurve,
    options: IntersectOptions,
    tol: Tolerances,
) -> OgeomResult<crate::approx::IntersectionCurve> {
    let mut best = whole;
    let mut dense = branch.clone();
    while best.fit_error > options.tolerance {
        let marching = options.marching;
        let Some(more) = crate::march::with_middles(
            (a, b),
            &dense,
            (options.tolerance, marching.chord),
            marching.max_points,
            tol,
        ) else {
            break;
        };
        if more.points.len() == dense.points.len() {
            break;
        }
        match approximate_branch(a, b, &more, options.tolerance, tol) {
            Ok(again) if again.fit_error < best.fit_error => best = again,
            _ => break,
        }
        dense = more;
    }
    Ok(best)
}

/// Follow the contact a tangential fragment sits on, unless one already
/// traced covers it.
///
/// A tangential valley hands the crossing marcher several stalled fragments
/// (the seeds converge onto the contact from wherever they started and
/// wander there), so the fragments are candidates for *one* curve, not
/// several. A fragment whose middle already lies on a traced contact is one
/// of those repeats.
fn walk_contact(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    fragment: &crate::march::Traced,
    already: &[crate::march::Traced],
    marching: Marching,
    tol: Tolerances,
) -> OgeomResult<Option<crate::march::Traced>> {
    let middle = fragment.points.len() / 2;
    let Some(point) = fragment.points.get(middle).copied() else {
        return Ok(None);
    };
    if on_one_already(point, already, marching, tol) {
        return Ok(None);
    }
    let seed = crate::march::Contact {
        point,
        on_a: fragment.on_a[middle],
        on_b: fragment.on_b[middle],
    };
    // The walker refuses a seed that is not a contact; that refusal is an
    // answer, not a failure: the fragment simply had nothing to follow.
    // A walk that stalls where it started says the same thing in points:
    // too few to fit, so there is no contact curve to report here.
    Ok(trace_tangential(a, b, seed, marching, tol)
        .ok()
        .filter(|traced| traced.points.len() >= 4))
}

/// Whether a walk comes back within a step of where it has been, far
/// behind it along its own length, at most of its points. An open curve
/// does so only where it crosses itself or turns a loop no wider than a
/// step, at a few points; a walk that does so at most of them has gone
/// over an area: a sheet where two surfaces stay within the chord of each
/// other, which a walk would cover to its point budget.
fn covers_an_area(points: &[Point]) -> bool {
    let step = points
        .windows(2)
        .map(|w| w[0].distance(w[1]))
        .fold(0.0_f64, f64::max);
    if step <= 0.0 {
        return false;
    }
    let mut along = Vec::with_capacity(points.len());
    let mut run = 0.0;
    for (i, p) in points.iter().enumerate() {
        if i > 0 {
            run += points[i - 1].distance(*p);
        }
        along.push(run);
    }
    let cell = |p: &Point| {
        #[allow(
            clippy::cast_possible_truncation,
            reason = "a model coordinate over a step is far inside i64"
        )]
        let at = |x: f64| (x / step).floor() as i64;
        (at(p.x), at(p.y), at(p.z))
    };
    let mut seen: ogeom_core::FastMap<(i64, i64, i64), Vec<usize>> = ogeom_core::FastMap::default();
    let mut back = 0_usize;
    for (i, p) in points.iter().enumerate() {
        let (x, y, z) = cell(p);
        let came_back = (-1..=1).any(|dx| {
            (-1..=1).any(|dy| {
                (-1..=1).any(|dz| {
                    seen.get(&(x + dx, y + dy, z + dz)).is_some_and(|earlier| {
                        earlier.iter().any(|&j| {
                            along[i] - along[j] > 4.0 * step && points[j].distance(*p) <= step
                        })
                    })
                })
            })
        });
        if came_back {
            back += 1;
        }
        seen.entry((x, y, z)).or_default().push(i);
    }
    back * 2 > points.len()
}

/// Whether `point` lies on a contact of `already`: traced points sit a
/// step apart, so "on this curve" allows half a step of gap to the
/// nearest sample plus the chord budget.
fn on_one_already(
    point: Point,
    already: &[crate::march::Traced],
    marching: Marching,
    tol: Tolerances,
) -> bool {
    already.iter().any(|traced| {
        let spacing = traced
            .points
            .windows(2)
            .map(|w| w[0].distance(w[1]))
            .fold(0.0f64, f64::max);
        let near = traced
            .points
            .iter()
            .map(|p| p.distance(point))
            .fold(f64::INFINITY, f64::min);
        near <= spacing.mul_add(0.5, marching.chord.max(tol.confusion()))
    })
}

/// Whether a traced branch runs along a tangency of the two surfaces:
/// their normals parallel, sampled along its length. A sample where
/// either surface has no normal is passed over: on a surface that is its
/// own geometry, where its tangents collapse as
/// [`ogeom_geom::tangents_collapse`] says, so a torus a millimetre across
/// has its normals as a larger one does; on a patch, an offset or a sweep
/// of a spline, where their cross product is within the confusion
/// distance.
fn branch_is_tangential(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    branch: &crate::march::Traced,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Surface as _;
    let count = branch.points.len();
    if count == 0 {
        return Ok(true);
    }
    let (own_a, own_b) = (exact_surface(a), exact_surface(b));
    let exact = own_a && own_b;
    for k in 0..5 {
        let i = ((k * (count - 1)) / 4).min(count - 1);
        let (ua, va) = branch.on_a[i];
        let (ub, vb) = branch.on_b[i];
        let (dau, dav) = a.d1_at(ua, va, tol)?;
        let (dbu, dbv) = b.d1_at(ub, vb, tol)?;
        let na = dau.cross(dav);
        let nb = dbu.cross(dbv);
        let (ma, mb) = (na.magnitude(), nb.magnitude());
        let collapse = |own: bool, du, dv, m: f64| {
            if own {
                ogeom_geom::tangents_collapse(du, dv, tol)
            } else {
                m <= tol.confusion()
            }
        };
        if collapse(own_a, dau, dav, ma) || collapse(own_b, dbu, dbv, mb) {
            continue;
        }
        // The threshold carries the fitted world: a blend surface within a
        // fit tolerance of true tangency crosses its host at an angle that
        // grows as the square root of that tolerance, and calling such a
        // graze transversal splits faces along slivers no classifier can
        // hold. Genuinely transversal analytic pairs meeting under two
        // degrees are the pathology, not the rule.
        if na.cross(nb).magnitude() / (ma * mb) > TANGENTIAL_SINE {
            return Ok(false);
        }
        // Two surfaces that are their own geometry hold no fit to graze
        // within: under the threshold they are tangent only where they do
        // not measurably cross.
        let at = crate::march::Contact {
            point: branch.points[i],
            on_a: (ua, va),
            on_b: (ub, vb),
        };
        if exact && crate::march::crosses_measurably(a, b, at, tol) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether a surface is its own geometry rather than what may be a fit of
/// another: an analytic surface, or one swept from an analytic curve. A
/// patch, an offset, or a sweep of a spline may be a fit, tangent to its
/// neighbours only to within it.
fn exact_surface(surface: &SurfaceGeometry) -> bool {
    fn exact_curve(curve: &Curve) -> bool {
        match curve {
            Curve::Line(_)
            | Curve::Circle(_)
            | Curve::Ellipse(_)
            | Curve::Hyperbola(_)
            | Curve::Parabola(_)
            | Curve::Helix(_) => true,
            Curve::Trimmed(t) => exact_curve(t.basis()),
            _ => false,
        }
    }
    match surface {
        SurfaceGeometry::Plane(_)
        | SurfaceGeometry::Cylinder(_)
        | SurfaceGeometry::Cone(_)
        | SurfaceGeometry::Sphere(_)
        | SurfaceGeometry::Torus(_) => true,
        SurfaceGeometry::Extrusion(e) => exact_curve(e.curve()),
        SurfaceGeometry::Revolution(r) => exact_curve(r.curve()),
        SurfaceGeometry::Trimmed(t) => exact_surface(t.basis()),
        _ => false,
    }
}
