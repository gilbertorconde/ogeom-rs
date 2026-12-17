//! Rounds and bevels in one request, closed as one corner where they meet.

use crate::{BlendSection, Chamfer, ChamferCorner, Overflow, RoundProfile};
use ogeom_algo::Built;
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_topo::{Model, Shape};

/// Round and bevel the edges of `solid` as `edges` says, in one request:
/// the construction of a [`BlendRequest`](crate::BlendRequest) of constant
/// sections of several kinds.
///
/// A request of rounds alone is [`rounds_with`](crate::fillet::rounds_with),
/// and one of bevels alone
/// [`bevels_overflow`](crate::chamfer_overflow::bevels_overflow) with
/// `corner`, exactly. Where both are asked, the bevels are cut first and
/// the rounds then, each kind in the order of its edges' nodes, so the
/// order of the request does not matter; at a vertex where only one kind
/// meets, that is what the kind's own construction builds.
///
/// Where a round meets a bevel at a vertex, the rounds meet what the
/// bevels left there, as the rounds' own construction on the bevelled
/// solid does: two features, as mainstream applications take them (ADR
/// 0001, section 13, question 3).
///
/// Where a blend reaches geometry other than its own two faces, the
/// behaviours of `overflow` that apply are:
///
/// - `blend_into_round`, for a request of rounds alone of one radius
///   (circular rounds, and two equal distances of the elliptical profile,
///   which are the circular round): the boss's foot of the rounds of one
///   radius, bent into the round it reaches. For bevels alone, the foot
///   bevel of the bevels' own construction; in a request mixing bevels and
///   rounds, the bevels take it as there.
/// - `trim_through`: this construction with no option set. With it off, a
///   result changing any face other than the edges' own and those at their
///   ends is refused by name.
///
/// Hold edge and the narrow passages are not built here, and neither is
/// blend into round for two different distances or a conic profile:
/// switching them on changes nothing and switching them off refuses
/// nothing. A request blend into round would take while it and trim
/// through are both off is refused by name.
///
/// # Errors
///
/// As the rounds' and the bevels' own constructions, and
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// an edge is asked twice, a section is a law, a round's edge does not come
/// through the bevels as one edge, or, by name, a blend reaches other
/// geometry and no behaviour that is on builds it.
pub(crate) fn mixed(
    model: &mut Model,
    solid: &Shape,
    edges: &[(Shape, BlendSection)],
    corner: ChamferCorner,
    overflow: Overflow,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let mut rounds: Vec<(Shape, f64)> = Vec::new();
    let mut bevels: Vec<(Shape, Chamfer)> = Vec::new();
    let mut asymmetric: Vec<crate::asym::Asymmetric> = Vec::new();
    // Each edge at its largest leg, which trim through measures its reach by.
    let mut sized: Vec<(Shape, f64)> = Vec::with_capacity(edges.len());
    for (k, (edge, blend)) in edges.iter().enumerate() {
        if edges[..k].iter().any(|(e, _)| e.is_same(edge)) {
            ogeom_bail!(Construction, "an edge is asked to be blended twice");
        }
        match blend {
            BlendSection::Round(r) => {
                sized.push((edge.clone(), *r));
                rounds.push((edge.clone(), *r));
            }
            BlendSection::Chamfer(c) => {
                sized.push((edge.clone(), crate::chamfer_overflow::longer_leg(c)));
                bevels.push((edge.clone(), c.clone()));
            }
            BlendSection::RoundLaw(_) | BlendSection::DistanceLaws { .. } => {
                ogeom_bail!(
                    Construction,
                    "a law with other blends in one request is not built"
                );
            }
            BlendSection::RoundDistances {
                face,
                on_face,
                on_other,
                profile,
            } => {
                sized.push((edge.clone(), on_face.max(*on_other)));
                // Equal distances, elliptical: the circular round, which
                // meets the request's other rounds and bevels as one.
                if *profile == RoundProfile::Elliptical && on_face == on_other {
                    let r = crate::asym::equal_round(model, solid, edge, face, *on_face, tol)?;
                    rounds.push((edge.clone(), r));
                } else {
                    asymmetric.push(crate::asym::Asymmetric {
                        edge: edge.clone(),
                        face: face.clone(),
                        on_face: *on_face,
                        on_other: *on_other,
                        profile: *profile,
                    });
                }
            }
        }
    }
    if bevels.is_empty()
        && asymmetric.is_empty()
        && let Some(&(_, radius)) = rounds.first()
        && rounds.iter().all(|&(_, r)| r == radius)
    {
        let shapes: Vec<Shape> = rounds.iter().map(|(e, _)| e.clone()).collect();
        if let Some(built) =
            crate::fillet::blend_into_round_step(model, solid, &shapes, radius, overflow, tol)?
        {
            return Ok(built);
        }
    }
    if rounds.is_empty() && asymmetric.is_empty() {
        return crate::chamfer_overflow::bevels_overflow(
            model, solid, &bevels, corner, overflow, tol,
        );
    }
    let held = rounds.clone();
    let built = blended_as_today(
        model,
        solid,
        rounds,
        bevels,
        &asymmetric,
        corner,
        overflow,
        tol,
    );
    crate::fillet::rounds_held_on_faces(model, solid, &held, &built, tol)?;
    crate::fillet::trimmed_through(model, solid, &sized, built, overflow, tol)
}

/// [`mixed`]'s construction of the parsed request, its bevels taking
/// `overflow` as [`bevels_overflow`](crate::chamfer_overflow::bevels_overflow)
/// does.
#[allow(
    clippy::too_many_arguments,
    reason = "the request's three kinds, the corner and the overflow"
)]
fn blended_as_today(
    model: &mut Model,
    solid: &Shape,
    rounds: Vec<(Shape, f64)>,
    bevels: Vec<(Shape, Chamfer)>,
    asymmetric: &[crate::asym::Asymmetric],
    corner: ChamferCorner,
    overflow: Overflow,
    tol: Tolerances,
) -> OgeomResult<Built> {
    // Rounds alone, of one radius and of their own distances: the blend
    // engine first, as one request.
    if !asymmetric.is_empty()
        && bevels.is_empty()
        && let Some(request) =
            crate::engine::Request::from_mixed_rounds(model, solid, &rounds, asymmetric, tol)?
        && let Some(built) = crate::engine::run(model, solid, &request, tol)?
    {
        return Ok(built);
    }
    if !asymmetric.is_empty()
        && !bevels.is_empty()
        && let Some(built) = bevels_apart_first(
            model, solid, &rounds, &bevels, asymmetric, corner, overflow, tol,
        )?
    {
        return Ok(built);
    }
    if !asymmetric.is_empty() {
        return crate::engine::mixed_asymmetric(
            model, solid, &rounds, &bevels, asymmetric, corner, tol,
        );
    }
    blend_symmetric(model, solid, rounds, bevels, corner, overflow, tol)
}

/// A request of asymmetric rounds whose bevels share no vertex with any
/// round: the bevels, then the rounds as a request of rounds alone on what
/// the bevels left (ADR 0001, section 13, question 3). So a corner of the
/// rounds closes as it does with no bevel in the request, a convex and a
/// concave band beside an edge left sharp included. `None` where a bevel
/// meets a round at a vertex, or a round's edge or named face does not
/// come through the bevels as one.
#[allow(
    clippy::too_many_arguments,
    reason = "the request's three kinds, the corner and the overflow"
)]
fn bevels_apart_first(
    model: &mut Model,
    solid: &Shape,
    rounds: &[(Shape, f64)],
    bevels: &[(Shape, Chamfer)],
    asymmetric: &[crate::asym::Asymmetric],
    corner: ChamferCorner,
    overflow: Overflow,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let ends = |model: &Model, edge: &Shape| -> OgeomResult<Vec<Shape>> {
        Ok(match ogeom_algo::edge_vertices(model, edge)? {
            Some((a, b)) => vec![a, b],
            None => Vec::new(),
        })
    };
    let mut at_rounds: Vec<Shape> = Vec::new();
    for edge in rounds
        .iter()
        .map(|(e, _)| e)
        .chain(asymmetric.iter().map(|a| &a.edge))
    {
        at_rounds.extend(ends(model, edge)?);
    }
    for (edge, _) in bevels {
        if ends(model, edge)?
            .iter()
            .any(|v| at_rounds.iter().any(|w| w.is_same(v)))
        {
            return Ok(None);
        }
    }
    let mut sorted = bevels.to_vec();
    sorted.sort_by_key(|(e, _)| e.node());
    let mut scratch = model.clone();
    let beveled = crate::chamfer_overflow::bevels_overflow(
        &mut scratch,
        solid,
        &sorted,
        corner,
        overflow,
        tol,
    )?;
    let one = |shape: &Shape| match beveled.history.trace(shape) {
        [one] => Some(one.clone()),
        _ => None,
    };
    let mut traced = Vec::with_capacity(rounds.len());
    for (edge, r) in rounds {
        let Some(edge) = one(edge) else {
            return Ok(None);
        };
        traced.push((edge, *r));
    }
    let mut traced_asym = Vec::with_capacity(asymmetric.len());
    for a in asymmetric {
        let (Some(edge), Some(face)) = (one(&a.edge), one(&a.face)) else {
            return Ok(None);
        };
        traced_asym.push(crate::asym::Asymmetric {
            edge,
            face,
            ..a.clone()
        });
    }
    let rounded = blended_as_today(
        &mut scratch,
        &beveled.shape,
        traced,
        Vec::new(),
        &traced_asym,
        corner,
        overflow,
        tol,
    )?;
    *model = scratch;
    Ok(Some(Built {
        shape: rounded.shape.clone(),
        history: beveled.history.then(&rounded.history),
    }))
}

/// [`mixed`] of the rounds and bevels of one radius each.
fn blend_symmetric(
    model: &mut Model,
    solid: &Shape,
    mut rounds: Vec<(Shape, f64)>,
    mut bevels: Vec<(Shape, Chamfer)>,
    corner: ChamferCorner,
    overflow: Overflow,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if rounds.is_empty() {
        return crate::chamfer_overflow::bevels_overflow(
            model, solid, &bevels, corner, overflow, tol,
        );
    }
    if bevels.is_empty() {
        return crate::fillet::rounds_with(model, solid, &rounds, tol);
    }
    rounds.sort_by_key(|(e, _)| e.node());
    bevels.sort_by_key(|(e, _)| e.node());
    // The bevels, then the rounds on what they leave (ADR 0001, section 13,
    // question 3): two features, whatever the request's order.
    let beveled =
        crate::chamfer_overflow::bevels_overflow(model, solid, &bevels, corner, overflow, tol)?;
    let mut traced: Vec<(Shape, f64)> = Vec::with_capacity(rounds.len());
    for (edge, r) in &rounds {
        let now = beveled.history.trace(edge);
        let [one] = now else {
            ogeom_bail!(
                Construction,
                "a round's edge does not come through the bevels as one edge"
            );
        };
        traced.push((one.clone(), *r));
    }
    let rounded = crate::fillet::rounds_with(model, &beveled.shape, &traced, tol)?;
    Ok(Built {
        shape: rounded.shape.clone(),
        history: beveled.history.then(&rounded.history),
    })
}
