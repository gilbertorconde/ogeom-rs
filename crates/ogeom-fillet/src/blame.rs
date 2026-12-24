//! Refusals of a blend request that name the request's edges they
//! concern, and builds of what of a request can be built.

use crate::support::Blamed;
use crate::{Chamfer, Overflow};
use ogeom_algo::Built;
use ogeom_core::{OgeomError, OgeomResult, Tolerances};
use ogeom_topo::{Model, Shape, ShapeType, TShapeId};

/// A blend request's refusal, naming the edges of the request it concerns.
///
/// Every index is into the request's edge list, in the order the edges
/// were added, chains flattened into their edges.
///
/// What [`edges`](Self::edges) and [`culprits`](Self::culprits) hold
/// depends on the call that refused:
///
/// | Refused by | `edges` | `culprits` |
/// |---|---|---|
/// | [`BlendRequest::build_checked`](crate::BlendRequest::build_checked) | the removal set: every edge the request read in order leaves out, in request order, so that the request without them builds | the edges the error describes (below), in request order |
/// | [`BlendRequest::build_partial`](crate::BlendRequest::build_partial), each refusal | the edge refused, then the edges it collides with | the same edges, in request order |
///
/// The edges the error describes, by refusal kind:
///
/// - **A ball that does not sit on its faces**: that edge alone.
/// - **Two bands overlapping across a face they share**: the two edges
///   whose bands overlap.
/// - **A round the build refuses after those checks**: the first edge
///   whose prefix of the request does not build, then, where that edge
///   builds alone, the edges before it sharing a vertex or a face with it.
///   Under overflow options other than the default the checks are not read
///   (a request they refuse may build with another behaviour), and every
///   round refusal is read this way, each prefix built with the request's
///   corner and overflow.
/// - **A bevel**: the spec whose wedge is refused (an edge not of the
///   solid, a bevel cutting below a floor), or every spec where the bevels
///   are declined together; under options other than the default facet
///   corner and overflow, read by prefix as a round is.
///
/// For a request whose refusals both name edges, the overlap of a top and
/// a bottom edge of a thin plate, say, `edges` may name the edges whose
/// removal lets the rest build (the uprights between them) while
/// `culprits` names the overlapping pair. Both are empty where the refusal
/// is no edge's: a request of no edges, a cancelled one, and a combination
/// the request refuses by name before building.
///
/// Marked `#[non_exhaustive]`: a refusal is read, not built, outside this
/// crate.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct BlendRefusal {
    /// The edges the refusal names, as the table above reads them for the
    /// call that refused.
    pub edges: Vec<usize>,
    /// The edges the error describes, in request order, as the list above
    /// reads them.
    pub culprits: Vec<usize>,
    /// Why.
    pub error: OgeomError,
}

impl BlendRefusal {
    /// A refusal naming `edges`, which are also its culprits.
    fn named(edges: Vec<usize>, error: OgeomError) -> Self {
        Self {
            culprits: in_request_order(&edges),
            edges,
            error,
        }
    }

    /// A refusal that is no edge's.
    pub(crate) const fn whole(error: OgeomError) -> Self {
        Self {
            edges: Vec::new(),
            culprits: Vec::new(),
            error,
        }
    }
}

/// `edges` sorted, each once.
fn in_request_order(edges: &[usize]) -> Vec<usize> {
    let mut sorted = edges.to_vec();
    sorted.sort_unstable();
    sorted.dedup();
    sorted
}

impl core::fmt::Display for BlendRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "edges {:?} of the request: {}", self.edges, self.error)
    }
}

impl std::error::Error for BlendRefusal {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.error)
    }
}

/// [`rounds_corner`](crate::fillet::rounds_corner), its
/// refusal naming every edge of `edges` it refuses, by their indices there: the
/// reading of a [`BlendRequest`](crate::BlendRequest) of rounds of one radius
/// by [`build_checked`](crate::BlendRequest::build_checked).
///
/// On success exactly the same [`Built`] as
/// [`rounds_corner`](crate::fillet::rounds_corner).
/// Refused, the request is read in order, each set built on a copy of the
/// model with the same `corner` and `overflow`: an edge joins the
/// accepted edges where they build with it, and is refused where they do
/// not. [`BlendRefusal::edges`] lists the refused edges in request order,
/// so that the request without them builds with the same options, and
/// [`BlendRefusal::error`] is the request's own refusal. Under overflow
/// options no check of the default reading refuses an edge unbuilt: a
/// request it refuses may build with another behaviour, so every reading
/// is a build (ADR 0001, amendment "checked blends under overflow").
///
/// Where two edges are refused only together, the later in the request is
/// named: reorder the request to keep another.
///
/// # Errors
///
/// As [`rounds_corner`](crate::fillet::rounds_corner),
/// in a [`BlendRefusal`]; its `edges` empty where cancelled or where
/// `edges` is empty.
pub(crate) fn rounds_checked(
    model: &mut Model,
    solid: &Shape,
    edges: &[Shape],
    radius: f64,
    corner: crate::FilletCorner,
    overflow: crate::Overflow,
    tol: Tolerances,
) -> Result<Built, BlendRefusal> {
    let error =
        match crate::fillet::rounds_corner(model, solid, edges, radius, corner, overflow, tol) {
            Ok(built) => return Ok(built),
            Err(error) => error,
        };
    let build = |model: &mut Model, set: &[usize]| {
        let picked: Vec<Shape> = set.iter().map(|&i| edges[i].clone()).collect();
        crate::fillet::probing(|| {
            crate::engine::or_aside(
                model,
                solid,
                &picked,
                |model| {
                    crate::fillet::rounds_corner(
                        model, solid, &picked, radius, corner, overflow, tol,
                    )
                },
                &mut |model, copy, images| {
                    let Some(on) = picked
                        .iter()
                        .map(|e| images.of(e))
                        .collect::<Option<Vec<_>>>()
                    else {
                        return Ok(None);
                    };
                    crate::fillet::rounds_corner(model, copy, &on, radius, corner, overflow, tol)
                        .map(Some)
                },
                tol,
            )
        })
    };
    let removal = refused_in_order(model, solid, edges, error, build);
    if removal.edges.is_empty() {
        return Err(removal);
    }
    let checks = overflow == Overflow::default();
    let named = rounds_named(
        model,
        solid,
        edges,
        radius,
        checks,
        removal.error.clone(),
        build,
        tol,
    );
    Err(with_culprits(removal, named))
}

/// [`bevels_overflow`](crate::chamfer_overflow::bevels_overflow), its refusal
/// naming every spec it refuses, by their indices in `specs`, read as
/// [`rounds_checked`] reads a round's: each set built
/// with the same `corner` and `overflow`, the refused specs listed in request
/// order so that the request without them builds. Covers both corners,
/// [`ChamferCorner::Point`](crate::ChamferCorner::Point) as well as
/// [`ChamferCorner::Facet`](crate::ChamferCorner::Facet): the reading of a
/// [`BlendRequest`](crate::BlendRequest) of bevels alone by
/// [`build_checked`](crate::BlendRequest::build_checked).
///
/// On success exactly the same [`Built`] as
/// [`bevels_overflow`](crate::chamfer_overflow::bevels_overflow).
///
/// # Errors
///
/// As [`bevels_overflow`](crate::chamfer_overflow::bevels_overflow), in a
/// [`BlendRefusal`]; its `edges` empty where cancelled or where `specs` is
/// empty.
pub(crate) fn bevels_checked(
    model: &mut Model,
    solid: &Shape,
    specs: &[(Shape, Chamfer)],
    corner: crate::ChamferCorner,
    overflow: crate::Overflow,
    tol: Tolerances,
) -> Result<Built, BlendRefusal> {
    let bevelled = |model: &mut Model, specs: &[(Shape, Chamfer)]| {
        crate::chamfer_overflow::bevels_overflow(model, solid, specs, corner, overflow, tol)
    };
    let error = match bevelled(model, specs) {
        Ok(built) => return Ok(built),
        Err(error) => error,
    };
    let edges: Vec<Shape> = specs.iter().map(|(edge, _)| edge.clone()).collect();
    let build = |model: &mut Model, set: &[usize]| {
        let picked: Vec<(Shape, Chamfer)> = set.iter().map(|&i| specs[i].clone()).collect();
        bevels_or_aside(
            model,
            solid,
            &picked,
            |model, solid, picked| {
                crate::chamfer_overflow::bevels_overflow(
                    model, solid, picked, corner, overflow, tol,
                )
            },
            tol,
        )
    };
    let removal = refused_in_order(model, solid, &edges, error, build);
    if removal.edges.is_empty() {
        return Err(removal);
    }
    let error = removal.error.clone();
    let named = if corner == crate::ChamferCorner::Facet && overflow == Overflow::default() {
        match crate::chamfer::chamfer_edges_blamed(&mut model.clone(), solid, specs, tol) {
            Err(Blamed { error, .. }) if matches!(error, OgeomError::Cancelled) => {
                BlendRefusal::whole(error)
            }
            Err(Blamed { edges: named, .. }) if !named.is_empty() => {
                BlendRefusal::named(named, error)
            }
            _ => first_failing_prefix(model, solid, &edges, error, build),
        }
    } else {
        first_failing_prefix(model, solid, &edges, error, build)
    };
    Err(with_culprits(removal, named))
}

/// Round what of a request can be rounded, leaving the rest sharp: the reading
/// of a [`BlendRequest`](crate::BlendRequest) of rounds of one radius by
/// [`build_partial`](crate::BlendRequest::build_partial).
///
/// The edges are taken in request order; an edge joins the built set when
/// [`rounds`](crate::fillet::rounds) builds it together with the edges
/// accepted so far, corners, junctions and meetings between them as a
/// full call builds them; an edge that does not is left sharp and
/// reported, naming it, then the accepted edges the request's check finds
/// it collides with, or, refused by the build, the accepted edges sharing
/// a vertex or a face with it. Each attempt is built on a copy of the
/// model, and the model then becomes the copy holding the last attempt
/// that built: the [`Built`] is [`rounds`](crate::fillet::rounds) on
/// exactly the accepted edges, and its history says nothing of the
/// refused ones. An edge the request's check refuses together with the
/// accepted ones is refused without building.
///
/// # Errors
///
/// As [`rounds`](crate::fillet::rounds) where no edge is accepted (the
/// first edge's refusal), and [`OgeomError::Cancelled`] when cancelled.
pub(crate) fn rounds_partial(
    model: &mut Model,
    solid: &Shape,
    edges: &[Shape],
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<(Built, Vec<BlendRefusal>)> {
    let pick = |set: &[usize]| -> Vec<Shape> { set.iter().map(|&i| edges[i].clone()).collect() };
    partial(
        model,
        solid,
        edges,
        |model, set| {
            crate::fillet::probing(|| {
                crate::fillet::rounds(model, solid, &pick(set), radius, Overflow::default(), tol)
            })
        },
        |model, set| {
            if set.len() < 2 {
                return None;
            }
            match crate::engine::request_fits(
                model,
                solid,
                &pick(set),
                &vec![radius; set.len()],
                tol,
            ) {
                Err(Blamed { edges, error }) if !edges.is_empty() => {
                    Some((edges.iter().map(|&i| set[i]).collect(), error))
                }
                _ => None,
            }
        },
    )
}

/// Bevel what of a request can be bevelled, leaving the rest sharp, as
/// [`rounds_partial`] rounds: the specs taken in request order, each
/// joining the built set when [`bevels`](crate::chamfer::bevels)
/// builds it with the specs accepted so far, a refused spec reported with the
/// accepted specs whose edges share a vertex or a face with its edge: the
/// reading of a [`BlendRequest`](crate::BlendRequest) of bevels alone by
/// [`build_partial`](crate::BlendRequest::build_partial).
///
/// # Errors
///
/// As [`bevels`](crate::chamfer::bevels) where no spec is
/// accepted, and [`OgeomError::Cancelled`] when cancelled.
pub(crate) fn bevels_partial(
    model: &mut Model,
    solid: &Shape,
    specs: &[(Shape, Chamfer)],
    tol: Tolerances,
) -> OgeomResult<(Built, Vec<BlendRefusal>)> {
    let edges: Vec<Shape> = specs.iter().map(|(edge, _)| edge.clone()).collect();
    partial(
        model,
        solid,
        &edges,
        |model, set| {
            let picked: Vec<(Shape, Chamfer)> = set.iter().map(|&i| specs[i].clone()).collect();
            bevels_or_aside(
                model,
                solid,
                &picked,
                |model, solid, picked| crate::chamfer::bevels(model, solid, picked, tol),
                tol,
            )
        },
        |_, _| None,
    )
}

/// `bevel` of `specs` on `solid`, or, refused, on the copy with the
/// features none of their edges stands on set aside
/// ([`crate::engine::or_aside`]), as the request's own build reads it.
fn bevels_or_aside(
    model: &mut Model,
    solid: &Shape,
    specs: &[(Shape, Chamfer)],
    bevel: impl Fn(&mut Model, &Shape, &[(Shape, Chamfer)]) -> OgeomResult<Built>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let edges: Vec<Shape> = specs.iter().map(|(edge, _)| edge.clone()).collect();
    crate::engine::or_aside(
        model,
        solid,
        &edges,
        |model| bevel(model, solid, specs),
        &mut |model, copy, images| {
            let on = |s: &Shape| images.of(s);
            let Some(mapped) = specs
                .iter()
                .map(|(edge, spec)| Some((on(edge)?, spec.on(on)?)))
                .collect::<Option<Vec<_>>>()
            else {
                return Ok(None);
            };
            bevel(model, copy, &mapped).map(Some)
        },
        tol,
    )
}

/// The vertices and faces of `solid` each of `edges` touches.
fn touches(
    model: &Model,
    solid: &Shape,
    edges: &[Shape],
) -> OgeomResult<Vec<(Vec<TShapeId>, Vec<TShapeId>)>> {
    edges
        .iter()
        .map(|edge| {
            let ends = ogeom_algo::edge_vertices(model, edge)?
                .map(|(a, b)| vec![a.node(), b.node()])
                .unwrap_or_default();
            let faces = ogeom_topo::ancestors_of(model, solid, edge, ShapeType::Face)?
                .iter()
                .map(Shape::node)
                .collect();
            Ok((ends, faces))
        })
        .collect()
}

/// Whether two edges, as [`touches`] reads them, share a vertex or a face.
fn meet(a: &(Vec<TShapeId>, Vec<TShapeId>), b: &(Vec<TShapeId>, Vec<TShapeId>)) -> bool {
    a.0.iter().any(|v| b.0.contains(v)) || a.1.iter().any(|f| b.1.contains(f))
}

/// The refusal of a request whose check passed and whose build did not:
/// the first edge whose prefix of the request does not build, each on a
/// copy of the model, then, where that edge builds alone, the edges
/// before it it meets. The whole request, which did not build, is the last
/// prefix.
fn first_failing_prefix(
    model: &Model,
    solid: &Shape,
    edges: &[Shape],
    error: OgeomError,
    build: impl Fn(&mut Model, &[usize]) -> OgeomResult<Built>,
) -> BlendRefusal {
    let refusal = |edges: Vec<usize>, error: OgeomError| BlendRefusal::named(edges, error);
    let n = edges.len();
    let mut culprit = (n - 1, error);
    for k in 0..n - 1 {
        let prefix: Vec<usize> = (0..=k).collect();
        match build(&mut model.clone(), &prefix) {
            Ok(_) => {}
            Err(e @ OgeomError::Cancelled) => return refusal(Vec::new(), e),
            Err(e) => {
                culprit = (k, e);
                break;
            }
        }
    }
    let (k, error) = culprit;
    let mut named = vec![k];
    match build(&mut model.clone(), &[k]) {
        Err(e @ OgeomError::Cancelled) => return refusal(Vec::new(), e),
        Err(_) => {}
        Ok(_) => {
            if let Ok(touched) = touches(model, solid, edges) {
                named.extend((0..k).filter(|&j| meet(&touched[k], &touched[j])));
            }
        }
    }
    refusal(named, error)
}

/// What [`rounds_partial`] and [`bevels_partial`] share:
/// `build` on a set of the request's indices, and `check`, the request's
/// check on a set, refusing it before any build where it names edges. The
/// whole request is tried first, and where it builds nothing is refused.
fn partial(
    model: &mut Model,
    solid: &Shape,
    edges: &[Shape],
    build: impl Fn(&mut Model, &[usize]) -> OgeomResult<Built>,
    check: impl Fn(&Model, &[usize]) -> Option<(Vec<usize>, OgeomError)>,
) -> OgeomResult<(Built, Vec<BlendRefusal>)> {
    let all: Vec<usize> = (0..edges.len()).collect();
    if check(model, &all).is_none() {
        let mut trial = model.clone();
        match build(&mut trial, &all) {
            Ok(built) => {
                *model = trial;
                return Ok((built, Vec::new()));
            }
            Err(e @ OgeomError::Cancelled) => return Err(e),
            Err(_) => {}
        }
    }
    let (last, refused) = in_order(model, solid, edges, build, check)?;
    let Some((built_model, built)) = last else {
        return Err(match refused.into_iter().next() {
            Some(first) => first.error,
            None => ogeom_core::ogeom_err!(Construction, "a request of no edges blends nothing"),
        });
    };
    *model = built_model;
    Ok((built, refused))
}

/// The request's edges taken in order, each joining the accepted set
/// where `check` passes the set with it and `build` builds that set on a
/// copy of `model`; each refused edge reported, naming it, then the edges
/// `check` names with it or, refused by the build, the accepted edges it
/// meets. With the model holding the last set that built and its result,
/// or `None` where no edge was accepted.
///
/// # Errors
///
/// [`OgeomError::Cancelled`] when cancelled, and as reading the edges'
/// vertices and faces.
#[allow(
    clippy::type_complexity,
    reason = "the accepted build, then the refusals; used by two callers only"
)]
fn in_order(
    model: &Model,
    solid: &Shape,
    edges: &[Shape],
    build: impl Fn(&mut Model, &[usize]) -> OgeomResult<Built>,
    check: impl Fn(&Model, &[usize]) -> Option<(Vec<usize>, OgeomError)>,
) -> OgeomResult<(Option<(Model, Built)>, Vec<BlendRefusal>)> {
    let touched = touches(model, solid, edges)?;
    let mut accepted: Vec<usize> = Vec::new();
    let mut refused: Vec<BlendRefusal> = Vec::new();
    let mut last: Option<(Model, Built)> = None;
    for k in 0..edges.len() {
        let mut set = accepted.clone();
        set.push(k);
        if let Some((named, error)) = check(model, &set) {
            // The edge refused first, then those it collides with.
            let mut named_k = vec![k];
            named_k.extend(named.into_iter().filter(|&i| i != k));
            refused.push(BlendRefusal::named(named_k, error));
            continue;
        }
        let mut trial = model.clone();
        match build(&mut trial, &set) {
            Ok(built) => {
                accepted.push(k);
                last = Some((trial, built));
            }
            Err(e @ OgeomError::Cancelled) => return Err(e),
            Err(error) => {
                let mut named = vec![k];
                named.extend(
                    accepted
                        .iter()
                        .copied()
                        .filter(|&j| meet(&touched[k], &touched[j])),
                );
                refused.push(BlendRefusal::named(named, error));
            }
        }
    }
    Ok((last, refused))
}

/// The refusal of a request under its options that did not build with
/// `error`: every edge of it the request read in order leaves out, each
/// set built on a copy of `model` with the same options, so that the
/// request without them builds (ADR 0001, amendment "checked blends under
/// overflow"). Empty where cancelled or where the request holds no edge.
/// Its culprits are left to the caller.
fn refused_in_order(
    model: &Model,
    solid: &Shape,
    edges: &[Shape],
    error: OgeomError,
    build: impl Fn(&mut Model, &[usize]) -> OgeomResult<Built>,
) -> BlendRefusal {
    if matches!(error, OgeomError::Cancelled) || edges.is_empty() {
        return BlendRefusal::whole(error);
    }
    let removal = |edges: Vec<usize>| BlendRefusal {
        edges,
        culprits: Vec::new(),
        error: error.clone(),
    };
    match in_order(model, solid, edges, build, |_, _| None) {
        Ok((_, refused)) if !refused.is_empty() => {
            removal(refused.iter().map(|r| r.edges[0]).collect())
        }
        Err(e @ OgeomError::Cancelled) => BlendRefusal::whole(e),
        // Every edge accepted is the whole request, which did not build;
        // or its edges did not read: the whole request is named.
        _ => removal((0..edges.len()).collect()),
    }
}

/// The removal set of [`refused_in_order`] with the culprits of `named`,
/// or `named` where reading it was cancelled.
fn with_culprits(removal: BlendRefusal, named: BlendRefusal) -> BlendRefusal {
    if matches!(named.error, OgeomError::Cancelled) {
        return named;
    }
    BlendRefusal {
        culprits: named.culprits,
        ..removal
    }
}

/// The edges a round request that did not build with `error` describes,
/// the edge refused first: where `checks`, the edge whose
/// ball does not sit on its faces, or the two whose bands overlap, as the
/// request's check names them; otherwise, or where the check names none,
/// [`first_failing_prefix`] with `build`.
#[allow(
    clippy::too_many_arguments,
    reason = "the request, the reading's switch, and how a part of it is built"
)]
fn rounds_named(
    model: &Model,
    solid: &Shape,
    edges: &[Shape],
    radius: f64,
    checks: bool,
    error: OgeomError,
    build: impl Fn(&mut Model, &[usize]) -> OgeomResult<Built>,
    tol: Tolerances,
) -> BlendRefusal {
    if matches!(error, OgeomError::Cancelled) || edges.is_empty() {
        return BlendRefusal::whole(error);
    }
    if checks
        && let Err(Blamed { edges: named, .. }) =
            crate::engine::request_fits(model, solid, edges, &vec![radius; edges.len()], tol)
        && !named.is_empty()
    {
        return BlendRefusal::named(named, error);
    }
    first_failing_prefix(model, solid, edges, error, build)
}
