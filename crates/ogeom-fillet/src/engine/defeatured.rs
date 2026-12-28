//! The non-local rounds' general tool (ADR 0001, §4.5, M5c): the far
//! feature the rounds reach taken off a copy of the solid, the rounds built
//! on that copy as the local request they are there, and the tools the
//! copy less its rounding (what the rounds take) and the rounding less the
//! copy (what they fill), applied by booleans on the solid as given. The
//! rounds keep their own surfaces and the feature they reach is changed,
//! as where a round's strip or corner the other tools close is not one
//! they close: a corner of mixed convexity, strips meeting at an angle on
//! a curved solid, a strip along one closed edge, one along a cone.

use ogeom_algo::{Built, History};
use ogeom_core::{FastMap, FastSet, OgeomError, OgeomResult, Tolerances};
use ogeom_geom::Curve3d as _;
use ogeom_math::Point;
use ogeom_topo::{Filter, Model, SameKey, Shape, ShapeType, ancestors_of, explore, explore_unique};

use super::chained::Chained;

use super::fallback::{Sense, Tool};
use super::{Id, id};

/// How a solid is rounded where nothing else reaches the rounds: the
/// engine's own entry.
pub(crate) type Rounder =
    fn(&mut Model, &Shape, &[(Shape, f64)], Tolerances) -> OgeomResult<Option<Built>>;

/// The feature of `solid` holding `far`: those faces, and every face that
/// meets one along its outer ring, but those in `near` (the faces the
/// rounds end at) and those it stands in through a hole of theirs (the
/// faces it is cut into or stands on). Which wires of a face are holes is
/// read from its chart ([`ogeom_algo::hole_wires`]), and an edge is one
/// occurrence, its node where it is placed. `None` where it holds every
/// face, or a face's holes cannot be read.
fn feature(
    model: &Model,
    solid: &Shape,
    far: &[Shape],
    near: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Shape>>> {
    let faces = explore_unique(model, solid, ShapeType::Face)?;
    let key = |e: &Shape| (id(e), e.location().clone());
    // Each edge's faces, with whether it stands in a hole of that face.
    let mut uses: FastMap<(Id, ogeom_topo::Location), Vec<(usize, bool)>> = FastMap::default();
    for (fi, f) in faces.iter().enumerate() {
        let Some(holes) = ogeom_algo::hole_wires(model, f, tol)? else {
            return Ok(None);
        };
        for wire in model.children_of(f)? {
            let hole = holes.iter().any(|h| h.is_same(&wire));
            for e in model.children_of(&wire)? {
                uses.entry(key(&e)).or_default().push((fi, hole));
            }
        }
    }
    let index = |s: &Shape| faces.iter().position(|f| f.is_same(s));
    let near: Vec<usize> = near.iter().filter_map(index).collect();
    let mut taken: Vec<usize> = far.iter().filter_map(index).collect();
    let mut k = 0;
    while k < taken.len() {
        let f = taken[k];
        for wire in model.children_of(&faces[f])? {
            for e in model.children_of(&wire)? {
                for (g, hole) in uses.get(&key(&e)).into_iter().flatten() {
                    if *g != f && !hole && !near.contains(g) && !taken.contains(g) {
                        taken.push(*g);
                    }
                }
            }
        }
        k += 1;
    }
    if taken.is_empty() || taken.len() >= faces.len() {
        return Ok(None);
    }
    taken.sort_unstable();
    Ok(Some(taken.into_iter().map(|f| faces[f].clone()).collect()))
}

/// The tools of `rounds` on `solid` where they reach the faces `far` and
/// end at the faces `near`: the feature holding `far` removed from a copy
/// ([`ogeom_bool::remove_faces`]), the rounds built on the copy by `round`,
/// and the copy less its rounding cut, the rounding less the copy fused,
/// each strip's faces named for its edge. `None` where the feature will not
/// come off, the copy does not round, or a boolean refuses.
///
/// # Errors
///
/// As rounding the copy.
pub(crate) fn tools(
    model: &mut Model,
    solid: &Shape,
    rounds: &[(Shape, f64)],
    far: &[Shape],
    near: &[Shape],
    round: Rounder,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Tool>>> {
    tools_across(model, solid, rounds, far, near, &[], false, round, tol)
}

/// [`tools`], each edge of `rounds` named in `across` with two faces
/// rounded on the copy as the edge where those two faces meet there (an
/// edge of a face the feature takes, which the copy no longer has, standing
/// for the crease its neighbours close in). `None` also where those faces
/// do not meet on the copy along one edge. Where `taken_off`, the faces
/// stay off in the result: the differences are the rounded copy's from
/// `solid`, not from the copy.
///
/// # Errors
///
/// As [`tools`].
#[allow(clippy::too_many_arguments, reason = "the tools' whole reading")]
pub(crate) fn tools_across(
    model: &mut Model,
    solid: &Shape,
    rounds: &[(Shape, f64)],
    far: &[Shape],
    near: &[Shape],
    across: &[(Shape, [Shape; 2])],
    taken_off: bool,
    round: Rounder,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Tool>>> {
    let Some(taken) = feature(model, solid, far, near, tol)? else {
        return Ok(None);
    };
    let Ok(copy) = ogeom_bool::remove_faces(model, solid, &taken, tol) else {
        return Ok(None);
    };
    let mut traced: Vec<(Shape, f64)> = Vec::with_capacity(rounds.len());
    for (edge, radius) in rounds {
        let image = match across.iter().find(|(e, _)| e.is_same(edge)) {
            Some((_, [a, b])) => {
                let ([a], [b]) = (copy.history.trace(a), copy.history.trace(b)) else {
                    return Ok(None);
                };
                let edges_of = |f: &Shape| explore_unique(model, f, ShapeType::Edge);
                let of_b = edges_of(b)?;
                let shared: Vec<Shape> = edges_of(a)?
                    .into_iter()
                    .filter(|e| of_b.iter().any(|x| x.is_same(e)))
                    .collect();
                let [only] = &shared[..] else {
                    return Ok(None);
                };
                only.clone()
            }
            None => {
                let Some(image) = image_of(model, solid, &copy, edge, tol)? else {
                    return Ok(None);
                };
                image
            }
        };
        // Two edges standing for one crease are rounded once, alike.
        if let Some((_, r)) = traced.iter().find(|(e, _)| e.is_same(&image))
            && (r - radius).abs() > tol.confusion()
        {
            return Ok(None);
        }
        traced.push((image, *radius));
    }
    let mut once: Vec<(Shape, f64)> = Vec::with_capacity(traced.len());
    for (e, r) in &traced {
        if !once.iter().any(|(x, _)| x.is_same(e)) {
            once.push((e.clone(), *r));
        }
    }
    let Some(rounded) = round(model, &copy.shape, &once, tol)? else {
        return Ok(None);
    };
    // Faces taken off for good: what the copy changed by losing them is the
    // round's too.
    let reference = if taken_off { solid } else { &copy.shape };
    let mut tools = Vec::with_capacity(2);
    for (sense, (from, less)) in [
        (Sense::Fuse, (&rounded.shape, reference)),
        (Sense::Cut, (reference, &rounded.shape)),
    ] {
        let Ok(part) = ogeom_bool::cut(model, from, less, tol) else {
            return Ok(None);
        };
        if explore_unique(model, &part.shape, ShapeType::Solid)?.is_empty() {
            continue;
        }
        let kept = explore_unique(model, &part.shape, ShapeType::Face)?;
        let mut named = Vec::new();
        for ((edge, _), (image, _)) in rounds.iter().zip(&traced) {
            for blend in rounded.history.generated(image) {
                let images = part
                    .history
                    .modified(blend)
                    .iter()
                    .chain(part.history.generated(blend))
                    .cloned()
                    .chain(std::iter::once(blend.clone()));
                for face in images {
                    if let Some(k) = kept.iter().find(|k| k.is_same(&face)) {
                        named.push((k.clone(), edge.clone()));
                    }
                }
            }
        }
        tools.push(Tool {
            solid: part.shape,
            sense,
            faces: named,
        });
    }
    Ok((!tools.is_empty()).then_some(tools))
}

/// The edge of `copy` standing for `edge` of `solid`. Taking faces off
/// records what became of faces only: an edge between two rebuilt faces
/// traces to itself though the copy holds a new one, which is found as
/// the edge the two faces' images share that runs through `edge`'s
/// middle. `None` where no one edge does.
fn image_of(
    model: &Model,
    solid: &Shape,
    copy: &Built,
    edge: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    let edges = explore_unique(model, &copy.shape, ShapeType::Edge)?;
    if let [only] = copy.history.trace(edge)
        && edges.iter().any(|e| e.is_same(only))
    {
        return Ok(Some(only.clone()));
    }
    let faces = ancestors_of(model, solid, edge, ShapeType::Face)?;
    let [a, b] = faces.as_slice() else {
        return Ok(None);
    };
    let ([a], [b]) = (copy.history.trace(a), copy.history.trace(b)) else {
        return Ok(None);
    };
    let Some((curve, (s, t))) = ogeom_algo::placed_edge_curve(model, edge, tol)? else {
        return Ok(None);
    };
    let middle = curve.point_at(0.5 * (s + t), tol)?;
    let of_b = explore_unique(model, b, ShapeType::Edge)?;
    let mut through = Vec::new();
    for e in explore_unique(model, a, ShapeType::Edge)? {
        if of_b.iter().any(|x| x.is_same(&e)) && runs_through(model, &e, middle, tol)? {
            through.push(e);
        }
    }
    let [only] = &through[..] else {
        return Ok(None);
    };
    Ok(Some(only.clone()))
}

/// Whether `edge` passes within the confusion distance of `p` inside its
/// own range.
fn runs_through(model: &Model, edge: &Shape, p: Point, tol: Tolerances) -> OgeomResult<bool> {
    let Some((curve, (s, t))) = ogeom_algo::placed_edge_curve(model, edge, tol)? else {
        return Ok(false);
    };
    let near = ogeom_algo::project_on_curve(&curve, p, 64, tol)?;
    if near.distance > tol.confusion() {
        return Ok(false);
    }
    let (lo, hi) = (s.min(t), s.max(t));
    let within = |u: f64| u >= lo - tol.parametric() && u <= hi + tol.parametric();
    let (a, b) = curve.domain();
    let period = b - a;
    Ok(within(near.parameter)
        || (curve.is_periodic()
            && (within(near.parameter + period) || within(near.parameter - period))))
}

/// The shapes of a request standing on the copy [`features_aside`] builds
/// on: each edge, each face beside one and each vertex at an end of one,
/// with its image there.
#[derive(Clone)]
pub(crate) struct Images(Vec<(Shape, Shape)>);

impl Images {
    /// The image of `shape`; `None` where it is not one of the request's.
    pub(crate) fn of(&self, shape: &Shape) -> Option<Shape> {
        self.0
            .iter()
            .find(|(s, _)| s.is_same(shape))
            .map(|(_, image)| image.clone())
    }
}

/// What [`features_aside`] builds on the copy: the request on its images.
/// `None` where it does not build there.
pub(crate) type OnCopy<'a> =
    &'a mut dyn FnMut(&mut Model, &Shape, &Images) -> OgeomResult<Option<Built>>;

thread_local! {
    /// The requests whose own [`features_aside`] follows the build running
    /// now, as `(solid, edges)`: the engine's reading of the same request
    /// inside that build gives way to it, so the features are set aside once.
    static FOLLOWS: std::cell::RefCell<Vec<(Shape, Vec<Shape>)>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

/// `build` run with [`features_aside`] of `edges` on `solid` deferred: the
/// caller sets the features aside itself after, where `build` refuses.
pub(crate) fn aside_after<T>(solid: &Shape, edges: &[Shape], build: impl FnOnce() -> T) -> T {
    struct Pop;
    impl Drop for Pop {
        fn drop(&mut self) {
            FOLLOWS.with(|f| f.borrow_mut().pop());
        }
    }
    FOLLOWS.with(|f| f.borrow_mut().push((solid.clone(), edges.to_vec())));
    let _pop = Pop;
    build()
}

/// `plain` run on `model`, or, refused, the same blends built with the
/// features none of `edges` stands on set aside ([`features_aside`]),
/// `on_copy` building them there: a probe of part of a request read as
/// the request's own build reads it. Inside `plain` the engine's own
/// reading of `edges` gives way to this one ([`aside_after`]).
///
/// # Errors
///
/// `plain`'s refusal where the set-aside does not build either;
/// [`OgeomError::Cancelled`] where the work is cancelled.
pub(crate) fn or_aside(
    model: &mut Model,
    solid: &Shape,
    edges: &[Shape],
    plain: impl FnOnce(&mut Model) -> OgeomResult<Built>,
    on_copy: OnCopy<'_>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let refused = match aside_after(solid, edges, || plain(model)) {
        Err(refused @ (OgeomError::Construction(_) | OgeomError::NotDone(_))) => refused,
        done => return done,
    };
    features_aside(model, solid, edges, on_copy, tol)?.ok_or(refused)
}

/// Whether [`features_aside`] of `edges` on `solid` is deferred to the
/// build that holds it ([`aside_after`]).
pub(crate) fn deferred(solid: &Shape, edges: &[Shape]) -> bool {
    let same = |a: &[Shape], b: &[Shape]| {
        a.iter().all(|e| b.iter().any(|x| x.is_same(e)))
            && b.iter().all(|e| a.iter().any(|x| x.is_same(e)))
    };
    FOLLOWS.with(|f| {
        f.borrow()
            .last()
            .is_some_and(|(s, held)| s.is_same(solid) && same(held, edges))
    })
}

/// A boolean's or a removal's result, a refusal read as `None` and a
/// cancel passed on.
fn done<T>(result: OgeomResult<T>) -> OgeomResult<Option<T>> {
    match result {
        Ok(t) => Ok(Some(t)),
        Err(e @ OgeomError::Cancelled) => Err(e),
        Err(_) => Ok(None),
    }
}

/// A solid with the features a request does not stand on taken off
/// ([`set_aside`]), in a model of its own.
#[derive(Clone)]
pub(crate) struct Aside {
    /// The model the copy stands in: the caller's, with the copy added.
    pub(crate) model: Model,
    /// The solid baked where it is placed.
    pub(crate) whole: Shape,
    /// The copy, with the history from the solid as given: the records
    /// of the solid's own shapes, and none of the shapes of the copies
    /// made on the way, the last copy's among them ([`set_aside`] says
    /// what a build on the copy loses by that).
    pub(crate) copy: Built,
    /// Each face of the solid the copy no longer has, with its face in
    /// `whole`.
    pub(crate) gone: Vec<(Shape, Shape)>,
    /// The request's shapes on the copy.
    pub(crate) images: Images,
}

/// The copies [`set_aside`] made inside one [`sharing_aside`] scope: the
/// model's address and the solid the scope was opened for, and each set of
/// edges and tolerances with what [`set_aside`] gave for them.
struct Shared {
    model: usize,
    solid: Shape,
    copies: Vec<(Vec<Shape>, Tolerances, Option<Aside>)>,
}

thread_local! {
    /// The [`sharing_aside`] scope open now, if any.
    static SHARED: std::cell::RefCell<Option<Shared>> = const { std::cell::RefCell::new(None) };
}

/// `run` with [`shared_set_aside`] on `model` and `solid` keeping each copy
/// it makes for the rest of `run`, so that the probes of one reading set
/// the features aside once. Inside a scope already open for them, `run`
/// shares that scope's copies.
///
/// This is sound because [`set_aside`] reads nothing but the model, the
/// solid, the edges and the tolerances, and reads them deterministically:
/// the scope holds `model` borrowed, so neither it nor its address can
/// change while the scope is open, each probe builds on a clone of its
/// own, and a copy is shared only with a call naming the same model by
/// address, the same solid, the same edges and the same tolerances. What
/// [`set_aside`] answers is kept, a copy or `None` where no feature comes
/// off; an error it returns (a cancel among them) is not kept.
pub(crate) fn sharing_aside<R>(model: &Model, solid: &Shape, run: impl FnOnce() -> R) -> R {
    struct Close;
    impl Drop for Close {
        fn drop(&mut self) {
            SHARED.with(|s| s.borrow_mut().take());
        }
    }
    let address = core::ptr::from_ref(model) as usize;
    let open = SHARED.with(|s| s.borrow().is_some());
    if open {
        let same = SHARED.with(|s| {
            s.borrow()
                .as_ref()
                .is_some_and(|shared| shared.model == address && shared.solid.is_same(solid))
        });
        if same {
            return run();
        }
        // Another solid's scope: its copies are not this one's, and are
        // set aside for the inner scope's span.
        let held = SHARED.with(|s| s.borrow_mut().take());
        struct Restore(Option<Shared>);
        impl Drop for Restore {
            fn drop(&mut self) {
                let held = self.0.take();
                SHARED.with(|s| *s.borrow_mut() = held);
            }
        }
        let _restore = Restore(held);
        return sharing_aside(model, solid, run);
    }
    SHARED.with(|s| {
        *s.borrow_mut() = Some(Shared {
            model: address,
            solid: solid.clone(),
            copies: Vec::new(),
        });
    });
    let _close = Close;
    run()
}

/// [`set_aside`] of `edges` on `model`'s `solid` at `tol`, kept for the
/// rest of a [`sharing_aside`] scope opened for them, or read from it: a
/// copy or `None` is kept, an error is not.
///
/// # Errors
///
/// As [`set_aside`].
pub(crate) fn shared_set_aside(
    model: &Model,
    solid: &Shape,
    edges: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Option<Aside>> {
    let address = core::ptr::from_ref(model) as usize;
    let same_edges =
        |a: &[Shape], b: &[Shape]| a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.is_same(y));
    let scoped = SHARED.with(|s| {
        s.borrow()
            .as_ref()
            .is_some_and(|shared| shared.model == address && shared.solid.is_same(solid))
    });
    if !scoped {
        return set_aside(model, solid, edges, tol);
    }
    let kept = SHARED.with(|s| {
        s.borrow().as_ref().and_then(|shared| {
            shared
                .copies
                .iter()
                .find(|(e, t, _)| *t == tol && same_edges(e, edges))
                .map(|(_, _, aside)| aside.clone())
        })
    });
    if let Some(aside) = kept {
        return Ok(aside);
    }
    let aside = set_aside(model, solid, edges, tol)?;
    SHARED.with(|s| {
        if let Some(shared) = s.borrow_mut().as_mut() {
            shared.copies.push((edges.to_vec(), tol, aside.clone()));
        }
    });
    Ok(aside)
}

#[cfg(test)]
thread_local! {
    /// The removals [`set_aside`] made on this thread, for the tests.
    static REMOVALS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// The work of the last [`set_aside`]'s history chain ([`Chained::work`]).
    static CHAIN_WORK: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// `solid` baked where it is placed, and a copy of it with every feature
/// none of `edges` stands on taken off (a hole through a face, a boss on
/// one: the faces on curved surfaces, with those joined to them along
/// their outer rings), one feature at a time. `None` where the solid is
/// not one solid of one shell, no feature comes off or one will not, or a
/// shape of the request has no one image on the copy.
///
/// Each removal records every shape of the copy it works on, so the
/// history from the solid is not folded removal by removal
/// ([`History::then`] reworks every shape of every copy made before), but
/// followed for the solid's own shapes ([`Chained`]), each removal
/// reworking the records it reaches. For each of those shapes that gives
/// the record the fold gives it, since a step's record of a shape reads
/// nothing but the earlier record of that shape and the step. The
/// baking's records are of those shapes too: it keys each by the solid or
/// a shape reached from it through [`Model::children_of`], whose
/// placements compose as [`explore`]'s do. What a face of the solid
/// became through the removals is what its image in the baked solid
/// became, a trace through a chain being the trace through each step in
/// turn.
///
/// The copies' own shapes lose their records, the baked solid's among
/// them where the solid is placed. Every shape read through the history
/// here is one of the solid's, and so is every one [`features_aside_on`]
/// reads but one kind: following the history on through the blends reads
/// it at the last copy's own shapes. A face of the last copy that a
/// removal made and the later removals kept as it stood loses what those
/// recorded of it: that it came through each as its own exact copy, and
/// the shells of the copies made after it, which neither the result nor
/// the solid holds. The removals record nothing else of a shape the copy
/// keeps. Its `modified` and `copy_of` read the same through the build:
/// the features put back are booleans, which record a face they keep as
/// it stands as its own exact copy.
///
/// # Errors
///
/// [`OgeomError::Cancelled`] where the work is cancelled; as reading the
/// shapes.
pub(crate) fn set_aside(
    model: &Model,
    solid: &Shape,
    edges: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Option<Aside>> {
    if edges.is_empty()
        || model.kind_of(solid)? != ShapeType::Solid
        || model.children_of(solid)?.len() != 1
    {
        return Ok(None);
    }
    // The faces the blends stand on stay; every other face on a curved
    // surface is a feature's (a planar face it opens through or stands on
    // keeps its plane, the feature's rings closed over on the copy).
    let mut near: Vec<Shape> = Vec::new();
    for edge in edges {
        for f in ancestors_of(model, solid, edge, ShapeType::Face)? {
            if !near.iter().any(|n| n.is_same(&f)) {
                near.push(f);
            }
        }
    }
    let faces = explore_unique(model, solid, ShapeType::Face)?;
    let far: Vec<Shape> = faces
        .iter()
        .filter(|f| plane_of(model, f).is_none() && !near.iter().any(|n| n.is_same(f)))
        .cloned()
        .collect();
    if far.is_empty() {
        return Ok(None);
    }
    let mut scratch = model.clone();
    let Some(baked) = done(ogeom_algo::baked_where_placed(&mut scratch, solid, tol))? else {
        return Ok(None);
    };
    let whole = baked.shape.clone();
    // One feature at a time, each the faces joined to a curved face along
    // their outer rings, on the copy so far. The history from the solid is
    // followed for the solid's own shapes only ([`Chained`]): every face,
    // edge and vertex read below is one of them.
    let mut subjects = vec![solid.clone()];
    for kind in [
        ShapeType::Shell,
        ShapeType::Face,
        ShapeType::Wire,
        ShapeType::Edge,
        ShapeType::Vertex,
    ] {
        subjects.extend(explore_unique(model, solid, kind)?);
    }
    let mut chain = Chained::new(&baked.history, subjects);
    let trace = |chain: &Chained, s: &Shape| -> Vec<Shape> {
        chain.trace(s).map(<[Shape]>::to_vec).unwrap_or_default()
    };
    let mut shape = baked.shape;
    let mut pending = far;
    while let Some(first) = pending.first().cloned() {
        let [here] = &trace(&chain, &first)[..] else {
            return Ok(None);
        };
        let mut near_now: Vec<Shape> = Vec::with_capacity(near.len());
        for n in &near {
            let [only] = &trace(&chain, n)[..] else {
                return Ok(None);
            };
            near_now.push(only.clone());
        }
        let Some(taken) = feature(&scratch, &shape, std::slice::from_ref(here), &near_now, tol)?
        else {
            return Ok(None);
        };
        let Some(off) = done(ogeom_bool::remove_faces(&mut scratch, &shape, &taken, tol))? else {
            return Ok(None);
        };
        #[cfg(test)]
        REMOVALS.with(|r| r.set(r.get() + 1));
        chain.then(&off.history);
        shape = off.shape;
        let now: FastSet<SameKey> = explore_unique(&scratch, &shape, ShapeType::Face)?
            .into_iter()
            .map(SameKey)
            .collect();
        pending.retain(|f| {
            chain
                .trace(f)
                .unwrap_or_default()
                .iter()
                .any(|t| now.contains(&SameKey(t.clone())))
        });
        if pending.first().is_some_and(|f| f.is_same(&first)) {
            return Ok(None);
        }
    }
    #[cfg(test)]
    CHAIN_WORK.with(|w| w.set(chain.work()));
    let copy = Built::new(shape, chain.history());
    let copy_faces: FastSet<SameKey> = explore_unique(&scratch, &copy.shape, ShapeType::Face)?
        .into_iter()
        .map(SameKey)
        .collect();
    // The faces of the solid the copy no longer has: the features', each
    // read in the baked solid, where the result stands. Each traces on
    // through the removals from its one image in the baked solid, so what
    // it became is what that image became.
    let mut gone: Vec<(Shape, Shape)> = Vec::new();
    for face in &faces {
        let [in_whole] = baked.history.trace(face) else {
            return Ok(None);
        };
        let kept = trace(&chain, face)
            .iter()
            .any(|t| copy_faces.contains(&SameKey(t.clone())));
        if !kept {
            gone.push((face.clone(), in_whole.clone()));
        }
    }
    let Some(images) = images_on(&scratch, solid, &copy, edges, &near, tol)? else {
        return Ok(None);
    };
    Ok(Some(Aside {
        model: scratch,
        whole,
        copy,
        gone,
        images,
    }))
}

/// A request of blends on `edges` of `solid` built on a copy of the solid
/// with every feature none of its edges stands on taken off (a hole
/// through a face, a boss on one: the faces on curved surfaces, with those
/// joined to them along their outer rings), and the features put back on
/// the blended copy by the booleans that made them: what they take from
/// the copy cut, what they add fused. A solid with placed shapes in it is
/// read with its placements baked in. `None` where no feature comes off,
/// one will not, the copy does not blend, a boolean refuses, the blends
/// and the features are not proved apart, or the result is not one valid
/// solid of one shell.
///
/// With `S` the solid, `C` the copy and `B` the blended copy, the features
/// take `D- = C - S` from the copy and add `D+ = S - C` (`D-` inside `C`,
/// `D+` outside it), so `S = (C - D-) + D+`. The blends cut `K = C - B` and
/// fill `F = B - C` (`K` inside `C`, `F` outside it), so
/// `B = (C - K) + F`, and the result `R = (B - D-) + D+` is
/// `(S - K) + F` as point sets: `F` meets `D-` and `K` meets `D+` at most
/// on their boundaries. That is the blends of the solid where they stand
/// apart from the features, and where they touch it is not: a fill
/// resting on a hole's mouth seals the hole, a cut through a boss's foot
/// leaves the boss standing loose. So `K` and `F` must stand more than the
/// confusion distance from every solid of `D-` and `D+` ([`blends_miss`]).
///
/// The blends' faces are those the build names for the request's edges
/// and vertices; each must come through putting the features back
/// untouched, and each face the features took off must come back as it
/// was, one face of the result each, for the history.
///
/// # Errors
///
/// [`OgeomError::Cancelled`] where the work is cancelled; as building on
/// the copy and reading the shapes.
pub(crate) fn features_aside(
    model: &mut Model,
    solid: &Shape,
    edges: &[Shape],
    build: OnCopy<'_>,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    if deferred(solid, edges) {
        return Ok(None);
    }
    let Some(aside) = shared_set_aside(model, solid, edges, tol)? else {
        return Ok(None);
    };
    let Some((scratch, built)) = features_aside_on(aside, edges, build, tol)? else {
        return Ok(None);
    };
    *model = scratch;
    Ok(Some(built))
}

/// [`features_aside`] on the copy `aside` already made: the request built
/// there and the features put back, in `aside`'s model.
///
/// # Errors
///
/// As [`features_aside`].
pub(crate) fn features_aside_on(
    aside: Aside,
    edges: &[Shape],
    build: OnCopy<'_>,
    tol: Tolerances,
) -> OgeomResult<Option<(Model, Built)>> {
    let Aside {
        model: mut scratch,
        whole,
        copy,
        gone,
        images,
    } = aside;
    let blended = match build(&mut scratch, &copy.shape, &images) {
        Ok(Some(blended)) => blended,
        Ok(None) | Err(OgeomError::Construction(_) | OgeomError::NotDone(_)) => return Ok(None),
        Err(e) => return Err(e),
    };
    // The faces the blends made: those the build names for the request's
    // edges and vertices, standing in the blended copy.
    let blended_faces = explore_unique(&scratch, &blended.shape, ShapeType::Face)?;
    let mut made: Vec<Shape> = Vec::new();
    for (asked, image) in &images.0 {
        if scratch.kind_of(asked)? == ShapeType::Face {
            continue;
        }
        for f in blended.history.generated(image) {
            if blended_faces.iter().any(|b| b.is_same(f)) && !made.iter().any(|m| m.is_same(f)) {
                made.push(f.clone());
            }
        }
    }
    if made.is_empty() {
        return Ok(None);
    }
    // What the features take from the copy and what they add.
    let mut parts: Vec<Vec<Shape>> = Vec::with_capacity(2);
    for (from, less) in [(&copy.shape, &whole), (&whole, &copy.shape)] {
        let Some(part) = done(ogeom_bool::cut(&mut scratch, from, less, tol))? else {
            return Ok(None);
        };
        parts.push(explore_unique(&scratch, &part.shape, ShapeType::Solid)?);
    }
    let [taken_by, added_by] = &parts[..] else {
        return Ok(None);
    };
    let features: Vec<Shape> = taken_by.iter().chain(added_by).cloned().collect();
    if features.is_empty()
        || !blends_miss(&mut scratch, &copy.shape, &blended.shape, &features, tol)?
    {
        return Ok(None);
    }
    // The features put back.
    let mut shape = blended.shape.clone();
    let mut after = History::new();
    for (change, cut) in [(taken_by, true), (added_by, false)] {
        for piece in change {
            let step = if cut {
                ogeom_bool::cut(&mut scratch, &shape, piece, tol)
            } else {
                ogeom_bool::fuse(&mut scratch, &shape, piece, tol)
            };
            let Some(step) = done(step)? else {
                return Ok(None);
            };
            shape = step.shape;
            after = after.then(&step.history);
        }
    }
    // One solid of one shell, as the solid was.
    let [one] = &explore_unique(&scratch, &shape, ShapeType::Solid)?[..] else {
        return Ok(None);
    };
    if scratch.children_of(one)?.len() != 1 {
        return Ok(None);
    }
    let shape = one.clone();
    let result_faces = explore_unique(&scratch, &shape, ShapeType::Face)?;
    let mut claimed: Vec<Shape> = Vec::with_capacity(made.len() + gone.len());
    for face in &made {
        let [image] = after.trace(face) else {
            return Ok(None);
        };
        if !result_faces.iter().any(|r| r.is_same(image))
            || claimed.iter().any(|c| c.is_same(image))
            || !same_face(&scratch, face, image, tol)?
        {
            return Ok(None);
        }
        claimed.push(image.clone());
    }
    let mut history = copy.history.then(&blended.history).then(&after);
    for (face, in_whole) in &gone {
        let mut back = None;
        for r in &result_faces {
            if !claimed.iter().any(|c| c.is_same(r)) && same_face(&scratch, in_whole, r, tol)? {
                back = Some(r.clone());
                break;
            }
        }
        let Some(back) = back else {
            return Ok(None);
        };
        claimed.push(back.clone());
        history.modify(face, back);
    }
    // Each edge's bands, and each corner a vertex at an edge's end closes,
    // named for the shape asked.
    for (asked, image) in &images.0 {
        if scratch.kind_of(asked)? == ShapeType::Face {
            continue;
        }
        for band in blended.history.generated(image) {
            for now in after.trace(band) {
                if !history.generated(asked).iter().any(|g| g.is_same(now)) {
                    history.generate(asked, now.clone());
                }
            }
        }
    }
    for edge in edges {
        history.delete(edge);
    }
    if !ogeom_algo::check(&scratch, &shape, tol)?.is_valid() {
        return Ok(None);
    }
    Ok(Some((scratch, Built::new(shape, history))))
}

/// How far past a feature's bound, in confusion distances, the box
/// [`blends_miss`] reads the blends in stands: well past the confusion
/// distance, which is all the proof needs, so that the box's faces do not
/// weld onto the solid's faces beside the feature (a hole's mouth lies on
/// the face it opens through, and its bound on that face's plane).
const MARGIN: f64 = 100.0;

/// Whether the blends' cut and fill (`copy` less `blended`, and `blended`
/// less `copy`) stand more than the confusion distance from every solid of
/// `features`. The two are not read by booleans between the copy and the
/// blended copy, which share every face but the blends' and touch along
/// the bands' contacts. Instead each feature is boxed on guaranteed bounds
/// ([`ogeom_algo::shape_bounds`]) and the box widened by [`MARGIN`]
/// confusion distances; the copy and the blended copy are each cut down to
/// the box, and must come out the same solid, face for face
/// ([`same_face`]). Then neither the cut nor the fill reaches inside the
/// box, so neither comes nearer the feature than the margin.
fn blends_miss(
    model: &mut Model,
    copy: &Shape,
    blended: &Shape,
    features: &[Shape],
    tol: Tolerances,
) -> OgeomResult<bool> {
    let margin = MARGIN * tol.confusion();
    for feature in features {
        let bound = ogeom_algo::shape_bounds(model, feature, tol)?.expanded(margin);
        let (Some(low), Some(high)) = (bound.low(), bound.high()) else {
            return Ok(false);
        };
        let size = high - low;
        let frame =
            ogeom_math::Frame::new(low, ogeom_math::Direction::Z, ogeom_math::Direction::X, tol)?;
        let Some(block) = done(ogeom_algo::make_box(
            model,
            frame,
            (size.x, size.y, size.z),
            tol,
        ))?
        else {
            return Ok(false);
        };
        let (Some(before), Some(after)) = (
            done(ogeom_bool::common(model, copy, &block.shape, tol))?,
            done(ogeom_bool::common(model, blended, &block.shape, tol))?,
        ) else {
            return Ok(false);
        };
        if !same_solid(model, &before.shape, &after.shape, tol)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `a` and `b` are one solid: their faces matched one to one, each
/// pair on one carrier facing one way with matching edges ([`same_face`]).
/// Two empty shapes are not read as one solid: a cut down to nothing says
/// nothing of where the blends stand.
fn same_solid(model: &Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    let (of_a, of_b) = (
        explore_unique(model, a, ShapeType::Face)?,
        explore_unique(model, b, ShapeType::Face)?,
    );
    if of_a.is_empty() || of_a.len() != of_b.len() {
        return Ok(false);
    }
    let mut used = vec![false; of_b.len()];
    for face in &of_a {
        let mut found = false;
        for (k, other) in of_b.iter().enumerate() {
            if !used[k] && same_face(model, face, other, tol)? {
                used[k] = true;
                found = true;
                break;
            }
        }
        if !found {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `image` is `face` as it stood: on one carrier facing one way
/// ([`ogeom_algo::same_domain`]), and its edge uses matched one to one
/// with the face's ([`same_use`]), each use counted as often as the face's
/// wires hold it (a seam twice).
fn same_face(model: &Model, face: &Shape, image: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    if face.is_same(image) && face.orientation() == image.orientation() {
        return Ok(true);
    }
    if !same_record(model, face, image)? && !ogeom_algo::same_domain(model, face, image, tol)? {
        return Ok(false);
    }
    let uses = |f: &Shape| explore(model, f, Filter::OfType(ShapeType::Edge));
    let (was, is) = (uses(face)?, uses(image)?);
    if was.len() != is.len() {
        return Ok(false);
    }
    let mut used = vec![false; was.len()];
    for edge in &is {
        let mut found = false;
        for (k, old) in was.iter().enumerate() {
            if !used[k] && same_use(model, old, edge, tol)? {
                used[k] = true;
                found = true;
                break;
            }
        }
        if !found {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether two edge uses, each as its face holds it, are one point set run
/// one way, read from their geometry with no sampling: the same ends in
/// the order of use, and then
///
/// - both degenerate: one point, on the one carrier the faces share;
/// - both lines: one segment between those ends;
/// - both circles or both ellipses on one carrier ([`same_conic`]): the
///   arc of the two with those ends holding the other's middle, or for a
///   closed edge the whole conic, run one way where they start;
/// - otherwise one curve ([`same_curve`]) over one range.
///
/// Anything else is read as not the same, which refuses the set-aside.
fn same_use(model: &Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    if a.is_same(b) {
        return Ok(a.orientation() == b.orientation());
    }
    let ends = |e: &Shape| -> OgeomResult<Option<(Point, Point)>> {
        let Some((v, w)) = ogeom_algo::edge_vertices(model, e)? else {
            return Ok(None);
        };
        Ok(Some((
            crate::setback::point_of(model, &v)?,
            crate::setback::point_of(model, &w)?,
        )))
    };
    let (Some((a0, a1)), Some((b0, b1))) = (ends(a)?, ends(b)?) else {
        return Ok(false);
    };
    let c = tol.confusion();
    if a0.distance(b0) > c || a1.distance(b1) > c {
        return Ok(false);
    }
    let degenerate = |e: &Shape| {
        model
            .node(e)
            .and_then(|n| n.data().as_edge())
            .map(|d| d.degenerate)
    };
    match (degenerate(a), degenerate(b)) {
        (Some(true), Some(true)) => return Ok(true),
        (Some(false), Some(false)) => {}
        _ => return Ok(false),
    }
    let (Some((ca, ra)), Some((cb, rb))) = (
        ogeom_algo::placed_edge_curve(model, a, tol)?,
        ogeom_algo::placed_edge_curve(model, b, tol)?,
    ) else {
        return Ok(false);
    };
    let closed = a0.distance(a1) <= c;
    let conic = match (&ca, &cb) {
        (ogeom_geom::Curve::Line(_), ogeom_geom::Curve::Line(_)) => return Ok(!closed),
        (ogeom_geom::Curve::Circle(_) | ogeom_geom::Curve::Ellipse(_), _) => {
            if !same_conic(&ca, &cb, tol) {
                return Ok(false);
            }
            true
        }
        _ => {
            if !same_curve(model, a, b, &ca, &cb, tol)?
                || (ra.0 - rb.0).abs() > tol.parametric()
                || (ra.1 - rb.1).abs() > tol.parametric()
            {
                return Ok(false);
            }
            false
        }
    };
    if closed {
        // One closed curve from one point: run one way there. The two
        // tangents lie along one carrier at one point, so they are parallel
        // and only their sense is read.
        let way = |e: &Shape,
                   curve: &ogeom_geom::Curve,
                   r: (f64, f64)|
         -> OgeomResult<ogeom_math::Vector> {
            Ok(if e.orientation() == ogeom_topo::Orientation::Reversed {
                -curve.d1_at(r.1, tol)?
            } else {
                curve.d1_at(r.0, tol)?
            })
        };
        return Ok(way(a, &ca, ra)?.dot(way(b, &cb, rb)?) > 0.0);
    }
    if conic {
        // Of the two arcs of one conic between two points, the one holding
        // `b`'s middle: its middle is a point of one of them, and lies off
        // the other by the arcs' own length.
        let middle = cb.point_at(0.5 * (rb.0 + rb.1), tol)?;
        return runs_through(model, a, middle, tol);
    }
    Ok(true)
}

/// Whether two circles, or two ellipses, are one point set within the
/// confusion distance. A shift of the centre by `d` moves every point by
/// `d`; a change of a radius by `e` moves a point by at most `e`; turning
/// an axis `x` to `x'` moves a point at distance `r` along it by at most
/// `r |x - x'|`, and an axis read either way gives the same set (`x` to
/// `-x` maps the conic onto itself), so the nearer of `x'` and `-x'` is
/// taken. The sum bounds how far a point of one lies from the other.
fn same_conic(a: &ogeom_geom::Curve, b: &ogeom_geom::Curve, tol: Tolerances) -> bool {
    use ogeom_geom::Curve;
    let turn = |p: ogeom_math::Direction, q: ogeom_math::Direction| {
        (p.vector() - q.vector())
            .magnitude()
            .min((p.vector() + q.vector()).magnitude())
    };
    let off = match (a, b) {
        (Curve::Circle(a), Curve::Circle(b)) => {
            let (a, b) = (a.circle(), b.circle());
            let (fa, fb) = (a.frame(), b.frame());
            fa.origin().distance(fb.origin())
                + (a.radius() - b.radius()).abs()
                + a.radius().max(b.radius()) * turn(fa.z(), fb.z())
        }
        (Curve::Ellipse(a), Curve::Ellipse(b)) => {
            let (a, b) = (a.ellipse(), b.ellipse());
            let (fa, fb) = (a.frame(), b.frame());
            fa.origin().distance(fb.origin())
                + (a.major_radius() - b.major_radius()).abs()
                + (a.minor_radius() - b.minor_radius()).abs()
                + a.major_radius().max(b.major_radius()) * turn(fa.x(), fb.x())
                + a.minor_radius().max(b.minor_radius()) * turn(fa.y(), fb.y())
        }
        _ => return false,
    };
    off <= tol.confusion()
}

/// Whether two edges' curves, as placed, are one curve run on one
/// parameter: one stored curve placed alike, or two B-splines on one knot
/// vector with equal weights whose control points lie within the
/// confusion distance pairwise. At every parameter the two splines' points
/// are one convex combination of their control points (non-negative basis
/// times positive weights, normalised), so they lie no further apart than
/// the furthest pair.
fn same_curve(
    model: &Model,
    a: &Shape,
    b: &Shape,
    ca: &ogeom_geom::Curve,
    cb: &ogeom_geom::Curve,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let stored = |e: &Shape| match model
        .node(e)
        .and_then(|n| n.data().as_edge())
        .and_then(|d| d.curve3d())
    {
        Some(ogeom_topo::EdgeRepr::Curve3d {
            curve, location, ..
        }) => Some((*curve, location.clone())),
        _ => None,
    };
    if let (Some((sa, la)), Some((sb, lb))) = (stored(a), stored(b))
        && sa == sb
        && la == lb
        && a.location() == b.location()
    {
        return Ok(true);
    }
    let (ogeom_geom::Curve::BSpline(sa), ogeom_geom::Curve::BSpline(sb)) = (ca, cb) else {
        return Ok(false);
    };
    let (pa, pb) = (sa.control_points(), sb.control_points());
    let confusion = tol.confusion();
    Ok(sa.knots() == sb.knots()
        && pa.len() == pb.len()
        && pa
            .iter()
            .zip(pb)
            .all(|(p, q)| p.weight == q.weight && p.point().distance(q.point()) <= confusion))
}

/// Whether `a` and `b` stand on one stored surface, placed alike and
/// facing one way: one carrier whatever its kind, where
/// [`ogeom_algo::same_domain`] reads only the kinds it knows.
fn same_record(model: &Model, a: &Shape, b: &Shape) -> OgeomResult<bool> {
    let data = |f: &Shape| match model.node(f).map(|n| n.data()) {
        Some(ogeom_topo::NodeData::Face(data)) => Some((data.surface, data.location.clone())),
        _ => None,
    };
    let (Some((sa, la)), Some((sb, lb))) = (data(a), data(b)) else {
        return Ok(false);
    };
    Ok(sa == sb && la == lb && a.location() == b.location() && a.orientation() == b.orientation())
}

/// The images on `copy` of `edges`, of the faces `near` beside them and of
/// the vertices at their ends; `None` where one has no one image.
fn images_on(
    model: &Model,
    solid: &Shape,
    copy: &Built,
    edges: &[Shape],
    near: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Option<Images>> {
    let mut pairs: Vec<(Shape, Shape)> = Vec::new();
    for face in near {
        let [only] = copy.history.trace(face) else {
            return Ok(None);
        };
        pairs.push((face.clone(), only.clone()));
    }
    for edge in edges {
        if pairs.iter().any(|(s, _)| s.is_same(edge)) {
            continue;
        }
        let Some(image) = image_of(model, solid, copy, edge, tol)? else {
            return Ok(None);
        };
        if pairs.iter().any(|(_, i)| i.is_same(&image)) {
            return Ok(None);
        }
        // Each end by where it stands: the image's end at the same point.
        let (Some((a, b)), Some((c, d))) = (
            ogeom_algo::edge_vertices(model, edge)?,
            ogeom_algo::edge_vertices(model, &image)?,
        ) else {
            return Ok(None);
        };
        let at = |v: &Shape| crate::setback::point_of(model, v);
        for v in [a, b] {
            let p = at(&v)?;
            let mut found = None;
            for w in [&c, &d] {
                if at(w)?.distance(p) <= tol.confusion() {
                    found = Some(w.clone());
                }
            }
            let Some(w) = found else {
                return Ok(None);
            };
            match pairs.iter().find(|(s, _)| s.is_same(&v)) {
                Some((_, held)) if !held.is_same(&w) => return Ok(None),
                Some(_) => {}
                None => pairs.push((v, w)),
            }
        }
        pairs.push((edge.clone(), image));
    }
    Ok(Some(Images(pairs)))
}

/// The plane a face lies on, as stored; `None` where its surface is not a
/// plane.
fn plane_of(model: &Model, face: &Shape) -> Option<ogeom_math::Plane> {
    let Some(ogeom_topo::NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return None;
    };
    match model.geometry().surface(data.surface) {
        Some(ogeom_geom::SurfaceGeometry::Plane(plane)) => Some(plane.plane()),
        _ => None,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]
mod tests {
    use super::*;
    use ogeom_math::{Direction, Frame};

    const T: Tolerances = Tolerances::millimetres();

    /// The inputs [`History::then`] reworks composing `earlier` with
    /// `later`: every input either speaks of.
    fn reworked(earlier: &History, later: &History) -> usize {
        if later.is_empty() {
            return 0;
        }
        let mut inputs: Vec<SameKey> = earlier.inputs().into_iter().map(SameKey).collect();
        inputs.extend(later.inputs().into_iter().map(SameKey));
        inputs.into_iter().collect::<FastSet<SameKey>>().len()
    }

    /// [`set_aside`] as it composed the removals' histories before
    /// [`Chained`]: the copy's history and the removals' each folded with
    /// [`History::then`] after every removal, counting into `work` the
    /// inputs each fold reworks.
    fn folded(
        work: &mut usize,
        model: &Model,
        solid: &Shape,
        edges: &[Shape],
        tol: Tolerances,
    ) -> OgeomResult<Option<Aside>> {
        if edges.is_empty()
            || model.kind_of(solid)? != ShapeType::Solid
            || model.children_of(solid)?.len() != 1
        {
            return Ok(None);
        }
        // The faces the blends stand on stay; every other face on a curved
        // surface is a feature's (a planar face it opens through or stands on
        // keeps its plane, the feature's rings closed over on the copy).
        let mut near: Vec<Shape> = Vec::new();
        for edge in edges {
            for f in ancestors_of(model, solid, edge, ShapeType::Face)? {
                if !near.iter().any(|n| n.is_same(&f)) {
                    near.push(f);
                }
            }
        }
        let faces = explore_unique(model, solid, ShapeType::Face)?;
        let far: Vec<Shape> = faces
            .iter()
            .filter(|f| plane_of(model, f).is_none() && !near.iter().any(|n| n.is_same(f)))
            .cloned()
            .collect();
        if far.is_empty() {
            return Ok(None);
        }
        let mut scratch = model.clone();
        let Some(baked) = done(ogeom_algo::baked_where_placed(&mut scratch, solid, tol))? else {
            return Ok(None);
        };
        let whole = baked.shape.clone();
        // One feature at a time, each the faces joined to a curved face along
        // their outer rings, on the copy so far.
        let mut copy = baked.clone();
        let mut removed = History::new();
        let mut pending = far;
        while let Some(first) = pending.first().cloned() {
            let [here] = copy.history.trace(&first) else {
                return Ok(None);
            };
            let mut near_now: Vec<Shape> = Vec::with_capacity(near.len());
            for n in &near {
                let [only] = copy.history.trace(n) else {
                    return Ok(None);
                };
                near_now.push(only.clone());
            }
            let Some(taken) = feature(
                &scratch,
                &copy.shape,
                std::slice::from_ref(here),
                &near_now,
                tol,
            )?
            else {
                return Ok(None);
            };
            let Some(off) = done(ogeom_bool::remove_faces(
                &mut scratch,
                &copy.shape,
                &taken,
                tol,
            ))?
            else {
                return Ok(None);
            };
            *work += reworked(&copy.history, &off.history) + reworked(&removed, &off.history);
            copy = Built::new(off.shape, copy.history.then(&off.history));
            removed = removed.then(&off.history);
            let now = explore_unique(&scratch, &copy.shape, ShapeType::Face)?;
            pending.retain(|f| {
                copy.history
                    .trace(f)
                    .iter()
                    .any(|t| now.iter().any(|x| x.is_same(t)))
            });
            if pending.first().is_some_and(|f| f.is_same(&first)) {
                return Ok(None);
            }
        }
        let copy_faces = explore_unique(&scratch, &copy.shape, ShapeType::Face)?;
        // The faces of the solid the copy no longer has: the features', each
        // read in the baked solid, where the result stands.
        let mut gone: Vec<(Shape, Shape)> = Vec::new();
        for face in &faces {
            let [in_whole] = baked.history.trace(face) else {
                return Ok(None);
            };
            let kept = removed
                .trace(in_whole)
                .iter()
                .any(|t| copy_faces.iter().any(|c| c.is_same(t)));
            if !kept {
                gone.push((face.clone(), in_whole.clone()));
            }
        }
        let Some(images) = images_on(&scratch, solid, &copy, edges, &near, tol)? else {
            return Ok(None);
        };
        Ok(Some(Aside {
            model: scratch,
            whole,
            copy,
            gone,
            images,
        }))
    }

    fn frame(origin: Point) -> Frame {
        Frame::new(origin, Direction::Z, Direction::X, T).unwrap()
    }

    fn drum(m: &mut Model, at: Point, r: f64, h: f64) -> Shape {
        ogeom_algo::make_cylinder(m, frame(at), r, h, T)
            .unwrap()
            .shape
    }

    /// A plate `10 nx` by `10 ny`, 5 thick, `holes` of radius 1.5 through
    /// it on a 10 grid (the first `holes` cells, row by row).
    fn plate(m: &mut Model, nx: usize, ny: usize, holes: usize) -> Shape {
        #[allow(clippy::cast_precision_loss, reason = "small counts")]
        let (w, d) = (10.0 * nx as f64, 10.0 * ny as f64);
        let mut p = ogeom_algo::make_box(m, frame(Point::ORIGIN), (w, d, 5.0), T)
            .unwrap()
            .shape;
        for k in 0..holes {
            #[allow(clippy::cast_precision_loss, reason = "small counts")]
            let at = Point::new(
                5.0 + 10.0 * (k % nx) as f64,
                5.0 + 10.0 * (k / nx) as f64,
                -1.0,
            );
            let c = drum(m, at, 1.5, 7.0);
            p = ogeom_bool::cut(m, &p, &c, T).unwrap().shape;
        }
        p
    }

    /// The edge of `s` whose middle is nearest `q`.
    fn edge_near(m: &Model, s: &Shape, q: Point) -> Shape {
        let d = |e: &Shape| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
            c.point_at(f64::midpoint(a, b), T).unwrap().distance(q)
        };
        explore_unique(m, s, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .min_by(|a, b| d(a).total_cmp(&d(b)))
            .unwrap()
    }

    /// Every shape of `solid`, itself among them.
    fn shapes_of(m: &Model, solid: &Shape) -> Vec<Shape> {
        let mut all = vec![solid.clone()];
        for kind in [
            ShapeType::Shell,
            ShapeType::Face,
            ShapeType::Wire,
            ShapeType::Edge,
            ShapeType::Vertex,
        ] {
            all.extend(explore_unique(m, solid, kind).unwrap());
        }
        all
    }

    fn same_list(x: &[Shape], y: &[Shape]) -> bool {
        x.len() == y.len() && x.iter().zip(y).all(|(p, q)| p.is_same(q))
    }

    /// Whether `a` and `b` answer alike for `s` but for what it
    /// generated: every other query a caller reads a record by.
    fn same_but_generated(a: &History, b: &History, s: &Shape) -> bool {
        a.is_deleted(s) == b.is_deleted(s)
            && same_list(a.modified(s), b.modified(s))
            && same_list(a.trace(s), b.trace(s))
            && match (a.copy_of(s), b.copy_of(s)) {
                (None, None) => true,
                (Some(x), Some(y)) => x.is_same(y),
                _ => false,
            }
    }

    /// Whether `a` and `b` answer alike for `s`: every query a caller
    /// reads a record by.
    fn same_record(a: &History, b: &History, s: &Shape) -> bool {
        same_but_generated(a, b, s) && same_list(a.generated(s), b.generated(s))
    }

    /// [`set_aside`] and the fold it replaces on `edges` of `solid`: both
    /// refuse, or both give the same copy, the same faces gone and the
    /// same images, and histories answering alike for every shape of
    /// `solid`, the new one speaking of no other. Where `round` is given,
    /// the edges rounded at it on both copies ([`features_aside_on`]) give
    /// the same solid, and histories answering alike for every shape of
    /// `solid`. For every shape of the result they answer alike but for
    /// what it generated, where the new one may lack shells, none held by
    /// the result or the solid: those of the copies made after a face of
    /// the last copy. Whether the copy was made, the fold's work, and the
    /// shapes of the result lacking any.
    fn agrees(
        m: &Model,
        solid: &Shape,
        edges: &[Shape],
        round: Option<f64>,
    ) -> (bool, usize, usize) {
        let mut work = 0;
        let old = folded(&mut work, m, solid, edges, T).unwrap();
        let new = set_aside(m, solid, edges, T).unwrap();
        let (old, new) = match (old, new) {
            (None, None) => return (false, work, 0),
            (Some(old), Some(new)) => (old, new),
            (old, new) => panic!("made: before {}, now {}", old.is_some(), new.is_some()),
        };
        let pairs = |x: &[(Shape, Shape)], y: &[(Shape, Shape)]| {
            x.len() == y.len()
                && x.iter()
                    .zip(y)
                    .all(|((a, b), (c, d))| a.is_same(c) && b.is_same(d))
        };
        assert!(old.whole.is_same(&new.whole));
        assert!(old.copy.shape.is_same(&new.copy.shape));
        assert!(pairs(&old.gone, &new.gone));
        assert!(pairs(&old.images.0, &new.images.0));
        let shapes = shapes_of(m, solid);
        for s in &shapes {
            assert!(same_record(&old.copy.history, &new.copy.history, s));
        }
        for s in new.copy.history.inputs() {
            assert!(
                shapes.iter().any(|x| x.is_same(&s)),
                "a record of a shape made on the way"
            );
        }
        let mut lacking = 0;
        if let Some(radius) = round {
            let mut on_copy = |model: &mut Model, copy: &Shape, images: &Images| {
                let images: Vec<Shape> = edges.iter().filter_map(|e| images.of(e)).collect();
                match crate::BlendRequest::new()
                    .round(images, radius)
                    .build(model, copy, T)
                {
                    Ok(built) => Ok(Some(built)),
                    Err(OgeomError::Construction(_) | OgeomError::NotDone(_)) => Ok(None),
                    Err(e) => Err(e),
                }
            };
            let before = features_aside_on(old, edges, &mut on_copy, T).unwrap();
            let after = features_aside_on(new, edges, &mut on_copy, T).unwrap();
            let ((built, before), (_, after)) = (before.unwrap(), after.unwrap());
            assert!(before.shape.is_same(&after.shape));
            for s in &shapes {
                assert!(same_record(&before.history, &after.history, s));
            }
            let result = shapes_of(&built, &after.shape);
            for s in &result {
                assert!(same_but_generated(&before.history, &after.history, s));
                let (was, now) = (before.history.generated(s), after.history.generated(s));
                if same_list(was, now) {
                    continue;
                }
                // What the new one generated, in the fold's order; the rest
                // shells neither holds.
                let mut left = was.iter();
                for g in now {
                    assert!(
                        left.any(|w| w.is_same(g)),
                        "a shape the fold did not generate"
                    );
                }
                for w in was.iter().filter(|w| !now.iter().any(|g| g.is_same(w))) {
                    assert_eq!(built.kind_of(w).unwrap(), ShapeType::Shell);
                    assert!(!result.iter().chain(&shapes).any(|x| x.is_same(w)));
                }
                lacking += 1;
            }
        }
        (true, work, lacking)
    }

    fn removals() -> usize {
        REMOVALS.with(std::cell::Cell::get)
    }

    /// Holes through a plate beside its front top edge, set aside and the
    /// edge rounded on the copy, the round small enough to build and the
    /// one the plate cannot hold.
    #[test]
    fn holes_through_a_plate_set_aside_as_the_fold_reads_them() {
        let mut m = Model::new();
        let p = plate(&mut m, 3, 2, 6);
        let e = edge_near(&m, &p, Point::new(15.0, 0.0, 5.0));
        let before = removals();
        assert!(agrees(&m, &p, std::slice::from_ref(&e), Some(1.0)).0);
        // Six removals each, before and now.
        assert_eq!(removals() - before, 6);
        assert!(agrees(&m, &p, std::slice::from_ref(&e), None).0);
    }

    /// Bosses on a plate, blind pockets in it, two holes cut into one
    /// another and two bosses fused into one: each set aside as the fold
    /// reads them.
    #[test]
    fn bosses_pockets_and_joined_features_set_aside_as_the_fold_reads_them() {
        let mut m = Model::new();
        let base = ogeom_algo::make_box(&mut m, frame(Point::ORIGIN), (40.0, 20.0, 5.0), T)
            .unwrap()
            .shape;
        let mut p = base.clone();
        for x in [10.0, 30.0] {
            let boss = drum(&mut m, Point::new(x, 10.0, 5.0), 2.0, 3.0);
            p = ogeom_bool::fuse(&mut m, &p, &boss, T).unwrap().shape;
        }
        let e = edge_near(&m, &p, Point::new(20.0, 0.0, 0.0));
        assert!(agrees(&m, &p, std::slice::from_ref(&e), Some(1.0)).0);

        let mut p = base.clone();
        for x in [10.0, 30.0] {
            let pocket = drum(&mut m, Point::new(x, 10.0, 2.0), 2.0, 4.0);
            p = ogeom_bool::cut(&mut m, &p, &pocket, T).unwrap().shape;
        }
        let e = edge_near(&m, &p, Point::new(20.0, 0.0, 0.0));
        assert!(agrees(&m, &p, std::slice::from_ref(&e), Some(1.0)).0);

        let mut p = base.clone();
        for x in [18.0, 21.0] {
            let hole = drum(&mut m, Point::new(x, 10.0, -1.0), 2.0, 7.0);
            p = ogeom_bool::cut(&mut m, &p, &hole, T).unwrap().shape;
        }
        let e = edge_near(&m, &p, Point::new(20.0, 0.0, 0.0));
        assert!(agrees(&m, &p, std::slice::from_ref(&e), None).0);

        let mut p = base;
        for x in [18.0, 21.0] {
            let boss = drum(&mut m, Point::new(x, 10.0, 5.0), 2.0, 3.0);
            p = ogeom_bool::fuse(&mut m, &p, &boss, T).unwrap().shape;
        }
        let e = edge_near(&m, &p, Point::new(20.0, 0.0, 0.0));
        assert!(agrees(&m, &p, std::slice::from_ref(&e), None).0);
    }

    /// A hole through the plate beside a boss, touching the boss's foot,
    /// and the front top edge rounded to all but the plate's thickness on
    /// the copy. Faces of the last copy the result keeps lack, through the
    /// build, the shells of the copies made after them, and nothing else.
    #[test]
    fn a_face_of_the_last_copy_kept_by_the_build_lacks_only_the_copies_shells() {
        let mut m = Model::new();
        let mut p = ogeom_algo::make_box(&mut m, frame(Point::ORIGIN), (30.0, 20.0, 5.0), T)
            .unwrap()
            .shape;
        let boss = drum(&mut m, Point::new(10.0, 10.0, 5.0), 2.0, 3.0);
        p = ogeom_bool::fuse(&mut m, &p, &boss, T).unwrap().shape;
        let hole = drum(&mut m, Point::new(14.0, 10.0, -1.0), 2.0, 7.0);
        p = ogeom_bool::cut(&mut m, &p, &hole, T).unwrap().shape;
        let e = edge_near(&m, &p, Point::new(15.0, 0.0, 5.0));
        let (made, _, lacking) = agrees(&m, &p, std::slice::from_ref(&e), Some(4.999_999_901));
        assert!(made);
        assert!(lacking > 0);
    }

    /// A plate with holes placed by `t`, its front top edge rounded on the
    /// copy: the copy stands in the baked plate, and each face is read in
    /// both.
    fn placed_plate_agrees(t: ogeom_math::Transform) {
        let mut m = Model::new();
        let p = plate(&mut m, 3, 2, 4);
        let at = ogeom_topo::Location::of(m.add_datum(t));
        let p = p.located(at);
        let e = edge_near(&m, &p, t.apply(Point::new(15.0, 0.0, 5.0)));
        assert!(agrees(&m, &p, std::slice::from_ref(&e), Some(1.0)).0);
    }

    #[test]
    fn a_turned_and_shifted_plate_sets_aside_as_the_fold_reads_it() {
        use ogeom_math::{Axis, Transform, Vector};
        placed_plate_agrees(
            Transform::translation(Vector::new(7.0, -3.0, 2.0))
                * Transform::rotation(Axis::new(Point::ORIGIN, Direction::Z), 0.4),
        );
    }

    #[test]
    fn a_mirrored_plate_sets_aside_as_the_fold_reads_it() {
        placed_plate_agrees(ogeom_math::Transform::plane_mirror(
            Point::new(1.0, 0.0, 0.0),
            Direction::X,
        ));
    }

    /// A hole through a boss and the plate under it, one feature standing
    /// in the other's top, and a plain box, which has no feature: each
    /// read as the fold reads it.
    #[test]
    fn features_in_one_another_and_none_set_aside_as_the_fold_reads_them() {
        let mut m = Model::new();
        let base = ogeom_algo::make_box(&mut m, frame(Point::ORIGIN), (20.0, 20.0, 5.0), T)
            .unwrap()
            .shape;
        let boss = drum(&mut m, Point::new(10.0, 10.0, 5.0), 4.0, 3.0);
        let mut p = ogeom_bool::fuse(&mut m, &base, &boss, T).unwrap().shape;
        let hole = drum(&mut m, Point::new(10.0, 10.0, -1.0), 1.5, 10.0);
        p = ogeom_bool::cut(&mut m, &p, &hole, T).unwrap().shape;
        let e = edge_near(&m, &p, Point::new(10.0, 0.0, 0.0));
        assert!(agrees(&m, &p, std::slice::from_ref(&e), None).0);

        let e = edge_near(&m, &base, Point::new(10.0, 0.0, 0.0));
        assert!(!agrees(&m, &base, std::slice::from_ref(&e), None).0);
    }

    /// One removal for each hole, and each removal reworks each shape of
    /// the solid at most once. The fold reworked every shape of every copy
    /// made before as well, so its work for each removal and each shape of
    /// the solid grows with the holes.
    #[test]
    fn setting_holes_aside_costs_one_removal_and_one_pass_over_the_solid_each() {
        let mut last_fold = 0.0;
        for holes in [2, 4, 8] {
            let mut m = Model::new();
            let p = plate(&mut m, 4, 2, holes);
            let e = edge_near(&m, &p, Point::new(20.0, 0.0, 5.0));
            let before = removals();
            let aside = set_aside(&m, &p, std::slice::from_ref(&e), T).unwrap();
            assert!(aside.is_some());
            assert_eq!(removals() - before, holes);
            let work = CHAIN_WORK.with(std::cell::Cell::get);
            let shapes = shapes_of(&m, &p).len();
            assert!(
                work <= holes * shapes,
                "{work} for {holes} holes, {shapes} shapes"
            );
            let mut fold = 0;
            folded(&mut fold, &m, &p, std::slice::from_ref(&e), T)
                .unwrap()
                .unwrap();
            #[allow(clippy::cast_precision_loss, reason = "small counts")]
            let fold = fold as f64 / (holes * shapes) as f64;
            assert!(fold > last_fold, "{fold} after {last_fold}");
            last_fold = fold;
        }
    }
}
