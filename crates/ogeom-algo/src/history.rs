//! What an operation did to its inputs.
//!
//! `docs/DATA_MODEL.md` §7. Every operation in this crate and above it reports
//! three things about each shape it was given:
//!
//! - **generated**: new entities made *from* it that did not exist before. A
//!   prism's side faces are generated from the profile's edges.
//! - **modified**: what it *became*. A face split in two is modified into both
//!   halves.
//! - **deleted**: it has no image in the result at all.
//!
//! A modification may also be marked an **exact copy**: the image is a new
//! node standing for the same thing, on the same surface or curve within the
//! same boundary, its vertices where they were to within their tolerances.
//! A boolean's faces the tool never touched come through so, and a caller
//! holding names or meshes for the input can carry them across unchanged.
//!
//! A parametric application records "fillet *that* edge" and must still find
//! that edge after the model is rebuilt with different dimensions. It does so
//! by walking history. Half-populated history does not error. It reopens the
//! document with the wrong faces filleted, which is why every operation
//! populates it.
//!
//! # Composition is the hard part
//!
//! Operations chain. If A modifies `x` into `y` and B then modifies `y` into
//! `z`, the composed history must say A-then-B modified `x` into `z`. Getting
//! that wrong is how a reference survives one rebuild and dies on the next,
//! which is far harder to diagnose than dying immediately. See
//! [`History::then`].

use ogeom_core::{FastMap, FastSet};

use ogeom_topo::{SameKey, Shape};

/// A record of what one operation, or a chain of them, did.
///
/// Keyed by [`SameKey`]: node and placement, ignoring orientation. An edge and
/// its reverse are the same edge, and history about one is history about both;
/// keying on orientation would silently split every record in two.
#[derive(Debug, Clone, Default)]
pub struct History {
    generated: FastMap<SameKey, Vec<Shape>>,
    modified: FastMap<SameKey, Vec<Shape>>,
    deleted: FastSet<SameKey>,
    /// The modifications that are exact copies.
    copied: FastSet<SameKey>,
}

impl History {
    /// An empty history.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// A history in which nothing happened to anything.
    ///
    /// The identity for [`History::then`]: composing with it changes nothing.
    #[must_use]
    pub fn identity() -> Self {
        Self::new()
    }

    /// Record that `input` produced `output` as a new entity.
    pub fn generate(&mut self, input: &Shape, output: Shape) {
        self.generated
            .entry(SameKey(input.clone()))
            .or_default()
            .push(output);
    }

    /// Record that `input` became `output`.
    ///
    /// Withdraws any deletion recorded for the same shape. Deletion and
    /// modification are contradictory claims, and the guard has to run both
    /// ways: clearing modifications on delete but not deletions on modify
    /// leaves a history that says both, and two callers reach opposite
    /// conclusions from it.
    pub fn modify(&mut self, input: &Shape, output: Shape) {
        let key = SameKey(input.clone());
        self.deleted.remove(&key);
        self.modified.entry(key).or_default().push(output);
    }

    /// Record that `input` has no image in the result.
    ///
    /// A shape cannot be both deleted and modified: if it became something, it
    /// was not deleted. Recording a deletion drops any modification record for
    /// the same shape, so the two can never disagree.
    ///
    /// Deletion and *generation* are a different matter, and coexist freely: a
    /// swept profile edge is consumed by the sweep (deleted) while generating
    /// the side face that grew from it. Anything that treats a deletion as the
    /// end of the story about a shape loses that face's ancestry.
    pub fn delete(&mut self, input: &Shape) {
        let key = SameKey(input.clone());
        self.modified.remove(&key);
        self.copied.remove(&key);
        self.deleted.insert(key);
    }

    /// Record that `input` became `output`, an exact copy of it: a new node
    /// standing for the same thing, on the same surface or curve within the
    /// same boundary.
    ///
    /// A modification like any other to every query but
    /// [`History::copy_of`]; a second image recorded for the same input
    /// makes it a split, no longer a copy.
    pub fn copy(&mut self, input: &Shape, output: Shape) {
        self.modify(input, output);
        self.copied.insert(SameKey(input.clone()));
    }

    /// The exact copy `input` became, where it became exactly one.
    #[must_use]
    pub fn copy_of(&self, input: &Shape) -> Option<&Shape> {
        let key = SameKey(input.clone());
        match self.modified.get(&key).map(Vec::as_slice) {
            Some([image]) if self.copied.contains(&key) => Some(image),
            _ => None,
        }
    }

    /// New entities made from `input`.
    #[must_use]
    pub fn generated(&self, input: &Shape) -> &[Shape] {
        self.generated
            .get(&SameKey(input.clone()))
            .map_or(&[], Vec::as_slice)
    }

    /// What `input` became.
    ///
    /// Empty for a shape the operation left alone: "unchanged" and "modified
    /// into nothing" are different, and the second is [`History::is_deleted`].
    #[must_use]
    pub fn modified(&self, input: &Shape) -> &[Shape] {
        self.modified
            .get(&SameKey(input.clone()))
            .map_or(&[], Vec::as_slice)
    }

    /// Whether `input` has no image in the result.
    #[must_use]
    pub fn is_deleted(&self, input: &Shape) -> bool {
        self.deleted.contains(&SameKey(input.clone()))
    }

    /// Whether the operation touched `input` at all.
    #[must_use]
    pub fn is_affected(&self, input: &Shape) -> bool {
        let key = SameKey(input.clone());
        self.deleted.contains(&key)
            || self.modified.contains_key(&key)
            || self.generated.contains_key(&key)
    }

    /// Where `input` ended up: what it became, or itself if it was untouched.
    ///
    /// The question a caller resolving a stored reference actually has. A shape
    /// an operation ignored is still there, and reporting nothing for it would
    /// make every caller special-case the common path.
    ///
    /// Returns an empty slice only for a shape that was deleted.
    #[must_use]
    pub fn trace<'a>(&'a self, input: &'a Shape) -> &'a [Shape] {
        if self.is_deleted(input) {
            return &[];
        }
        let images = self.modified(input);
        if images.is_empty() {
            core::slice::from_ref(input)
        } else {
            images
        }
    }

    /// Every shape this history has something to say about.
    #[must_use]
    pub fn inputs(&self) -> Vec<Shape> {
        let mut out: Vec<Shape> = Vec::new();
        let mut seen = FastSet::default();
        for key in self
            .generated
            .keys()
            .chain(self.modified.keys())
            .chain(self.deleted.iter())
        {
            if seen.insert(key.clone()) {
                out.push(key.0.clone());
            }
        }
        out
    }

    /// This history with each input's images listed once.
    ///
    /// Composing with a step that joins several shapes into one gives an
    /// input that became each of them that one shape several times over;
    /// the caller who knows the step joined shapes asks for the plain list.
    #[must_use]
    pub fn without_repeated_images(mut self) -> Self {
        for images in self
            .modified
            .values_mut()
            .chain(self.generated.values_mut())
        {
            let mut kept: Vec<Shape> = Vec::with_capacity(images.len());
            for image in images.drain(..) {
                if !kept.iter().any(|k| k.is_same(&image)) {
                    kept.push(image);
                }
            }
            *images = kept;
        }
        self
    }

    /// Whether this history records nothing.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.generated.is_empty() && self.modified.is_empty() && self.deleted.is_empty()
    }

    /// This history followed by `later`.
    ///
    /// Composition, and the operation everything chained depends on. For each
    /// shape either history knows about, the result answers where it ended up
    /// after both steps.
    ///
    /// The subtlety is telling *unchanged* from *modified into itself*. A shape
    /// neither step touched must come out with no record at all, not a
    /// modification saying it became itself; otherwise composing with an empty
    /// history would invent records, and composition would not have an
    /// identity. So a modification is recorded only when one of the two steps
    /// actually reported one.
    #[must_use]
    pub fn then(&self, later: &Self) -> Self {
        // A step that touched nothing leaves every answer as it was.
        if later.is_empty() {
            return self.clone();
        }
        let mut subjects: Vec<Shape> = self.inputs();
        let mut known: FastSet<SameKey> = subjects.iter().cloned().map(SameKey).collect();
        for input in later.inputs() {
            if known.insert(SameKey(input.clone())) {
                subjects.push(input);
            }
        }
        self.then_for(later, subjects)
    }

    /// The records [`History::then`] gives each of `subjects`, and nothing
    /// for any other input.
    fn then_for(&self, later: &Self, subjects: impl IntoIterator<Item = Shape>) -> Self {
        let mut out = Self::new();
        for input in subjects {
            let gone_already = self.is_deleted(&input);

            // What this input is after the first step. Nothing, if it was
            // consumed; its images, if it changed; itself, if it was left alone.
            let first_images = self.modified(&input);
            let changed_by_self = !first_images.is_empty();
            let after_first: Vec<Shape> = if gone_already {
                Vec::new()
            } else if changed_by_self {
                first_images.to_vec()
            } else {
                vec![input.clone()]
            };

            if gone_already {
                out.delete(&input);
            } else {
                let mut changed_by_later = false;
                let mut final_images: Vec<Shape> = Vec::new();
                for image in &after_first {
                    if later.is_deleted(image) {
                        // Surviving the first step but not the second is a
                        // change, and one that ends in nothing.
                        changed_by_later = true;
                        continue;
                    }
                    if !later.modified(image).is_empty() {
                        changed_by_later = true;
                    }
                    final_images.extend(later.trace(image).iter().cloned());
                }

                // A copy of a copy is a copy, and so is a copy the other
                // step left alone; anything else that changed it is a change.
                let copied = self.copy_of(&input).is_some() || !changed_by_self;
                let copied = copied
                    && after_first
                        .iter()
                        .all(|image| later.copy_of(image).is_some() || !later.is_affected(image));
                if final_images.is_empty() {
                    out.delete(&input);
                } else if changed_by_self || changed_by_later {
                    if copied && let [image] = final_images.as_slice() {
                        out.copy(&input, image.clone());
                    } else {
                        for image in final_images {
                            out.modify(&input, image);
                        }
                    }
                }
                // Otherwise neither step touched it, and silence is the answer.
            }

            // Generation is reported whether or not the input survived: a
            // consumed edge still explains where the face that replaced it came
            // from, and that ancestry is the whole point of the record.
            for made in self.generated(&input) {
                for image in later.trace(made) {
                    out.generate(&input, image.clone());
                }
            }
            for image in &after_first {
                for made in later.generated(image) {
                    out.generate(&input, made.clone());
                }
            }
        }

        out
    }

    /// This history followed by `later`, as [`History::then`] answers it,
    /// reworking only the inputs `later` reaches.
    ///
    /// An input whose images and generated shapes `later` knows nothing of
    /// keeps its records as they stand, so a step that touched a few shapes
    /// of a large result costs what it touched.
    #[must_use]
    pub fn followed_by(mut self, later: &Self) -> Self {
        if later.is_empty() {
            return self;
        }
        let reached = |shape: &Shape| {
            let key = SameKey(shape.clone());
            later.deleted.contains(&key)
                || later.modified.contains_key(&key)
                || later.generated.contains_key(&key)
        };
        // The inputs to rework: this history's inputs whose images or
        // generated shapes `later` reaches, then `later`'s own inputs this
        // history does not know, in the order `then` meets them.
        let mut subjects: Vec<Shape> = Vec::new();
        let mut known: FastSet<SameKey> = FastSet::default();
        for input in self.inputs() {
            let key = SameKey(input.clone());
            let images = match self.modified.get(&key) {
                _ if self.deleted.contains(&key) => &[][..],
                Some(images) => images.as_slice(),
                None => core::slice::from_ref(&input),
            };
            let made = self.generated.get(&key).map_or(&[][..], Vec::as_slice);
            if images.iter().chain(made).any(reached) {
                subjects.push(input);
            }
            known.insert(key);
        }
        for input in later.inputs() {
            if known.insert(SameKey(input.clone())) {
                subjects.push(input);
            }
        }
        let reworked = self.then_for(later, subjects.iter().cloned());
        for input in &subjects {
            let key = SameKey(input.clone());
            self.generated.remove(&key);
            self.modified.remove(&key);
            self.deleted.remove(&key);
            self.copied.remove(&key);
        }
        self.generated.extend(reworked.generated);
        self.modified.extend(reworked.modified);
        self.deleted.extend(reworked.deleted);
        self.copied.extend(reworked.copied);
        self
    }

    /// This history together with `other`, a record of the same step about
    /// other inputs: what one operation run on two sets of inputs side by
    /// side says. An input both speak of keeps the images and generated
    /// shapes of both, is deleted only where both delete it and neither
    /// gives it an image, and is an exact copy only where one copy is all
    /// it became.
    #[must_use]
    pub fn joined(mut self, other: Self) -> Self {
        for (key, images) in other.modified {
            let slot = self.modified.entry(key).or_default();
            for image in images {
                if !slot.contains(&image) {
                    slot.push(image);
                }
            }
        }
        for (key, made) in other.generated {
            let slot = self.generated.entry(key).or_default();
            for shape in made {
                if !slot.contains(&shape) {
                    slot.push(shape);
                }
            }
        }
        self.copied.extend(other.copied);
        self.deleted.extend(other.deleted);
        let Self {
            modified,
            deleted,
            copied,
            ..
        } = &mut self;
        deleted.retain(|key| !modified.contains_key(key));
        copied.retain(|key| modified.get(key).is_some_and(|images| images.len() == 1));
        self
    }

    /// This history with the records of every input `keep` refuses
    /// dropped: a chain of steps through shapes made on the way and not
    /// handed back, told only of the shapes it was given.
    #[must_use]
    pub fn only_for(mut self, mut keep: impl FnMut(&Shape) -> bool) -> Self {
        self.generated.retain(|key, _| keep(&key.0));
        self.modified.retain(|key, _| keep(&key.0));
        self.deleted.retain(|key| keep(&key.0));
        let modified = &self.modified;
        self.copied.retain(|key| modified.contains_key(key));
        self
    }

    /// This history with every image `held` refuses dropped, and an input
    /// left with no image losing its record: a chain through shapes made on
    /// the way, told only of the shapes its result holds.
    #[must_use]
    pub(crate) fn with_images_only(mut self, mut held: impl FnMut(&Shape) -> bool) -> Self {
        for images in self
            .modified
            .values_mut()
            .chain(self.generated.values_mut())
        {
            images.retain(&mut held);
        }
        self.modified.retain(|_, images| !images.is_empty());
        self.generated.retain(|_, images| !images.is_empty());
        let modified = &self.modified;
        self.copied.retain(|key| modified.contains_key(key));
        self
    }

    /// This history carried by a placement: every input and every image
    /// moved by `by`. An operation run on a shape's unplaced twin, its
    /// result then placed back by `by`, reports so of the placed shape.
    #[must_use]
    pub(crate) fn moved(self, by: &ogeom_topo::Location) -> Self {
        let key = |k: SameKey| SameKey(k.0.moved(by));
        let images = |(k, v): (SameKey, Vec<Shape>)| {
            (key(k), v.iter().map(|s| s.moved(by)).collect::<Vec<_>>())
        };
        Self {
            generated: self.generated.into_iter().map(images).collect(),
            modified: self.modified.into_iter().map(images).collect(),
            deleted: self.deleted.into_iter().map(key).collect(),
            copied: self.copied.into_iter().map(key).collect(),
        }
    }

    /// Fold a sequence of histories into one, in order.
    #[must_use]
    pub fn chain(steps: &[Self]) -> Self {
        steps
            .iter()
            .fold(Self::identity(), |acc, step| acc.then(step))
    }
}

/// A shape together with the history of the operation that produced it.
///
/// The return type of every operation. Bundling them means an operation cannot
/// return a result without saying what it did to get there.
#[derive(Debug, Clone)]
pub struct Built {
    /// The result.
    pub shape: Shape,
    /// What the operation did to its inputs.
    pub history: History,
}

impl Built {
    /// A result with its history.
    #[must_use]
    pub const fn new(shape: Shape, history: History) -> Self {
        Self { shape, history }
    }

    /// A result of an operation that had no inputs to report on.
    ///
    /// For a primitive built from numbers rather than from existing topology,
    /// there is nothing for the history to say.
    #[must_use]
    pub fn from_nothing(shape: Shape) -> Self {
        Self::new(shape, History::identity())
    }
}

/// Make every node below `root` the root's alone, as
/// [`Model::unshare`](ogeom_topo::Model::unshare) does, and say so: each
/// face, edge and vertex copied, as it stands below `root`, is recorded as
/// an exact copy of the one it stands in for.
///
/// What an operation that edits below a shape it was given calls first, so
/// the edit reaches no other shape holding the same nodes.
///
/// # Errors
///
/// As [`Model::unshare`](ogeom_topo::Model::unshare).
pub fn unshare(model: &mut ogeom_topo::Model, root: &Shape) -> ogeom_core::OgeomResult<History> {
    let copies = model.unshare(root)?;
    copies_below(model, root, &copies)
}

/// `run` on `root` and the shapes `parts` below it, once every node below
/// `root` is the root's alone: what other shapes hold as well is copied
/// first, `root` itself included where it is held whole
/// ([`Model::unshare_each`](ogeom_topo::Model::unshare_each)), and each
/// part is carried to its copy. The history runs from the shapes as
/// given.
///
/// What an operation that returns what it makes of a shape, and edits
/// below it on the way, runs inside.
///
/// # Errors
///
/// As [`Model::unshare`](ogeom_topo::Model::unshare), and as `run`.
pub fn on_own_nodes(
    model: &mut ogeom_topo::Model,
    root: &Shape,
    parts: &[Shape],
    run: impl FnOnce(&mut ogeom_topo::Model, &Shape, &[Shape]) -> ogeom_core::OgeomResult<Built>,
) -> ogeom_core::OgeomResult<Built> {
    on_own_nodes_with(model, root, parts, run, |built| &mut built.history)
}

/// As [`on_own_nodes`], for an operation whose answer holds its history
/// beside other things: `history` finds it in the answer.
///
/// # Errors
///
/// As [`on_own_nodes`].
pub fn on_own_nodes_with<R>(
    model: &mut ogeom_topo::Model,
    root: &Shape,
    parts: &[Shape],
    run: impl FnOnce(&mut ogeom_topo::Model, &Shape, &[Shape]) -> ogeom_core::OgeomResult<R>,
    history: impl FnOnce(&mut R) -> &mut History,
) -> ogeom_core::OgeomResult<R> {
    let unshared = model.unshare_each(std::slice::from_ref(root))?;
    if unshared.copies.is_empty() {
        return run(model, root, parts);
    }
    let own = unshared.shapes[0].clone();
    let mut copied = copies_below(model, &own, &unshared.copies)?;
    if own.node() != root.node() {
        copied.copy(root, own.clone());
    }
    let parts: Vec<Shape> = parts
        .iter()
        .map(|part| match copied.copy_of(part) {
            Some(copy) => Shape::new(copy.node(), part.location().clone(), part.orientation()),
            None => part.clone(),
        })
        .collect();
    let mut answer = run(model, &own, &parts)?;
    let made = history(&mut answer);
    *made = copied.then(made);
    Ok(answer)
}

/// Each face, edge and vertex below `root` that is one of `copies`, as an
/// exact copy of the one it stands in for.
fn copies_below(
    model: &ogeom_topo::Model,
    root: &Shape,
    copies: &[(ogeom_topo::TShapeId, ogeom_topo::TShapeId)],
) -> ogeom_core::OgeomResult<History> {
    use ogeom_topo::{ShapeType, explore_unique};

    let mut history = History::new();
    if copies.is_empty() {
        return Ok(history);
    }
    let original: FastMap<ogeom_topo::TShapeId, ogeom_topo::TShapeId> =
        copies.iter().map(|&(old, new)| (new, old)).collect();
    for want in [ShapeType::Face, ShapeType::Edge, ShapeType::Vertex] {
        for shape in explore_unique(model, root, want)? {
            if let Some(&old) = original.get(&shape.node()) {
                let was = Shape::new(old, shape.location().clone(), shape.orientation());
                history.copy(&was, shape);
            }
        }
    }
    Ok(history)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use ogeom_math::Point;
    use ogeom_topo::Model;

    fn shapes(n: usize) -> (Model, Vec<Shape>) {
        let mut model = Model::new();
        #[allow(clippy::cast_precision_loss)]
        let shapes = (0..n)
            .map(|i| model.add_point(Point::new(i as f64, 0.0, 0.0)))
            .collect();
        (model, shapes)
    }

    #[test]
    fn a_copy_is_a_modification_that_says_so() {
        let (_, s) = shapes(3);
        let mut h = History::new();
        h.copy(&s[0], s[1].clone());
        assert!(h.is_affected(&s[0]));
        assert_eq!(h.trace(&s[0]).len(), 1);
        assert!(h.copy_of(&s[0]).is_some_and(|c| c.is_same(&s[1])));
        // A second image makes it a split.
        h.modify(&s[0], s[2].clone());
        assert!(h.copy_of(&s[0]).is_none());
    }

    #[test]
    fn copies_compose_as_copies_and_a_change_breaks_them() {
        let (_, s) = shapes(5);
        let mut first = History::new();
        first.copy(&s[0], s[1].clone());
        let mut copy_again = History::new();
        copy_again.copy(&s[1], s[2].clone());
        let mut change = History::new();
        change.modify(&s[1], s[3].clone());
        let untouched = History::new();

        let both = first.then(&copy_again);
        assert!(both.copy_of(&s[0]).is_some_and(|c| c.is_same(&s[2])));
        let left_alone = first.then(&untouched);
        assert!(left_alone.copy_of(&s[0]).is_some_and(|c| c.is_same(&s[1])));
        let changed = first.then(&change);
        assert!(changed.copy_of(&s[0]).is_none());
        assert!(changed.modified(&s[0])[0].is_same(&s[3]));
        // A change first, a copy after, is a change.
        let mut early = History::new();
        early.modify(&s[0], s[1].clone());
        assert!(early.then(&copy_again).copy_of(&s[0]).is_none());
        // Deleting withdraws the copy.
        let mut gone = History::new();
        gone.copy(&s[0], s[4].clone());
        gone.delete(&s[0]);
        assert!(gone.copy_of(&s[0]).is_none());
    }

    #[test]
    fn an_empty_history_reports_everything_as_untouched() {
        let (_, s) = shapes(1);
        let h = History::new();
        assert!(h.is_empty());
        assert!(!h.is_affected(&s[0]));
        assert!(!h.is_deleted(&s[0]));
        assert!(h.generated(&s[0]).is_empty());
        assert!(h.modified(&s[0]).is_empty());
        // Tracing an untouched shape finds the shape itself, not nothing.
        assert_eq!(h.trace(&s[0]).len(), 1);
        assert!(h.trace(&s[0])[0].is_same(&s[0]));
    }

    #[test]
    fn generated_modified_and_deleted_are_distinct_claims() {
        let (_, s) = shapes(4);
        let mut h = History::new();
        h.generate(&s[0], s[1].clone());
        h.modify(&s[2], s[3].clone());
        h.delete(&s[1]);

        assert_eq!(h.generated(&s[0]).len(), 1);
        assert!(h.modified(&s[0]).is_empty(), "generating is not modifying");
        assert_eq!(h.modified(&s[2]).len(), 1);
        assert!(h.is_deleted(&s[1]));
        assert!(!h.is_deleted(&s[2]));
    }

    #[test]
    fn a_shape_cannot_be_both_deleted_and_modified() {
        // If it became something it was not deleted, and a record claiming both
        // would let two callers reach opposite conclusions.
        let (_, s) = shapes(2);
        let mut h = History::new();
        h.modify(&s[0], s[1].clone());
        assert_eq!(h.modified(&s[0]).len(), 1);

        h.delete(&s[0]);
        assert!(h.is_deleted(&s[0]));
        assert!(
            h.modified(&s[0]).is_empty(),
            "the modification was withdrawn"
        );
        assert!(h.trace(&s[0]).is_empty());
    }

    #[test]
    fn history_is_keyed_ignoring_orientation() {
        // An edge and its reverse are the same edge. Keying on orientation
        // would split every record in two, so a caller holding the reversed
        // handle would find nothing.
        let (_, s) = shapes(2);
        let mut h = History::new();
        h.modify(&s[0], s[1].clone());

        let reversed = s[0].reversed();
        assert_eq!(h.modified(&reversed).len(), 1, "same edge, other way round");
        assert!(h.is_affected(&reversed));
    }

    #[test]
    fn composition_follows_a_shape_through_two_operations() {
        // a -> b in the first, b -> c in the second. The composed history must
        // say a -> c; anything else and a stored reference survives one rebuild
        // and dies on the next.
        let (_, s) = shapes(3);
        let (a, b, c) = (&s[0], &s[1], &s[2]);

        let mut first = History::new();
        first.modify(a, b.clone());
        let mut second = History::new();
        second.modify(b, c.clone());

        let composed = first.then(&second);
        assert_eq!(composed.modified(a).len(), 1);
        assert!(composed.modified(a)[0].is_same(c));
        assert!(!composed.is_deleted(a));
    }

    #[test]
    fn composition_reports_a_shape_deleted_by_the_second_step() {
        let (_, s) = shapes(2);
        let (a, b) = (&s[0], &s[1]);

        let mut first = History::new();
        first.modify(a, b.clone());
        let mut second = History::new();
        second.delete(b);

        let composed = first.then(&second);
        assert!(
            composed.is_deleted(a),
            "a survived the first step but not the second, so it is gone"
        );
        assert!(composed.trace(a).is_empty());
    }

    #[test]
    fn composition_keeps_a_deletion_from_the_first_step() {
        let (_, s) = shapes(2);
        let mut first = History::new();
        first.delete(&s[0]);
        let second = History::new();
        assert!(first.then(&second).is_deleted(&s[0]));
    }

    #[test]
    fn composition_splits_when_the_second_step_splits() {
        // a -> b, then b -> {c, d}. The composed answer is a -> {c, d}, which is
        // what a caller filleting "that edge" needs after two rebuilds.
        let (_, s) = shapes(4);
        let (a, b, c, d) = (&s[0], &s[1], &s[2], &s[3]);

        let mut first = History::new();
        first.modify(a, b.clone());
        let mut second = History::new();
        second.modify(b, c.clone());
        second.modify(b, d.clone());

        let composed = first.then(&second);
        assert_eq!(composed.modified(a).len(), 2);
        assert!(composed.modified(a).iter().any(|s| s.is_same(c)));
        assert!(composed.modified(a).iter().any(|s| s.is_same(d)));
    }

    #[test]
    fn composition_carries_generated_entities_forward() {
        // The first step generates b from a; the second turns b into c. What a
        // generated from the pair is c, not b; the intermediate is gone.
        let (_, s) = shapes(3);
        let (a, b, c) = (&s[0], &s[1], &s[2]);

        let mut first = History::new();
        first.generate(a, b.clone());
        let mut second = History::new();
        second.modify(b, c.clone());

        let composed = first.then(&second);
        assert_eq!(composed.generated(a).len(), 1);
        assert!(composed.generated(a)[0].is_same(c));
    }

    #[test]
    fn composition_passes_through_shapes_only_the_later_step_knows() {
        let (_, s) = shapes(3);
        let (a, b, c) = (&s[0], &s[1], &s[2]);

        let mut first = History::new();
        first.modify(a, a.clone());
        let mut second = History::new();
        second.modify(b, c.clone());

        let composed = first.then(&second);
        assert_eq!(composed.modified(b).len(), 1, "the first step never saw b");
        assert!(composed.modified(b)[0].is_same(c));
    }

    #[test]
    fn the_empty_history_is_an_identity_for_composition() {
        let (_, s) = shapes(3);
        let mut h = History::new();
        h.modify(&s[0], s[1].clone());
        h.generate(&s[0], s[2].clone());
        h.delete(&s[1]);

        for composed in [h.then(&History::identity()), History::identity().then(&h)] {
            assert_eq!(composed.modified(&s[0]).len(), h.modified(&s[0]).len());
            assert_eq!(composed.generated(&s[0]).len(), h.generated(&s[0]).len());
            assert_eq!(composed.is_deleted(&s[1]), h.is_deleted(&s[1]));
        }
    }

    /// Composing in place answers every query as composing afresh does, over
    /// histories mixing copies, splits, deletions and generation, where the
    /// later step reaches some inputs' images and leaves the rest alone.
    #[test]
    fn composing_in_place_answers_as_composing_afresh() {
        let (_, s) = shapes(24);
        let mut state = 0x2545_f491_u64;
        let mut next = |n: usize| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            #[allow(clippy::cast_possible_truncation)]
            let pick = (state >> 33) as usize % n;
            pick
        };
        let random = |next: &mut dyn FnMut(usize) -> usize, records: usize| {
            let mut h = History::new();
            for _ in 0..records {
                let (input, output) = (&s[next(24)], s[next(24)].clone());
                match next(4) {
                    0 => h.copy(input, output),
                    1 => h.modify(input, output),
                    2 => h.delete(input),
                    _ => h.generate(input, output),
                }
            }
            h
        };
        for _ in 0..200 {
            let first = random(&mut next, 12);
            let later = random(&mut next, 4);
            let afresh = first.then(&later);
            let in_place = first.clone().followed_by(&later);
            for shape in &s {
                let nodes = |images: &[Shape]| images.iter().map(Shape::node).collect::<Vec<_>>();
                assert_eq!(afresh.is_deleted(shape), in_place.is_deleted(shape));
                assert_eq!(afresh.is_affected(shape), in_place.is_affected(shape));
                assert_eq!(
                    nodes(afresh.modified(shape)),
                    nodes(in_place.modified(shape))
                );
                assert_eq!(
                    nodes(afresh.generated(shape)),
                    nodes(in_place.generated(shape))
                );
                assert_eq!(
                    afresh.copy_of(shape).map(Shape::node),
                    in_place.copy_of(shape).map(Shape::node)
                );
            }
        }
    }

    #[test]
    fn composition_is_associative() {
        // Three chained operations must give the same answer however the chain
        // is bracketed, or a caller that batches differently gets a different
        // model.
        let (_, s) = shapes(4);
        let (a, b, c, d) = (&s[0], &s[1], &s[2], &s[3]);

        let mut one = History::new();
        one.modify(a, b.clone());
        let mut two = History::new();
        two.modify(b, c.clone());
        let mut three = History::new();
        three.modify(c, d.clone());

        let left = one.then(&two).then(&three);
        let right = one.then(&two.then(&three));

        assert_eq!(left.modified(a).len(), right.modified(a).len());
        assert!(left.modified(a)[0].is_same(&right.modified(a)[0]));
        assert!(left.modified(a)[0].is_same(d));
    }

    #[test]
    fn chaining_a_sequence_matches_folding_it_by_hand() {
        let (_, s) = shapes(4);
        let mut steps = Vec::new();
        for i in 0..3 {
            let mut h = History::new();
            h.modify(&s[i], s[i + 1].clone());
            steps.push(h);
        }
        let chained = History::chain(&steps);
        assert!(chained.modified(&s[0])[0].is_same(&s[3]));
        assert!(History::chain(&[]).is_empty());
    }

    #[test]
    fn inputs_lists_every_shape_the_history_mentions_once() {
        let (_, s) = shapes(3);
        let mut h = History::new();
        h.modify(&s[0], s[1].clone());
        h.generate(&s[0], s[2].clone());
        h.delete(&s[1]);

        let inputs = h.inputs();
        assert_eq!(inputs.len(), 2, "s0 appears twice but is listed once");
        assert!(inputs.iter().any(|x| x.is_same(&s[0])));
        assert!(inputs.iter().any(|x| x.is_same(&s[1])));
    }

    #[test]
    fn a_consumed_shape_still_reports_what_it_generated() {
        // A sweep consumes its profile edge and grows a side face from it. Both
        // facts are true at once, and losing the second loses that face's
        // ancestry, which is what a rebuild needs to find it again.
        let (_, s) = shapes(2);
        let (edge, face) = (&s[0], &s[1]);

        let mut sweep = History::new();
        sweep.generate(edge, face.clone());
        sweep.delete(edge);

        assert!(sweep.is_deleted(edge));
        assert_eq!(
            sweep.generated(edge).len(),
            1,
            "deletion is not the end of the story"
        );

        // And composition must carry it through.
        let composed = sweep.then(&History::identity());
        assert!(composed.is_deleted(edge));
        assert_eq!(composed.generated(edge).len(), 1);
        assert!(composed.generated(edge)[0].is_same(face));
    }

    #[test]
    fn a_modification_withdraws_an_earlier_deletion() {
        // The guard has to run both ways. Clearing modifications on delete but
        // not deletions on modify leaves a history saying both, and two callers
        // reach opposite conclusions from it.
        let (_, s) = shapes(2);
        let mut h = History::new();
        h.delete(&s[0]);
        h.modify(&s[0], s[1].clone());
        assert!(!h.is_deleted(&s[0]));
        assert_eq!(h.modified(&s[0]).len(), 1);
    }

    #[test]
    fn a_primitive_reports_a_history_with_nothing_in_it() {
        // Built from numbers, not from topology: there is nothing to say, and
        // saying nothing is different from failing to say anything.
        let (_, s) = shapes(1);
        let built = Built::from_nothing(s[0].clone());
        assert!(built.history.is_empty());
        assert!(built.shape.is_same(&s[0]));
    }
}
