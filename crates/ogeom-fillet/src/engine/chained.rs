//! A chain of histories composed for a fixed set of shapes, each step
//! reworking only the records it reaches.
//!
//! [`History::then`] reworks every input either history speaks of, so a
//! chain of steps that each record a whole solid, folded one step at a
//! time, reworks every shape of every solid made on the way at every later
//! step. [`Chained`] keeps the records of a fixed set of subjects only, and
//! a step reworks only the subjects whose images or generated shapes the
//! step speaks of.
//!
//! The records it keeps are those the fold gives those subjects. A step's
//! record of an input (`then_for` in `ogeom_algo`) reads nothing but the
//! earlier record of that same input and the step, so the fold told only
//! of a set of subjects keeps, for each of them, the record the whole fold
//! gives it. A subject none of whose images and generated shapes the step
//! records anything of keeps its record unchanged under that rule: its
//! images each trace to themselves and none is deleted or modified, so
//! nothing it becomes changes; none is affected, so its copy stays a copy
//! where it was one; its generated shapes each trace to themselves; and its
//! images generated nothing in the step. Each step is applied to the
//! records it reaches by that same rule, read off the step through the
//! queries [`History`] answers.

use ogeom_algo::History;
use ogeom_core::FastMap;
use ogeom_topo::{SameKey, Shape};

/// One subject's record: what [`History::then`] leaves of it, read
/// through the queries.
struct Record {
    subject: Shape,
    /// [`History::is_deleted`].
    deleted: bool,
    /// A modification is recorded: [`History::modified`] is `images`.
    changed: bool,
    /// [`History::copy_of`] answers `images[0]`.
    copy: bool,
    /// [`History::trace`]: nothing where deleted, the subject itself where
    /// nothing is recorded.
    images: Vec<Shape>,
    /// [`History::generated`].
    generated: Vec<Shape>,
}

/// A history followed by a chain of steps, told only of a fixed set of
/// subjects: for each, the record `start.then(a).then(b)…` gives it.
pub(crate) struct Chained {
    records: Vec<Record>,
    of: FastMap<SameKey, usize>,
    /// Each shape among a record's images, with the records holding it.
    /// Every record holding a shape is listed under it.
    at_images: FastMap<SameKey, Vec<usize>>,
    /// Each shape among a record's generated shapes, likewise.
    at_generated: FastMap<SameKey, Vec<usize>>,
    /// Records reworked and generated shapes traced so far.
    work: usize,
}

/// `record` listed under `shape` in `index`, once in a row.
fn list(index: &mut FastMap<SameKey, Vec<usize>>, shape: &Shape, record: usize) {
    let held = index.entry(SameKey(shape.clone())).or_default();
    if held.last() != Some(&record) {
        held.push(record);
    }
}

impl Chained {
    /// `start` told only of `subjects`.
    pub(crate) fn new(start: &History, subjects: impl IntoIterator<Item = Shape>) -> Self {
        let mut chained = Self {
            records: Vec::new(),
            of: FastMap::default(),
            at_images: FastMap::default(),
            at_generated: FastMap::default(),
            work: 0,
        };
        for subject in subjects {
            let key = SameKey(subject.clone());
            if chained.of.contains_key(&key) {
                continue;
            }
            let at = chained.records.len();
            chained.of.insert(key, at);
            let deleted = start.is_deleted(&subject);
            let changed = !deleted && !start.modified(&subject).is_empty();
            let record = Record {
                deleted,
                changed,
                copy: changed && start.copy_of(&subject).is_some(),
                images: start.trace(&subject).to_vec(),
                generated: start.generated(&subject).to_vec(),
                subject,
            };
            for image in &record.images {
                list(&mut chained.at_images, image, at);
            }
            for made in &record.generated {
                list(&mut chained.at_generated, made, at);
            }
            chained.records.push(record);
        }
        chained
    }

    /// The chain followed by `later`.
    pub(crate) fn then(&mut self, later: &History) {
        if later.is_empty() {
            return;
        }
        // The records `later` reaches: those holding a shape it speaks of
        // among their images, and those holding one it deletes or modifies
        // among their generated shapes (the only change tracing them sees).
        // Each comes off the index and is listed again by what it holds
        // after the step.
        let mut reached: Vec<usize> = Vec::new();
        let mut regenerate: Vec<usize> = Vec::new();
        for input in later.inputs() {
            let traced = later.is_deleted(&input) || !later.modified(&input).is_empty();
            let key = SameKey(input);
            if let Some(held) = self.at_images.remove(&key) {
                reached.extend(held);
            }
            if traced && let Some(held) = self.at_generated.remove(&key) {
                regenerate.extend(held.iter().copied());
                reached.extend(held);
            }
        }
        reached.sort_unstable();
        reached.dedup();
        regenerate.sort_unstable();
        regenerate.dedup();
        for at in reached {
            let remap = regenerate.binary_search(&at).is_ok();
            self.rework(at, later, remap);
        }
    }

    /// Record `at` followed by `later`, as `History::then` reworks one
    /// input; its generated shapes traced through `later` where `remap`
    /// (where it is not, `later` deletes and modifies none of them).
    fn rework(&mut self, at: usize, later: &History, remap: bool) {
        self.work += 1;
        let record = &mut self.records[at];
        let before = std::mem::take(&mut record.images);
        if !record.deleted {
            let changed_later = before
                .iter()
                .any(|a| later.is_deleted(a) || !later.modified(a).is_empty());
            let images: Vec<Shape> = before
                .iter()
                .flat_map(|a| later.trace(a).iter().cloned())
                .collect();
            let copied = (record.copy || !record.changed)
                && before
                    .iter()
                    .all(|a| later.copy_of(a).is_some() || !later.is_affected(a));
            if images.is_empty() {
                record.deleted = true;
                record.changed = false;
                record.copy = false;
            } else if record.changed || changed_later {
                record.changed = true;
                record.copy = copied && images.len() == 1;
            }
            record.images = images;
        }
        if remap {
            let was = std::mem::take(&mut record.generated);
            for made in was {
                self.work += 1;
                let traced = later.is_deleted(&made) || !later.modified(&made).is_empty();
                for image in later.trace(&made) {
                    if traced {
                        list(&mut self.at_generated, image, at);
                    }
                    record.generated.push(image.clone());
                }
            }
        }
        for a in &before {
            for made in later.generated(a) {
                list(&mut self.at_generated, made, at);
                record.generated.push(made.clone());
            }
        }
        for image in &record.images {
            list(&mut self.at_images, image, at);
        }
    }

    /// Where `subject` stands now ([`History::trace`]); `None` where it is
    /// not one of the subjects.
    pub(crate) fn trace(&self, subject: &Shape) -> Option<&[Shape]> {
        let at = *self.of.get(&SameKey(subject.clone()))?;
        Some(&self.records[at].images)
    }

    /// The records reworked and generated shapes traced so far: what the
    /// chain has cost.
    #[cfg_attr(not(test), allow(dead_code, reason = "read by the tests"))]
    pub(crate) fn work(&self) -> usize {
        self.work
    }

    /// The chain as one history: each subject's record, and nothing of any
    /// other shape.
    pub(crate) fn history(&self) -> History {
        let mut out = History::new();
        for record in &self.records {
            if record.deleted {
                out.delete(&record.subject);
            } else if record.changed {
                if record.copy {
                    out.copy(&record.subject, record.images[0].clone());
                } else {
                    for image in &record.images {
                        out.modify(&record.subject, image.clone());
                    }
                }
            }
            for made in &record.generated {
                out.generate(&record.subject, made.clone());
            }
        }
        out
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "test code")]
mod tests {
    use super::*;
    use ogeom_math::Point;
    use ogeom_topo::Model;
    use proptest::prelude::*;

    /// What one step did to one shape of the pool.
    #[derive(Debug, Clone)]
    enum Record {
        Modify(usize, usize),
        Copy(usize, usize),
        Generate(usize, usize),
        Delete(usize),
    }

    fn record(size: usize) -> impl Strategy<Value = Record> {
        prop_oneof![
            (0..size, 0..size).prop_map(|(i, o)| Record::Modify(i, o)),
            (0..size, 0..size).prop_map(|(i, o)| Record::Copy(i, o)),
            (0..size, 0..size).prop_map(|(i, o)| Record::Generate(i, o)),
            (0..size).prop_map(Record::Delete),
        ]
    }

    fn history(records: &[Record], pool: &[Shape]) -> History {
        let mut h = History::new();
        for r in records {
            match *r {
                Record::Modify(i, o) => h.modify(&pool[i], pool[o].clone()),
                Record::Copy(i, o) => h.copy(&pool[i], pool[o].clone()),
                Record::Generate(i, o) => h.generate(&pool[i], pool[o].clone()),
                Record::Delete(i) => h.delete(&pool[i]),
            }
        }
        h
    }

    fn same(a: &[Shape], b: &[Shape]) -> bool {
        a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.is_same(y))
    }

    const POOL: usize = 8;

    proptest! {
        /// A chain of random steps over a few shapes, each shape standing
        /// as input, image and generated shape alike: for each subject the
        /// record the fold of [`History::then`] gives it, and nothing of
        /// any other shape.
        #[test]
        fn a_chain_answers_each_subject_as_the_fold_does(
            start in prop::collection::vec(record(POOL), 0..6),
            steps in prop::collection::vec(prop::collection::vec(record(POOL), 0..6), 0..6),
            subjects in prop::collection::vec(0..POOL, 0..POOL),
        ) {
            let mut model = Model::new();
            #[allow(clippy::cast_precision_loss, reason = "a small pool")]
            let pool: Vec<Shape> = (0..POOL)
                .map(|i| model.add_point(Point::new(i as f64, 0.0, 0.0)))
                .collect();
            let start = history(&start, &pool);
            let subjects: Vec<Shape> = subjects.iter().map(|&i| pool[i].clone()).collect();
            let mut fold = start.clone();
            let mut chain = Chained::new(&start, subjects.iter().cloned());
            for step in &steps {
                let step = history(step, &pool);
                fold = fold.then(&step);
                chain.then(&step);
                for s in &subjects {
                    prop_assert!(same(chain.trace(s).unwrap(), fold.trace(s)));
                }
            }
            let held = chain.history();
            for s in &pool {
                if subjects.iter().any(|x| x.is_same(s)) {
                    prop_assert_eq!(held.is_deleted(s), fold.is_deleted(s));
                    prop_assert!(same(held.modified(s), fold.modified(s)));
                    prop_assert!(same(held.generated(s), fold.generated(s)));
                    prop_assert_eq!(
                        held.copy_of(s).map(Shape::node),
                        fold.copy_of(s).map(Shape::node)
                    );
                } else {
                    prop_assert!(!held.is_affected(s));
                    prop_assert!(chain.trace(s).is_none());
                }
            }
        }
    }
}
