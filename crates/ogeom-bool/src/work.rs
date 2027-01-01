//! Counts of the work a boolean does, for the workspace's own tests: a
//! measure of what a boolean reaches that, unlike its time, does not move
//! with the machine it runs on. Present only with the `test-hooks` feature.

use std::cell::Cell;

/// What the booleans run on one thread did, summed. Every count sums over
/// every run a boolean makes, the runs it retries or runs again with a
/// crossing snapped included.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Work {
    /// Faces gathered into the general fuse, both operands', each time one
    /// is run.
    pub faces_gathered: usize,
    /// Pairs of faces whose boxes meet, each asked for its sections.
    pub face_pairs: usize,
    /// Pairs of faces whose exact section had no chart image on one of
    /// them, marched instead.
    pub marched_pairs: usize,
    /// Sections between two surfaces solved, rather than taken from an
    /// answer to the same question asked before.
    pub sections_solved: usize,
    /// Pairs of faces whose findings were taken from a run before that
    /// asked the same pair to the bit, rather than found again.
    pub pairs_shared: usize,
    /// Distinct faces written out into the store the runs share pairs
    /// through, each once however many pairs it is in.
    pub faces_written: usize,
    /// Bytes of the questions the shared pairs are kept under, each
    /// counted once when kept.
    pub question_bytes: usize,
    /// Pieces the gathered faces were split into and classified.
    pub pieces: usize,
    /// Cuts made by trimming the faces a tool's wedges sit on, with no
    /// general fuse.
    pub seated_cuts: usize,
    /// Unions made by trimming the faces a tool's wedges sit on, with no
    /// general fuse.
    pub seated_fills: usize,
    /// Attempts made with contacts ended where their curves part by the
    /// radius they hold to, the last a refused boolean is retried with.
    pub stated_retries: usize,
    /// The widest tolerance any section between the two operands states,
    /// over every general fuse run.
    pub widest_section: f64,
    /// Booleans run again with a drill's crossing snapped onto the corner
    /// it was kept apart from, the rebuild having folded the two anyway.
    pub apart_reruns: usize,
    /// Strand uses the kept pieces' neighbours were looked up among: for
    /// each strand of a piece read for the sliver exception, every kept
    /// piece along that strand.
    pub strand_pairs: usize,
    /// Boundaries of one operand prepared to read the other's vertices
    /// against, in asking whether either solid lies within the other.
    pub nesting_boundaries: usize,
    /// Pairs of strand ends on one face the weld between ends asks
    /// whether they join.
    pub weld_pairs: usize,
    /// Vertices of the face read for those pairs, for whether both ends
    /// stand within one.
    pub weld_vertex_reads: usize,
}

thread_local! {
    static COUNTED: Cell<Work> = const {
        Cell::new(Work {
            faces_gathered: 0,
            face_pairs: 0,
            marched_pairs: 0,
            sections_solved: 0,
            pairs_shared: 0,
            faces_written: 0,
            question_bytes: 0,
            pieces: 0,
            seated_cuts: 0,
            seated_fills: 0,
            stated_retries: 0,
            widest_section: 0.0,
            apart_reruns: 0,
            strand_pairs: 0,
            nesting_boundaries: 0,
            weld_pairs: 0,
            weld_vertex_reads: 0,
        })
    };
    static UNSEATED: Cell<bool> = const { Cell::new(false) };
    static SNAPPED: Cell<bool> = const { Cell::new(false) };
    static APART_REFUSED: Cell<bool> = const { Cell::new(false) };
    static FILL_REFUSED: Cell<bool> = const { Cell::new(false) };
    static UNTURNED: Cell<bool> = const { Cell::new(false) };
    static TURN_REFUSED: Cell<usize> = const { Cell::new(0) };
}

/// Run `f` and count the work the booleans it runs on this thread do.
pub fn counted<R>(f: impl FnOnce() -> R) -> (R, Work) {
    COUNTED.set(Work::default());
    let out = f();
    (out, COUNTED.take())
}

/// Add to the count on this thread.
pub(crate) fn add(f: impl FnOnce(&mut Work)) {
    let mut work = COUNTED.get();
    f(&mut work);
    COUNTED.set(work);
}

/// Run `f` with every cut [`cut_seated`](crate::cut_seated) is asked for
/// made by the general fuse, as [`cut`](crate::cut) makes it, and every
/// union [`fuse_seated`](crate::fuse_seated) is asked for as
/// [`fuse`](crate::fuse) makes it.
pub fn unseated<R>(f: impl FnOnce() -> R) -> R {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            UNSEATED.set(self.0);
        }
    }
    let _restore = Restore(UNSEATED.replace(true));
    f()
}

/// Whether the seated cuts and unions on this thread are left to the
/// general fuse.
pub(crate) fn is_unseated() -> bool {
    UNSEATED.get()
}

/// Run `f` with every crossing a boolean on this thread kept apart from a
/// corner taken as folded into it by the rebuild: each such boolean runs
/// again with its crossings snapped onto their corners.
pub fn snapped<R>(f: impl FnOnce() -> R) -> R {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            SNAPPED.set(self.0);
        }
    }
    let _restore = Restore(SNAPPED.replace(true));
    f()
}

/// Whether every crossing kept apart is taken as folded.
pub(crate) fn is_snapped() -> bool {
    SNAPPED.get()
}

/// Run `f` with every boolean on this thread taking a run that kept a
/// crossing apart from a corner as refused, as where the rebuild cannot
/// close it.
pub fn apart_refused<R>(f: impl FnOnce() -> R) -> R {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            APART_REFUSED.set(self.0);
        }
    }
    let _restore = Restore(APART_REFUSED.replace(true));
    f()
}

/// Whether a run that kept a crossing apart is taken as refused.
pub(crate) fn is_apart_refused() -> bool {
    APART_REFUSED.get()
}

/// Run `f` with every fill on this thread that kept a crossing apart from
/// a corner refusing once its sections are paved, before the rest of the
/// fill.
pub fn fill_refused<R>(f: impl FnOnce() -> R) -> R {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            FILL_REFUSED.set(self.0);
        }
    }
    let _restore = Restore(FILL_REFUSED.replace(true));
    f()
}

/// Whether a fill that kept a crossing apart refuses.
pub(crate) fn is_fill_refused() -> bool {
    FILL_REFUSED.get()
}

/// Run `f` with every boolean on this thread taking its operands on the
/// charts they come with: no ball or sphere face is restated on a chart
/// whose poles stand clear of the other operand.
pub fn unturned<R>(f: impl FnOnce() -> R) -> R {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            UNTURNED.set(self.0);
        }
    }
    let _restore = Restore(UNTURNED.replace(true));
    f()
}

/// Whether the booleans on this thread take their operands on the charts
/// they come with.
pub(crate) fn is_unturned() -> bool {
    UNTURNED.get()
}

/// Run `f` with every boolean on this thread that restates a ball or a
/// sphere face on a chart whose poles stand clear taking the run on the
/// best such chart as refused, as if the turned operands had not resolved
/// there: the next best is then tried.
pub fn turn_refused<R>(f: impl FnOnce() -> R) -> R {
    turns_refused(1, f)
}

/// [`turn_refused`], with the runs on the `count` best charts taken as
/// refused.
pub fn turns_refused<R>(count: usize, f: impl FnOnce() -> R) -> R {
    struct Restore(usize);
    impl Drop for Restore {
        fn drop(&mut self) {
            TURN_REFUSED.set(self.0);
        }
    }
    let _restore = Restore(TURN_REFUSED.replace(count));
    f()
}

/// Whether the booleans on this thread take the run on the chart of rank
/// `rank` (the best at 0) as refused.
pub(crate) fn is_turn_refused(rank: usize) -> bool {
    rank < TURN_REFUSED.get()
}
