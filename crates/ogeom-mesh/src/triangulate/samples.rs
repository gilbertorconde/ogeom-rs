//! Edge samples drawn once while a model is read, for callers that draw
//! many faces of one model: each edge is drawn by every face it bounds,
//! and again by every draw that asks for those faces.

use super::*;

/// Where each edge of one model is sampled, by deflection, kept for as long
/// as the model is borrowed.
///
/// An edge's samples are its polyline's parameters ([`edge_polyline`]):
/// what its 3D curve and the pcurves it carries give at a deflection and
/// tolerances, read from nothing else. While the model is borrowed nothing
/// of it can change, so an edge node asked again at the same deflection is
/// handed the samples drawn the first time, the same values drawing it
/// again gives. Only draws made inside [`EdgeSamples::scope`] read and fill
/// the store, and only for the model and tolerances it was made for; any
/// other draw is made as before.
#[doc(hidden)]
pub struct EdgeSamples<'m> {
    held: std::sync::Arc<Held>,
    model: core::marker::PhantomData<&'m Model>,
}

impl core::fmt::Debug for EdgeSamples<'_> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("EdgeSamples").finish_non_exhaustive()
    }
}

struct Held {
    /// The address of the borrowed model: while it is borrowed no other
    /// model can stand there.
    model: usize,
    tol: Tolerances,
    drawn: std::sync::Mutex<ogeom_core::FastMap<Key, Samples>>,
}

/// Placed endpoints determine sized splits, even under a rigid rotation.
type Key = (u32, Option<ogeom_topo::Location>, [u64; 4], [usize; 2]);

/// What [`edge_polyline`] gives an edge: its parameters and whether they
/// keep to the deflection, or nothing for an edge with no 3D curve.
type Samples = Option<(Vec<f64>, crate::discretize::Stops)>;

std::thread_local! {
    static SCOPED: core::cell::RefCell<Option<std::sync::Arc<Held>>> =
        const { core::cell::RefCell::new(None) };
}

impl<'m> EdgeSamples<'m> {
    /// An empty store for the edges of `model` drawn at `tol`.
    #[must_use]
    pub fn new(model: &'m Model, tol: Tolerances) -> Self {
        Self {
            held: std::sync::Arc::new(Held {
                model: std::ptr::from_ref(model).addr(),
                tol,
                drawn: std::sync::Mutex::default(),
            }),
            model: core::marker::PhantomData,
        }
    }

    /// Run `f` with the edges drawn on this thread read from and kept in
    /// this store. A caller fanning work out to other threads opens the
    /// scope on each of them.
    pub fn scope<R>(&self, f: impl FnOnce() -> R) -> R {
        struct Restore(Option<std::sync::Arc<Held>>);
        impl Drop for Restore {
            fn drop(&mut self) {
                let outer = self.0.take();
                SCOPED.with(|scoped| *scoped.borrow_mut() = outer);
            }
        }
        let _restore = Restore(SCOPED.with(|scoped| {
            scoped
                .borrow_mut()
                .replace(std::sync::Arc::clone(&self.held))
        }));
        f()
    }
}

/// [`edge_polyline`]'s samples for the edge at `node`, from the store in
/// scope where it is for this model and these tolerances.
pub(super) fn edge_samples(
    model: &Model,
    edge: &Shape,
    data: &ogeom_topo::EdgeData,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Samples> {
    let draw = || -> OgeomResult<Samples> {
        Ok(edge_polyline(model, edge, data, deflection, tol)?
            .map(|(line, stops)| (line.parameters, stops)))
    };
    let held = SCOPED.with(|scoped| {
        scoped
            .borrow()
            .as_ref()
            .filter(|held| held.model == std::ptr::from_ref(model).addr() && held.tol == tol)
            .map(std::sync::Arc::clone)
    });
    let Some(held) = held else {
        return draw();
    };
    // Every field of the deflection, so one added later cannot go unread.
    let Deflection {
        chord,
        angular,
        min_edge,
        max_edge,
        min_segments,
        max_segments,
    } = deflection;
    let key = (
        edge.node().index(),
        deflection.sized().then(|| edge.location().clone()),
        [
            chord.to_bits(),
            angular.to_bits(),
            min_edge.unwrap_or_default().to_bits(),
            max_edge.unwrap_or_default().to_bits(),
        ],
        [min_segments, max_segments],
    );
    let lock = || {
        held.drawn
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    };
    if let Some(known) = lock().get(&key) {
        return Ok(known.clone());
    }
    // Drawn outside the lock: two threads missing the same edge both draw
    // it, and the second store replaces the first with the same samples.
    let samples = draw()?;
    lock().insert(key, samples.clone());
    Ok(samples)
}
