//! The edge chords a shape's faces agree on, and what one face asks of its own edges.

use super::*;

/// How many times the faces across changed edges are drawn again.
pub(super) const SETTLING_ROUNDS: usize = 4;

/// The chords each face of `short` (indices into `faces`) wants its edges
/// drawn at, merged into `finer` where finer than held: the edges whose
/// chord changed.
pub(super) fn refine_short(
    read_model: &Model,
    faces: &[Shape],
    short: &[usize],
    finer: &mut EdgeChords,
    deflection: Deflection,
    kept: Option<&FaceMeshCache>,
    tol: Tolerances,
) -> OgeomResult<ogeom_core::FastSet<u32>> {
    let mut changed: ogeom_core::FastSet<u32> = ogeom_core::FastSet::default();
    // Each face asked against the chords held before any of them answers,
    // so the answers do not hang on the order the faces are taken in.
    // That also lets them be asked side by side; the answers are merged
    // in the faces' order, the first error standing as it would one by one.
    let held = finer.clone();
    let asked: Vec<OgeomResult<Option<EdgeChords>>> =
        ogeom_core::parallel::map_ordered(short, |_, &index| {
            ogeom_core::progress::checkpoint()?;
            let face = &faces[index];
            let Some(node) = read_model.node(face) else {
                return Ok(None);
            };
            let NodeData::Face(data) = node.data() else {
                return Ok(None);
            };
            let Some(surface) = read_model.geometry().surface(data.surface) else {
                return Ok(None);
            };
            face_chords_kept(
                read_model,
                face,
                data.surface,
                surface,
                deflection,
                &held,
                kept,
                tol,
            )
            .map(Some)
        });
    for answer in asked {
        let Some(chords) = answer? else {
            continue;
        };
        for (edge, chord) in chords {
            let held = finer.entry(edge).or_insert(f64::INFINITY);
            if chord < *held {
                *held = chord;
                changed.insert(edge);
            }
        }
    }
    Ok(changed)
}

/// What the first pass over a shape's faces produced: the chords its faces
/// agreed to draw their shared edges to, the meshes drawn at the caller's
/// chord, and the edges whose chord the crossed faces changed after those
/// meshes were drawn; the faces touching one of them are drawn again.
pub(super) struct FirstPass {
    pub(super) finer: EdgeChords,
    pub(super) computed: Vec<OgeomResult<Triangulation>>,
    pub(super) changed: ogeom_core::FastSet<u32>,
    /// The faces that came up short.
    pub(super) short: Vec<usize>,
    /// The chords the meshes were drawn to, before the short faces'.
    pub(super) drawn: EdgeChords,
}

/// Every face drawn once at the caller's deflection, each saying whether
/// the rings it was drawn from crossed themselves, on top of the chords
/// the narrow faces asked for. Nearly none cross, and those faces are
/// finished. A face whose boundary crossed itself needs its edges drawn
/// finer, and so does every face that shares one of them, or the two
/// sides of that edge arrive with a different number of points, which is
/// a worse crack than the sliver the refinement was for. Their chords
/// are folded into the map and the edges that changed are named.
pub(super) fn first_pass(
    read_model: &Model,
    faces: &[Shape],
    deflection: Deflection,
    cache: Option<&FaceMeshCache>,
    tol: Tolerances,
) -> OgeomResult<FirstPass> {
    // `Some(&finer)`, never `None`: a face left to itself refines its own
    // edges, which is right when it is meshed alone and wrong here, where
    // its neighbours must be told to refine the same ones. Every face is
    // drawn at exactly what the caller asked and reports what crossed.
    //
    // Before that, every face's rings are walked at the caller's chord and
    // its width read off them: a face narrower than a few chords wants its
    // edges drawn finer, and so do the faces across those edges. Known
    // before anything is drawn, those chords go into this pass, and the
    // big faces round a thousand small fillets are drawn once rather than
    // once and again. The rings are kept for the faces they still
    // describe: every face none of whose edges the map names.
    let (mut finer, kept) = walk_for_chords(read_model, faces, deflection, tol);
    let touched = |face: &Shape| -> bool {
        ogeom_topo::explore(
            read_model,
            face,
            ogeom_topo::Filter::OfType(ShapeType::Edge),
        )
        .is_ok_and(|es| es.iter().any(|e| finer.contains_key(&e.node().index())))
    };
    // The rings are handed over by the job that draws the face; a shared
    // slice cannot give them away, so each sits behind a lock it is taken
    // from once.
    let jobs: Vec<(&Shape, std::sync::Mutex<Option<Trimming>>)> = faces
        .iter()
        .zip(kept)
        .map(|(face, prep)| {
            let trim = prep.filter(|_| !touched(face));
            (face, std::sync::Mutex::new(trim))
        })
        .collect();
    let first: Vec<OgeomResult<(Triangulation, Verdict)>> =
        ogeom_core::parallel::map_ordered(&jobs, |_, (face, slot)| {
            ogeom_core::progress::checkpoint()?;
            let trim = slot.lock().ok().and_then(|mut held| held.take());
            reporting_kept(
                read_model,
                face,
                deflection,
                Some(&finer),
                &Unstepped::default(),
                trim,
                cache,
                Pass::Agreeing,
                tol,
            )
        });
    let mut computed: Vec<OgeomResult<Triangulation>> = Vec::with_capacity(faces.len());
    let mut crossed: Vec<usize> = Vec::new();
    for (index, one) in first.into_iter().enumerate() {
        match one {
            Ok((mesh, Verdict::Short)) => {
                crossed.push(index);
                computed.push(Ok(mesh));
            }
            Ok((mesh, Verdict::Whole)) => computed.push(Ok(mesh)),
            // Only a last pass turns a face; this one is not.
            Ok((_, Verdict::Turned(at))) => computed.push(Err(face::turned_against(at))),
            Err(e) => computed.push(Err(e)),
        }
    }
    if diag::enabled(Channel::Mesh) && !crossed.is_empty() {
        ogeom_core::diag!(
            Channel::Mesh,
            "REFINE {} of {} faces came up short",
            crossed.len(),
            faces.len()
        );
    }
    // On top of the walk's map, not instead of it: a neighbour drawn again
    // must still draw the edges the walk held finer at that chord, or the
    // two sides of one of them disagree. Only an edge whose chord
    // *changed* sends its faces back.
    let drawn = finer.clone();
    let changed = refine_short(
        read_model, faces, &crossed, &mut finer, deflection, cache, tol,
    )?;
    Ok(FirstPass {
        finer,
        computed,
        changed,
        short: crossed,
        drawn,
    })
}

/// Every face's rings walked at the caller's chord, and the chords the
/// narrow faces want their edges drawn to, agreed across the shape: the
/// finest any face asks of an edge is what every face draws it to.
///
/// The rings are kept for the faces they still describe (every face none
/// of whose edges the map names), so the whole-shape pass draws those once.
fn walk_for_chords(
    read_model: &Model,
    faces: &[Shape],
    deflection: Deflection,
    tol: Tolerances,
) -> (EdgeChords, Vec<Option<Trimming>>) {
    let nothing = EdgeChords::new();
    let prepared: Vec<OgeomResult<Option<Walked>>> =
        ogeom_core::parallel::map_ordered(faces, |_, face| {
            ogeom_core::progress::checkpoint()?;
            let Some(node) = read_model.node(face) else {
                return Ok(None);
            };
            let NodeData::Face(data) = node.data() else {
                return Ok(None);
            };
            let Some(surface) = read_model.geometry().surface(data.surface) else {
                return Ok(None);
            };
            let local = in_own_frame(read_model, face, deflection);
            let trim = trimming_rings(
                read_model,
                face,
                data.surface,
                surface,
                if deflection.sized() {
                    deflection
                } else {
                    local
                },
                &nothing,
                &Unstepped::default(),
                false,
                tol,
            )?;
            let narrow = narrow_chord(surface, &trim.rings, local, tol)
                .map(|chord| agreement_chord(chord, local, deflection));
            Ok(Some((trim, narrow)))
        });
    let mut finer = EdgeChords::new();
    let mut kept: Vec<Option<Trimming>> = Vec::with_capacity(faces.len());
    for (face, one) in faces.iter().zip(prepared) {
        match one {
            Ok(Some((prep, narrow))) => {
                if let Some(chord) = narrow
                    && let Ok(edges) = ogeom_topo::explore(
                        read_model,
                        face,
                        ogeom_topo::Filter::OfType(ShapeType::Edge),
                    )
                {
                    for edge in edges {
                        let held = finer.entry(edge.node().index()).or_insert(chord);
                        *held = held.min(chord);
                    }
                }
                kept.push(Some(prep));
            }
            Ok(None) | Err(_) => kept.push(None),
        }
    }
    (finer, kept)
}

/// Sized faces negotiate in model units. The edge occurrence, not either
/// face, converts the agreed chord to the curve's units.
pub(super) fn agreement_chord(chord: f64, local: Deflection, requested: Deflection) -> f64 {
    if requested.sized() {
        chord * (requested.chord / local.chord)
    } else {
        chord
    }
}

/// How many times a face's boundary may be redrawn finer before its
/// crossing is taken to be something the chord cannot fix.
///
/// Six halvings is a chord sixty-four times tighter than asked. A sliver
/// still crossing itself there is degenerate in a way refinement does not
/// reach (two boundaries genuinely on top of one another), and drawing it
/// a seventh time only spends longer to say so.
const REFINEMENTS: usize = 6;

/// [`face_chords`], through `kept` where there is one: a face is known by
/// its mesh's key at the chords held for its edges, and its answer is kept
/// by where each edge comes in the face's walk, so the same face built
/// again in another model, its edges named afresh, finds it.
#[allow(
    clippy::too_many_arguments,
    reason = "face_chords' own arguments and the cache"
)]
fn face_chords_kept(
    model: &Model,
    face: &Shape,
    id: ogeom_topo::SurfaceId,
    surface: &SurfaceGeometry,
    deflection: Deflection,
    held: &EdgeChords,
    kept: Option<&FaceMeshCache>,
    tol: Tolerances,
) -> OgeomResult<EdgeChords> {
    let walked = || -> Option<Vec<u32>> {
        let mut edges = Vec::new();
        for wire in model.ordered_children_of(face).ok()? {
            for edge in model.ordered_children_of(&wire).ok()? {
                edges.push(edge.node().index());
            }
        }
        Some(edges)
    };
    let (Some(kept), Some(key), Some(walk)) = (
        kept,
        mesh_key(
            model,
            face,
            deflection,
            Some(held),
            &Unstepped::default(),
            Pass::Agreeing,
            tol,
        ),
        walked(),
    ) else {
        return face_chords(model, face, id, surface, deflection, held, tol);
    };
    if let Some(found) = kept.chords(&key)
        && found.len() == walk.len()
    {
        return Ok(walk
            .iter()
            .zip(found)
            .filter_map(|(&edge, chord)| chord.map(|c| (edge, c)))
            .collect());
    }
    let found = face_chords(model, face, id, surface, deflection, held, tol)?;
    // Kept only where the walk names every edge answered for.
    if found.keys().all(|e| walk.contains(e)) {
        kept.keep_chords(key, walk.iter().map(|e| found.get(e).copied()).collect());
    }
    Ok(found)
}

/// What one face needs its own edges drawn with.
///
/// A face narrower than the chord error its boundary is drawn with has a
/// boundary that crosses *itself*: on an arc sliver a few microns wide,
/// drawn at a chord whose sagitta exceeds that width, the inner polyline
/// bulges straight through the outer one, and what reaches the
/// triangulator is not a region at all but disconnected fragments with
/// holes between them, which stop the body meshing closed.
///
/// The deflection a caller asks for bounds how far the mesh may sit from
/// the surface; it is not a licence to hand the triangulator a polygon that
/// crosses itself. Refining *lowers* that error, so this never breaks the
/// caller's bound.
///
/// Only this face's own edges are named, and only when they need it.
pub(super) fn face_chords(
    model: &Model,
    face: &Shape,
    id: ogeom_topo::SurfaceId,
    surface: &SurfaceGeometry,
    deflection: Deflection,
    held: &EdgeChords,
    tol: Tolerances,
) -> OgeomResult<EdgeChords> {
    let requested = deflection;
    let deflection = in_own_frame(model, face, deflection);
    let boundary = if requested.sized() {
        requested
    } else {
        deflection
    };
    let edges: Vec<u32> =
        ogeom_topo::explore(model, face, ogeom_topo::Filter::OfType(ShapeType::Edge))?
            .iter()
            .map(|e| e.node().index())
            .collect();
    // From the chords its edges are already held to: a face whose
    // neighbour drew one of its edges finer is asked about its rings as
    // they are drawn, one rim fine and the rest as they were, which is
    // where a narrow strip's coarse rim sags over its fine one. A chord
    // only ever comes down.
    let mut finer: EdgeChords = edges
        .iter()
        .filter_map(|e| held.get(e).map(|c| (*e, *c)))
        .collect();
    let lower = |finer: &mut EdgeChords, chord: f64| {
        let chord = agreement_chord(chord, deflection, requested);
        for edge in &edges {
            let at = finer.entry(*edge).or_insert(chord);
            *at = at.min(chord);
        }
    };
    let mut chord = deflection.chord;
    let none = Unstepped::default();
    // A face narrower than a few chords first: its edges drawn to a
    // fraction of its width, so the boundary's sag is small against it.
    let first = trimming_rings(
        model, face, id, surface, boundary, &finer, &none, false, tol,
    )?
    .rings;
    if let Some(want) = narrow_chord(surface, &first, deflection, tol) {
        chord = want;
        lower(&mut finer, chord);
    }
    for _ in 0..=REFINEMENTS {
        let rings = trimming_rings(
            model, face, id, surface, boundary, &finer, &none, false, tol,
        )?
        .rings;
        // Only the verdict is read: where the rings crossed, the mesh
        // inside them is not drawn.
        let planar = region_mesh(
            &rings,
            surface,
            deflection,
            rim_holds(model, face, deflection, tol)?,
            Upto::Crossing,
            tol,
        )?;
        if !planar.crossed && planar.triangles.len() >= planar.boundary_triangles {
            break;
        }
        chord *= 0.5;
        lower(&mut finer, chord);
    }
    Ok(finer)
}

/// How many chords wide a face must be for its edges to be drawn at the
/// caller's chord; narrower, they are drawn at the width over this.
///
/// The boundary of a face drawn at chord `c` sags up to `c` between its
/// points, and a triangle from that boundary across the face to the
/// other side stands off the surface by the sag. On a face `w` wide that
/// is `c / w` of the way to standing on end; held to a quarter, the
/// triangles lean at most fourteen degrees.
const NARROW: f64 = 4.0;

/// The chord a face narrower than [`NARROW`] chords wants its edges drawn
/// to, `None` for a face wide enough at the caller's.
///
/// Width is the rings' chart extent each way scaled by the mean tangent
/// length that way, the smaller of the two: right for a strip along a
/// chart axis, an over-estimate for one across the chart, which then
/// keeps the caller's chord.
pub(super) fn narrow_chord(
    surface: &SurfaceGeometry,
    rings: &[Vec<Point2>],
    deflection: Deflection,
    tol: Tolerances,
) -> Option<f64> {
    let (lo, hi) = chart_extent(rings);
    if !(lo.x.is_finite() && hi.x.is_finite() && lo.y.is_finite() && hi.y.is_finite()) {
        return None;
    }
    let (mut du, mut dv, mut n) = (0.0_f64, 0.0_f64, 0usize);
    for i in 0..=2 {
        for j in 0..=2 {
            let u = lo.x + (hi.x - lo.x) * (0.25 + 0.25 * f64::from(i));
            let v = lo.y + (hi.y - lo.y) * (0.25 + 0.25 * f64::from(j));
            if let Ok((a, b)) = surface.d1_at(u, v, tol) {
                du += a.magnitude();
                dv += b.magnitude();
                n += 1;
            }
        }
    }
    if n == 0 {
        return None;
    }
    #[allow(clippy::cast_precision_loss)]
    let width = ((hi.x - lo.x) * du / n as f64).min((hi.y - lo.y) * dv / n as f64);
    if !width.is_finite() || width <= tol.confusion() || width >= deflection.chord * NARROW {
        return None;
    }
    Some(width / NARROW)
}

/// Whether every edge of `face` is already held to `want` or finer.
pub(super) fn edges_already_at(model: &Model, face: &Shape, finer: &EdgeChords, want: f64) -> bool {
    ogeom_topo::explore(model, face, ogeom_topo::Filter::OfType(ShapeType::Edge)).is_ok_and(
        |edges| {
            edges
                .iter()
                .all(|e| finer.get(&e.node().index()).is_some_and(|&c| c <= want))
        },
    )
}
