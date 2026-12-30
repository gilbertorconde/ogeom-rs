//! One face drawn: its passes and verdicts, drums and cones between rims, surface folds.

use super::boundary::LOOSE_SHARE;
use super::*;

/// [`triangulate_reporting_from`], through `kept` where there is one.
#[allow(
    clippy::too_many_arguments,
    reason = "the pass's settings, each passed through once"
)]
pub(super) fn reporting_kept(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    finer: Option<&EdgeChords>,
    unstepped: &Unstepped,
    prepared: Option<Trimming>,
    kept: Option<&FaceMeshCache>,
    pass: Pass,
    tol: Tolerances,
) -> OgeomResult<(Triangulation, Verdict)> {
    let Some(kept) = kept else {
        return triangulate_reporting_from(
            model, face, deflection, finer, unstepped, prepared, pass, tol,
        );
    };
    let key = mesh_key(model, face, deflection, finer, unstepped, pass, tol);
    if let Some(key) = &key
        && let Some(found) = kept.get(key)
    {
        return Ok(found);
    }
    let found = triangulate_reporting_from(
        model, face, deflection, finer, unstepped, prepared, pass, tol,
    )?;
    if let Some(key) = key {
        kept.put(key, found.clone());
    }
    Ok(found)
}

/// What one pass over a face found.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Verdict {
    /// The boundary enclosed a region and it was drawn.
    Whole,
    /// The boundary crossed itself: what came back is fragments, or nothing.
    /// The edges want drawing finer.
    Short,
    /// On its last pass, a triangle beside a loose vertex still turned
    /// against the face, at this point: drawn again with the face's
    /// vertices [`Unstepped`] where every face holding them can be, and
    /// refused where not.
    Turned(Point),
}

impl Verdict {
    /// The refusal of a face whose triangles turned against it.
    pub(super) fn refuse_turned(self) -> OgeomResult<()> {
        match self {
            Self::Turned(point) => Err(turned_against(point)),
            Self::Whole | Self::Short => Ok(()),
        }
    }
}

/// The refusal of a face whose triangles turn against it at `point`.
pub(super) fn turned_against(point: Point) -> ogeom_core::OgeomError {
    ogeom_core::ogeom_err!(
        NotDone,
        "the face's triangles beside a loose vertex turn against its surface at ({}, {}, {})",
        point.x,
        point.y,
        point.z
    )
}

/// Whether a pass over a face is the last it gets.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Pass {
    /// Drawn again at finer chords if it comes up short: a boundary drawn
    /// coarsely enough to cross itself is drawn finer, not taken apart.
    Agreeing,
    /// Not drawn again: a ring still crossing itself sheds its tails (see
    /// [`crate::tails`]) if that leaves it whole.
    Last,
}

/// One face, with the finer edge chords the whole shape agreed on.
///
/// `None` means this face is being meshed on its own and may work out its
/// own: alone it has no neighbour to disagree with. The vertices in
/// `unstepped` are drawn without their edges' steps.
pub(super) fn triangulate_with(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    finer: Option<&EdgeChords>,
    unstepped: &Unstepped,
    kept: Option<&FaceMeshCache>,
    tol: Tolerances,
) -> OgeomResult<Triangulation> {
    let (mut mesh, mut verdict) = reporting_kept(
        model,
        face,
        deflection,
        finer,
        unstepped,
        None,
        kept,
        Pass::Last,
        tol,
    )?;
    // Alone, the face has no neighbour to draw its edges alike with, and
    // drops every step of its own.
    if finer.is_none() && matches!(verdict, Verdict::Turned(_)) {
        let unstepped: Unstepped =
            ogeom_topo::explore(model, face, ogeom_topo::Filter::OfType(ShapeType::Vertex))?
                .iter()
                .map(|v| v.node().index())
                .collect();
        (mesh, verdict) = reporting_kept(
            model,
            face,
            deflection,
            None,
            &unstepped,
            None,
            kept,
            Pass::Last,
            tol,
        )?;
    }
    verdict.refuse_turned()?;
    if verdict == Verdict::Short && mesh.triangles.is_empty() {
        ogeom_bail!(
            NotDone,
            "the face's boundary enclosed no triangulable region"
        );
    }
    Ok(mesh)
}

/// The surface's unit normal at `(u, v)`, or where the surface is
/// degenerate there (a cone's apex, a sphere's pole, a patch's collapsed
/// corner), the normal a step inside along the vertex's own column.
///
/// A degenerate point has no normal of its own, and `None` for it would
/// shade the vertex black and drag every normal it is welded with towards
/// nothing. It has a *limit* normal along any line approaching
/// it: the apex of a cone seen up one ruling is that ruling's normal, and
/// a mesh vertex at the apex carries the `u` of the ruling it closes. The
/// step is a millionth of the domain towards its middle, first along
/// `v`, then `u`, then both; `None` only where all three are degenerate.
pub(super) fn limit_normal(
    surface: &SurfaceGeometry,
    u: f64,
    v: f64,
    tol: Tolerances,
) -> Option<Vector> {
    if let Ok(n) = surface.normal_at(u, v, tol) {
        return Some(n.vector());
    }
    let ((ua, ub), (va, vb)) = surface.domain();
    let su = if u < f64::midpoint(ua, ub) { 1.0 } else { -1.0 };
    let sv = if v < f64::midpoint(va, vb) { 1.0 } else { -1.0 };
    // Widening steps: a patch whose corner collapses with its tangent
    // (the control rows drawn together and the next row too) is degenerate
    // to first order for a stretch, and a millionth of the domain is still
    // inside it; on a sphere a millimetre across the tangents a millionth
    // in from the pole cross to less than a direction resolves. A
    // hundredth of the domain is past both, and on a patch that small the
    // normal there is the corner's for every purpose.
    for scale in [1e-6, 1e-4, 1e-2] {
        let du = (ub - ua).abs().max(f64::EPSILON) * scale * su;
        let dv = (vb - va).abs().max(f64::EPSILON) * scale * sv;
        let found = [(u, v + dv), (u + du, v), (u + du, v + dv)]
            .into_iter()
            .find_map(|(nu, nv)| surface.normal_at(nu, nv, tol).ok().map(|n| n.vector()));
        if found.is_some() {
            return found;
        }
    }
    None
}

/// One face, and whether the rings it was built from crossed themselves.
///
/// The flag is how the shape-wide pass learns which faces need their edges
/// drawn finer without building every face's rings twice: the rings are
/// already in hand here, and the sweep over them is the only extra cost a
/// face that does not cross ever pays.
pub(super) fn triangulate_reporting(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    finer: Option<&EdgeChords>,
    tol: Tolerances,
) -> OgeomResult<(Triangulation, Verdict)> {
    triangulate_reporting_from(
        model,
        face,
        deflection,
        finer,
        &Unstepped::default(),
        None,
        Pass::Agreeing,
        tol,
    )
}

/// A face's rings walked ahead of drawing, and the chord its edges want
/// if it is narrower than a few of the caller's.
pub(super) type Walked = (Trimming, Option<f64>);

/// How a drum or a cone is drawn between its rims, by what its rims say
/// of the face. Its two rims alone where every edge keeps to the face
/// within a hundredth of the chord and meets its neighbour across a
/// crease. A row of the face's own through its middle where an edge
/// strays further, as a fitted intersection in the file does, or the face
/// runs on smoothly into another curved one: drawn from its rims alone, a
/// face shows the rims' slop instead of itself, and at a smooth seam no
/// crease in the mesh says where it ends. Every fourth column of that row
/// where it runs on smoothly into a flat face only.
pub(super) fn rim_holds(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Rows> {
    use ogeom_geom::{Curve2d as _, Surface as _};
    let mut rows = Rows::Ends;
    for edge in ogeom_topo::explore(model, face, ogeom_topo::Filter::OfType(ShapeType::Edge))? {
        let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            continue;
        };
        if data.tolerance.get() > deflection.chord * RIM_SLOP {
            return Ok(Rows::Full);
        }
        // The two faces' normals at the edge's middle, each read through
        // its own pcurve: whether the face runs on smoothly across it, and
        // into a flat face or a curved one.
        let mut normals = Vec::new();
        for repr in &data.representations {
            if let ogeom_topo::EdgeRepr::PCurve {
                curve,
                surface,
                range,
                ..
            } = repr
                && let (Some(c), Some(s)) = (
                    model.geometry().pcurve(*curve),
                    model.geometry().surface(*surface),
                )
                && let Ok(uv) = c.point_at(f64::midpoint(range.0, range.1), tol)
                && let Ok(n) = s.normal_at(uv.x, uv.y, tol)
            {
                normals.push((
                    *surface,
                    n,
                    matches!(s.kind(), ogeom_geom::SurfaceKind::Plane),
                ));
            }
        }
        for (i, (sa, na, pa)) in normals.iter().enumerate() {
            for (sb, nb, pb) in &normals[i + 1..] {
                if sa != sb && na.dot(*nb).abs() > SMOOTH_RIM {
                    if *pa || *pb {
                        rows = Rows::Sparse;
                    } else {
                        return Ok(Rows::Full);
                    }
                }
            }
        }
    }
    Ok(rows)
}

/// The widest tolerance of a face's edges and vertices: how far apart two
/// stretches of its boundary may stand and be one.
fn widest_tolerance(model: &Model, face: &Shape) -> OgeomResult<f64> {
    let mut widest = 0.0_f64;
    for kind in [ShapeType::Edge, ShapeType::Vertex] {
        for shape in ogeom_topo::explore_unique(model, face, kind)? {
            widest = widest.max(model.tolerance_of(&shape)?.map_or(0.0, |t| t.get()));
        }
    }
    Ok(widest)
}

/// `planar` with each tail's strip added, wound to meet the region across
/// the chord at the tail's mouth; `None` where the region does not hold
/// that chord.
fn with_strips(mut planar: PlanarMesh, strips: &[crate::tails::Strip]) -> Option<PlanarMesh> {
    let key = |p: Point2| (p.x.to_bits(), p.y.to_bits());
    let mut index: ogeom_core::FastMap<(u64, u64), u32> = ogeom_core::FastMap::default();
    for (i, &(u, v)) in planar.parameters.iter().enumerate() {
        index.insert(key(Point2::new(u, v)), u32::try_from(i).ok()?);
    }
    let mut sides: ogeom_core::FastSet<(u32, u32)> = ogeom_core::FastSet::default();
    for t in &planar.triangles {
        for k in 0..3 {
            sides.insert((t[k], t[(k + 1) % 3]));
        }
    }
    for strip in strips {
        let (from, to) = (
            *index.get(&key(strip.mouth.0))?,
            *index.get(&key(strip.mouth.1))?,
        );
        // The strip walks its mouth from `to` back to `from`; the region
        // must walk it the other way.
        let turned = if sides.contains(&(from, to)) {
            false
        } else if sides.contains(&(to, from)) {
            true
        } else {
            return None;
        };
        for triangle in &strip.triangles {
            let mut corners = [0_u32; 3];
            for (corner, p) in corners.iter_mut().zip(triangle) {
                *corner = match index.get(&key(*p)) {
                    Some(&i) => i,
                    None => {
                        let i = u32::try_from(planar.parameters.len()).ok()?;
                        planar.parameters.push((p.x, p.y));
                        index.insert(key(*p), i);
                        i
                    }
                };
            }
            planar.triangles.push(if turned {
                [corners[0], corners[2], corners[1]]
            } else {
                corners
            });
        }
    }
    Some(planar)
}

/// How a drum or a cone is drawn between its rims.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Rows {
    /// A row through its middle, a point on every column.
    Full,
    /// That row with a point on every fourth column.
    Sparse,
    /// Its two rims alone.
    Ends,
}

/// The cosine of the turn under which two faces meet smoothly at an edge:
/// thirty degrees, the converter's crease.
const SMOOTH_RIM: f64 = 0.866_025_403_784_438_6;

/// How far an edge may stray from its face, against the chord, and the
/// face still be drawn from its rims alone: a hundredth.
const RIM_SLOP: f64 = 1e-2;

/// The deflection a face is drawn to in its own frame: the caller's chord
/// is a distance where the face stands, and a placement that scales the
/// face scales every chord drawn before it with it.
pub(super) fn in_own_frame(model: &Model, face: &Shape, deflection: Deflection) -> Deflection {
    let scale = face
        .transform(model.datums())
        .map_or(1.0, |t| t.scale_factor().abs());
    if scale > 0.0 && scale.is_finite() && (scale - 1.0).abs() > f64::EPSILON {
        Deflection {
            chord: deflection.chord / scale,
            min_edge: deflection.min_edge.map(|min| min / scale),
            max_edge: deflection.max_edge.map(|max| max / scale),
            ..deflection
        }
    } else {
        deflection
    }
}

/// [`triangulate_reporting`] with the rings already walked, where the
/// caller has them and none of the face's edges were told to draw finer
/// since; the rings depend on nothing else.
///
/// A face that comes out empty under [`Deflection::min_edge`] on its last
/// pass is refused where the floor is what emptied it: the same pass drawn
/// without the floor has triangles. An earlier pass the floor empties comes
/// up short, to be drawn finer. Where it has none either, the floor changed
/// nothing, and the face goes on as it would without one: a pass that
/// came up short to its finer retry.
#[allow(
    clippy::too_many_arguments,
    reason = "the pass's settings, each passed through once"
)]
fn triangulate_reporting_from(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    finer: Option<&EdgeChords>,
    unstepped: &Unstepped,
    prepared: Option<Trimming>,
    pass: Pass,
    tol: Tolerances,
) -> OgeomResult<(Triangulation, Verdict)> {
    let drawn = drawn_reporting(
        model, face, deflection, finer, unstepped, prepared, pass, tol,
    )?;
    if deflection.min_edge.is_some() && drawn.0.triangles.is_empty() {
        let unfloored = Deflection {
            min_edge: None,
            ..deflection
        };
        if drawn_reporting(model, face, unfloored, finer, unstepped, None, pass, tol)
            .is_ok_and(|(mesh, _)| !mesh.triangles.is_empty())
        {
            // A pass that is not the last is drawn again finer, where the
            // floor may leave the face whole: only the last pass refuses.
            if pass == Pass::Agreeing {
                return Ok((drawn.0, Verdict::Short));
            }
            ogeom_bail!(NotDone, "min_edge collapsed the face to an empty mesh");
        }
    }
    Ok(drawn)
}

/// One pass over a face, as [`triangulate_reporting_from`] asks for it.
#[allow(
    clippy::too_many_arguments,
    reason = "the pass's settings, each passed through once"
)]
fn drawn_reporting(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    finer: Option<&EdgeChords>,
    unstepped: &Unstepped,
    prepared: Option<Trimming>,
    pass: Pass,
    tol: Tolerances,
) -> OgeomResult<(Triangulation, Verdict)> {
    deflection.validate()?;
    if model.kind_of(face)? != ShapeType::Face {
        ogeom_bail!(Construction, "expected a face");
    }
    let requested = deflection;
    let deflection = in_own_frame(model, face, deflection);
    let boundary = if requested.sized() {
        requested
    } else {
        deflection
    };
    let Some(node) = model.node(face) else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    let NodeData::Face(data) = node.data() else {
        ogeom_bail!(Construction, "face node holds no face data");
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };
    let placement = face.transform(model.datums())?;

    let own;
    let finer = match finer {
        Some(shared) => shared,
        None => {
            own = face_chords(
                model,
                face,
                data.surface,
                surface,
                boundary,
                &EdgeChords::new(),
                tol,
            )?;
            &own
        }
    };
    let phase = Instant::now();
    let Trimming {
        rings: uv,
        anchors,
        met,
        walked,
        ..
    } = match prepared {
        Some(trim) => trim,
        None => trimming_rings(
            model,
            face,
            data.surface,
            surface,
            boundary,
            finer,
            unstepped,
            false,
            tol,
        )?,
    };
    let rings_ms = phase.elapsed().as_secs_f64() * 1e3;
    if uv.is_empty() {
        // Bounded, and bounding next to nothing: a sliver whose sides are
        // one line in the chart. It is drawn as a fan across each ring its
        // edges walked, at the points its neighbours share along those
        // edges, so the whole mesh still closes over it.
        let reversed = face.orientation() == Orientation::Reversed;
        let mut fan = sliver_fan(&walked, surface, &placement, reversed, tol);
        if requested.min_edge.is_some() || requested.max_edge.is_some() {
            fan.deflection_met &= met;
        }
        sizing::check_mesh(&fan, requested)?;
        name_turned(&mut fan, surface, &placement, reversed, tol)?;
        return Ok((fan, Verdict::Whole));
    }
    let phase = Instant::now();
    // Boundary vertices take their positions from their edges' own curves
    // (the shared authority), keyed by their exact parameter-space bits.
    let mut anchored: ogeom_core::FastMap<(u64, u64), Point> = ogeom_core::FastMap::default();
    for (ring, ring_anchor) in uv.iter().zip(&anchors) {
        for (p, a) in ring.iter().zip(ring_anchor) {
            if let Some(point) = a {
                anchored.insert((p.x.to_bits(), p.y.to_bits()), *point);
            }
        }
    }

    let rows = rim_holds(model, face, deflection, tol)?;
    let admission = SphereTrim::of(model, face, surface, &uv, tol)?;
    let world = requested.sized().then_some(sizing::World {
        requested,
        placement: &placement,
        anchors: &anchored,
    });
    let mut planar = region_mesh_admitted(
        &uv,
        surface,
        deflection,
        rows,
        Upto::Whole,
        &admission,
        world,
        tol,
    )?;
    // A ring that crosses itself where it runs out and back along its own
    // way bounds nothing over that stretch: the tail comes off and is drawn
    // as a strip at its edges' points, where the rest triangulates whole.
    let mut drawn = None;
    if planar.crossed
        && pass == Pass::Last
        && let Some(peeled) = crate::tails::peel(
            &uv,
            surface,
            &placement,
            widest_tolerance(model, face)?,
            tol,
        )?
    {
        let again = region_mesh_admitted(
            &peeled.rings,
            surface,
            deflection,
            rows,
            Upto::Whole,
            &admission,
            world,
            tol,
        )?;
        if !again.crossed
            && let Some(joined) = with_strips(again, &peeled.strips)
        {
            planar = joined;
            drawn = Some(peeled.rings);
        }
    }
    let drawn = drawn.as_ref().unwrap_or(&uv);
    let capped = planar.capped;
    let region_ms = phase.elapsed().as_secs_f64() * 1e3;
    let phase = Instant::now();

    // Boundary-only triangulation checks the exact count before interior
    // points can hide missing triangles. Its minimum includes shared junctions
    // between touching lobes, which reduce the simple polygon's count.
    // Filtering degenerate triangles must still leave that minimum.
    //
    // And a face narrower than a few chords is short too, whatever its
    // count: drawn at the caller's chord its boundary sags by more than
    // the face is wide, and every triangle across the width stands off the
    // surface by that sag. Its edges want a chord under the width, which
    // is [`face_chords`]' first move; it is asked here so the whole-shape
    // pass tells the neighbours to draw those edges finer too.
    let boundary: usize = drawn.iter().map(Vec::len).sum();
    let narrow = narrow_chord(surface, drawn, deflection, tol)
        .map(|want| chords::agreement_chord(want, deflection, requested))
        .is_some_and(|want| !edges_already_at(model, face, finer, want));
    let mut crossed =
        narrow || planar.crossed || planar.triangles.len() < planar.boundary_triangles;
    ogeom_core::diag!(
        Channel::Mesh,
        "SHORT {} triangles against {boundary} boundary points in {} rings: crossed {crossed} (boundary pass {})",
        planar.triangles.len(),
        drawn.len(),
        planar.crossed
    );

    // Lift into space. The normal follows the face's orientation, not the
    // surface's: a reversed face presents the other side, and a renderer or a
    // volume computation that ignored that would have the solid inside out.
    // A reflecting placement carries the surface's normal to the image's
    // as it is, but turns the chart over: triangles wound counter-clockwise
    // in the chart wind the other way in space, so the winding turns once
    // more and the normal does not.
    let reversed = face.orientation() == Orientation::Reversed;
    let flip = reversed != !face.location().preserves_handedness(model.datums())?;
    let mut mesh = Triangulation::new();
    mesh.deflection_met = met && !planar.blocked;
    let mut parameters = Vec::with_capacity(planar.parameters.len());
    // The vertices where the surface has no normal of its own: a cone's
    // apex, a sphere's pole, a patch's collapsed side.
    let mut degenerate = Vec::with_capacity(planar.parameters.len());
    // The nodes drawn from their edges' points: a vertex is one of these.
    let mut on_outline: Vec<usize> = Vec::new();
    for (u, v) in planar.parameters {
        // Anchors are already in world coordinates (their edges' own
        // placements applied), where surface lifts still need the face's.
        let point = match anchored.get(&(u.to_bits(), v.to_bits())) {
            Some(anchor) => {
                on_outline.push(mesh.positions.len());
                *anchor
            }
            None => placement.apply(surface.point_at(u, v, tol)?),
        };
        let exact = surface.normal_at(u, v, tol).ok().map(|n| n.vector());
        degenerate.push(exact.is_none());
        let normal = exact
            .or_else(|| limit_normal(surface, u, v, tol))
            .map_or(Vector::ZERO, |n| placement.apply_vector(n));
        mesh.positions.push(point);
        mesh.normals.push(if reversed { -normal } else { normal });
        parameters.push((u, v));
    }
    if diag::enabled(Channel::Mesh) && (rings_ms + region_ms) > 50.0 {
        ogeom_core::diag!(
            Channel::Mesh,
            "PHASE rings {rings_ms:.0}ms region {region_ms:.0}ms lift {:.0}ms  ({} ring points, {} tris)",
            phase.elapsed().as_secs_f64() * 1e3,
            uv.iter().map(Vec::len).sum::<usize>(),
            planar.triangles.len()
        );
    }
    mesh.triangles = planar
        .triangles
        .into_iter()
        .map(|t| if flip { [t[0], t[2], t[1]] } else { t })
        .collect();
    let corners = ogeom_topo::explore(model, face, ogeom_topo::Filter::OfType(ShapeType::Vertex))?
        .iter()
        .filter_map(|v| {
            let data = model.node(v)?.data().as_vertex()?;
            let at = v.transform(model.datums()).ok()?.apply(data.point);
            Some((at, data.tolerance.get()))
        })
        .collect::<Vec<_>>();
    let loose = confine_loose_nodes(
        &mut mesh,
        (&corners, &on_outline),
        &mut parameters,
        &mut degenerate,
        (
            surface,
            &placement,
            deflection.chord * placement.scale_factor().abs() * LOOSE_SHARE,
            requested,
        ),
        reversed,
        tol,
    )?;
    let against = wound_against(
        &mesh,
        &parameters,
        &loose,
        (surface, &placement),
        (reversed, flip),
        tol,
    );
    // A triangle beside a loose vertex turned against the face is a
    // failure of the face's drawing: drawn again with its edges finer, and
    // refused where its last pass still turns one.
    let mut turned = None;
    if let Some(at) = against {
        if pass == Pass::Last {
            turned = Some(placement.apply(surface.point_at(at.0, at.1, tol)?));
        } else {
            crossed = true;
        }
    }
    if !matches!(surface.kind(), ogeom_geom::SurfaceKind::Plane) {
        open_edge_ears(&mut mesh, &parameters, &corners, requested.max_edge, tol);
    }
    split_flat_triangles(&mut mesh, requested.max_edge, tol);
    mesh.set_vertex_parameters(parameters);
    mesh.set_corner_normals_from_vertices();
    join_collapsed_sides(&mut mesh, &mut degenerate, tol);
    apex_corners(&mut mesh, &degenerate, surface, &placement, reversed, tol);
    sizing::check_mesh(&mesh, requested)?;
    // The chord is met where the mesh says it is. The grid holds each row
    // and column to it, and a cell's middle can stand off by both sides'
    // sags together: each triangle's middle, lifted onto the surface, is
    // measured against the triangle's plane, where the face stands, and
    // against the triangle's own middle along the surface's normal there.
    // The plane alone is blind to a sliver laid along a line the surface
    // bends under: its plane holds the curve its corners lie on, and its
    // middle stands inside the bend by most of the bend's sag.
    if mesh.deflection_met && !matches!(surface.kind(), ogeom_geom::SurfaceKind::Plane) {
        let chord = deflection.chord * placement.scale_factor().abs();
        for (t, &[ua, ub, uc]) in mesh.triangles.iter().zip(&mesh.corner_parameters) {
            let [a, b, c] = t.map(|i| i as usize);
            let (pa, pb, pc) = (mesh.positions[a], mesh.positions[b], mesh.positions[c]);
            let Ok(normal) = (pb - pa).cross(pc - pa).normalized(tol) else {
                continue;
            };
            let middle = ((ua.0 + ub.0 + uc.0) / 3.0, (ua.1 + ub.1 + uc.1) / 3.0);
            let Ok(on) = surface.point_at(middle.0, middle.1, tol) else {
                continue;
            };
            let on = placement.apply(on);
            let mut off = (on - pa).dot(normal).abs();
            if let Ok(across) = surface.normal_at(middle.0, middle.1, tol)
                && let Ok(across) = placement.apply_vector(across.vector()).normalized(tol)
            {
                let centre =
                    Point::from_vector((pa.to_vector() + pb.to_vector() + pc.to_vector()) / 3.0);
                off = off.max((on - centre).dot(across).abs());
            }
            if off > chord + tol.confusion() {
                mesh.deflection_met = false;
                break;
            }
        }
    }
    if let Some(at) = capped {
        mesh.findings.push(MeshFinding::RepairCapped {
            at,
            point: placement.apply(surface.point_at(at.0, at.1, tol)?),
        });
    }
    if !matches!(surface.kind(), ogeom_geom::SurfaceKind::Plane)
        && let Some(at) = surface_fold(&mesh, surface, &placement, reversed, tol)
    {
        mesh.findings.push(MeshFinding::SurfaceFolds {
            at,
            point: placement.apply(surface.point_at(at.0, at.1, tol)?),
        });
    }
    name_turned(&mut mesh, surface, &placement, reversed, tol)?;
    Ok((
        mesh,
        match turned {
            Some(at) => Verdict::Turned(at),
            None if crossed => Verdict::Short,
            None => Verdict::Whole,
        },
    ))
}

/// The triangles of `mesh` that face against the face, named: each read by
/// the exact sign of its corners against the face's normal at its middle
/// in the chart, the normal turned with the face (`reversed`) and placed
/// with it. A triangle where the surface has no normal at its middle is
/// not read. The point a unit normal above the first corner is rounded
/// where it is formed; the sign is exact for that rounded point, which
/// stands within a few units of rounding of the exact one, far below the
/// size of any triangle the mesher draws.
fn name_turned(
    mesh: &mut Triangulation,
    surface: &SurfaceGeometry,
    placement: &ogeom_math::Transform,
    reversed: bool,
    tol: Tolerances,
) -> OgeomResult<()> {
    use ogeom_core::{Exact, Predicates as _, Sign};
    let side = if reversed { -1.0 } else { 1.0 };
    let plane = matches!(surface, SurfaceGeometry::Plane(_));
    // A plane's normal is the same at every finite point, so it is read
    // once and reused bit for bit.
    let mut plane_normal = None;
    let mut first = None;
    let mut triangles = 0;
    for (i, t) in mesh.triangles.iter().enumerate() {
        let Some(uv) = mesh.triangle_parameters(i) else {
            continue;
        };
        let middle = (
            (uv[0].0 + uv[1].0 + uv[2].0) / 3.0,
            (uv[0].1 + uv[1].1 + uv[2].1) / 3.0,
        );
        let normal = match plane_normal {
            Some(n) if middle.0.is_finite() && middle.1.is_finite() => n,
            _ => {
                let Ok(n) = surface.normal_at(middle.0, middle.1, tol) else {
                    continue;
                };
                let n = placement.apply_vector(n.vector());
                if plane {
                    plane_normal = Some(n);
                }
                n
            }
        };
        let [a, b, c] = t.map(|q| mesh.positions[q as usize]);
        let above = a + normal * side;
        let p = |q: Point| [q.x, q.y, q.z];
        // Positive where `above` sees the corners turn clockwise: the
        // triangle faces away from it.
        if Exact::orient3d(p(a), p(b), p(c), p(above)) == Sign::Positive {
            triangles += 1;
            first.get_or_insert(middle);
        }
    }
    if let Some(at) = first {
        mesh.findings.push(MeshFinding::TurnedAgainst {
            at,
            point: placement.apply(surface.point_at(at.0, at.1, tol)?),
            triangles,
        });
    }
    Ok(())
}

/// How nearly parallel a surface's two tangents may be, the sine of the
/// angle between them, for [`surface_fold`] to call the point a fold.
const FOLD_SINE: f64 = 1e-6;

/// How much shorter than the other a tangent at a fold may be: shorter,
/// the side collapses to a point, a pole or an apex, which is not a fold.
const FOLD_TANGENTS: f64 = 1e-6;

/// A point of a triangle's outline as [`confine_loose_nodes`] splits it:
/// the mesh node, the triangle's sides it lies on (a corner on two), and,
/// for a split point, the corner it was split beside.
#[derive(Clone, Copy)]
struct Rim {
    at: u32,
    sides: [Option<(u32, u32)>; 2],
    owner: Option<u32>,
}

/// Splits each side from a node at one of the face's `corners` (among the
/// nodes `on_outline`) that stands off the surface, a loose vertex the
/// face's outline is drawn through, where it leaves the node's own offset
/// behind, at a point on the surface: only the triangles beside the node
/// then leave the face.
///
/// A loose vertex may stand off a face by up to its tolerance, and every
/// face round it is drawn through it so that they meet there. Joined across
/// the face to points on the surface, it tilts every triangle it is a
/// corner of. Only sides inside the face are split, used by two of its
/// triangles: a side along the outline is the edge's, which every face
/// along it draws alike, and splitting it would open the weld.
fn confine_loose_nodes(
    mesh: &mut Triangulation,
    (corners, on_outline): (&[(Point, f64)], &[usize]),
    parameters: &mut Vec<(f64, f64)>,
    degenerate: &mut Vec<bool>,
    (surface, placement, floor, requested): (
        &SurfaceGeometry,
        &ogeom_math::Transform,
        f64,
        Deflection,
    ),
    reversed: bool,
    tol: Tolerances,
) -> OgeomResult<Vec<bool>> {
    // How far each node stands off the surface at its own chart point.
    let mut off = vec![0.0_f64; mesh.positions.len()];
    let mut any = false;
    // The corners by cell of a grid as fine as the confusion distance: a
    // node is looked up among the few in its cell and those beside it, not
    // against every corner of a face with many holes.
    let cell = tol.confusion() * 2.0;
    let key = |p: Point| {
        [p.x, p.y, p.z].map(|c| {
            #[allow(clippy::cast_possible_truncation, reason = "a grid cell's index")]
            let k = (c / cell).floor() as i64;
            k
        })
    };
    let mut grid: ogeom_core::FastMap<[i64; 3], Vec<Point>> = ogeom_core::FastMap::default();
    for &(p, _) in corners {
        grid.entry(key(p)).or_default().push(p);
    }
    let at_corner = |at: Point| {
        let [x, y, z] = key(at);
        (-1..=1).any(|dx| {
            (-1..=1).any(|dy| {
                (-1..=1).any(|dz| {
                    // Far enough out the cell numbers saturate, and the
                    // corners there share cells and are told apart by
                    // distance.
                    let cell = [
                        x.saturating_add(dx),
                        y.saturating_add(dy),
                        z.saturating_add(dz),
                    ];
                    grid.get(&cell)
                        .is_some_and(|ps| ps.iter().any(|p| p.distance(at) <= tol.confusion()))
                })
            })
        })
    };
    for &i in on_outline {
        let (u, v) = parameters[i];
        let at = mesh.positions[i];
        if degenerate[i] || !at_corner(at) {
            continue;
        }
        let on = placement.apply(surface.point_at(u, v, tol)?);
        off[i] = on.distance(mesh.positions[i]);
        if off[i] <= floor.max(tol.confusion()) {
            off[i] = 0.0;
        }
        any |= off[i] > 0.0;
    }
    if !any {
        return Ok(Vec::new());
    }
    let mut uses: ogeom_core::FastMap<(u32, u32), u32> = ogeom_core::FastMap::default();
    for t in &mesh.triangles {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *uses.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    // Each side inside the face is split once beside each end that stands
    // off, at the distance that end stands off, so the two triangles beside
    // it split it alike: decided per triangle, one could split a side its
    // neighbour keeps whole and leave a point on the other's side, a crack
    // inside the face. A side between two such ends is split beside both:
    // split beside one alone, the other still joins the far split across
    // the face and tilts it. Each split stands within less than half the
    // side from its own end, so the two never pass each other.
    let mut splits: ogeom_core::FastMap<(u32, u32), Vec<(u32, u32)>> =
        ogeom_core::FastMap::default();
    let mut sides: Vec<(u32, u32)> = uses
        .iter()
        .filter(|&(_, &n)| n == 2)
        .map(|(&key, _)| key)
        .filter(|&(a, b)| off[a as usize] > 0.0 || off[b as usize] > 0.0)
        .collect();
    sides.sort_unstable();
    for key in sides {
        for (node, far) in [key, (key.1, key.0)] {
            let reach = off[node as usize];
            if reach <= 0.0 {
                continue;
            }
            let (from, to) = (parameters[node as usize], parameters[far as usize]);
            let foot = placement.apply(surface.point_at(from.0, from.1, tol)?);
            let length = foot.distance(mesh.positions[far as usize]);
            if length <= 2.0 * reach {
                continue;
            }
            let share = reach / length;
            let (u, v) = (
                (to.0 - from.0).mul_add(share, from.0),
                (to.1 - from.1).mul_add(share, from.1),
            );
            let point = placement.apply(surface.point_at(u, v, tol)?);
            let other = splits
                .get(&key)
                .and_then(|points| points.first())
                .map_or(far, |p| p.1);
            if !requested.permits_split(
                mesh.positions[node as usize],
                point,
                mesh.positions[other as usize],
            ) {
                mesh.deflection_met = false;
                continue;
            }
            let normal = surface
                .normal_at(u, v, tol)
                .ok()
                .map(|n| n.vector())
                .or_else(|| limit_normal(surface, u, v, tol))
                .map_or(Vector::ZERO, |n| placement.apply_vector(n));
            let Ok(at) = u32::try_from(mesh.positions.len()) else {
                ogeom_bail!(
                    Construction,
                    "a face mesh with more points than it can index"
                );
            };
            mesh.positions.push(point);
            mesh.normals.push(if reversed { -normal } else { normal });
            parameters.push((u, v));
            degenerate.push(false);
            splits.entry(key).or_default().push((node, at));
        }
    }
    let mut loose: Vec<bool> = off.iter().map(|&o| o > 0.0).collect();
    loose.resize(mesh.positions.len(), true);
    if splits.is_empty() {
        return Ok(loose);
    }
    let mut triangles = Vec::with_capacity(mesh.triangles.len() + 3 * splits.len());
    for t in std::mem::take(&mut mesh.triangles) {
        // The triangle's outline, each split side's points between its
        // ends in order along it; each point with the sides of `t` it lies
        // on (a corner on two) and, for a split, the corner it belongs to.
        let side = |k: usize| {
            let (a, b) = (t[k % 3], t[(k + 1) % 3]);
            (a.min(b), a.max(b))
        };
        let mut ring: Vec<Rim> = Vec::with_capacity(9);
        for (k, &a) in t.iter().enumerate() {
            ring.push(Rim {
                at: a,
                sides: [Some(side(k + 2)), Some(side(k))],
                owner: None,
            });
            if let Some(points) = splits.get(&side(k)) {
                let mut points = points.clone();
                points.sort_by_key(|&(node, _)| node != a);
                for (node, p) in points {
                    ring.push(Rim {
                        at: p,
                        sides: [Some(side(k)), None],
                        owner: Some(node),
                    });
                }
            }
        }
        if ring.len() == 3 {
            triangles.push(t);
            continue;
        }
        // A corner between two points split beside it is cut off on its
        // own, so a corner that stands off joins only the points beside it.
        let mut left: Vec<Rim> = Vec::with_capacity(9);
        let n = ring.len();
        for i in 0..n {
            let (prev, here, next) = (ring[(i + n - 1) % n], ring[i], ring[(i + 1) % n]);
            if here.owner.is_none() && prev.owner == Some(here.at) && next.owner == Some(here.at) {
                triangles.push([prev.at, here.at, next.at]);
            } else {
                left.push(here);
            }
        }
        // What is left lies in order on the outline of `t`, so it is convex
        // in the chart, and a fan from any of its points covers it. A fan
        // triangle whose three points lie on one side of `t` has no area
        // and leaves a point of that side inside another triangle's side:
        // the apex is the first point no fan triangle of which does that.
        let on_one_side = |p: &Rim, q: &Rim, r: &Rim| {
            p.sides
                .iter()
                .flatten()
                .any(|s| q.sides.contains(&Some(*s)) && r.sides.contains(&Some(*s)))
        };
        let m = left.len();
        let apex = (0..m)
            .find(|&a| {
                (1..m.saturating_sub(1)).all(|w| {
                    let (p, q, r) = (left[a], left[(a + w) % m], left[(a + w + 1) % m]);
                    !on_one_side(&p, &q, &r)
                })
            })
            .or_else(|| left.iter().position(|p| p.owner.is_some()));
        let Some(apex) = apex else {
            triangles.push(t);
            continue;
        };
        left.rotate_left(apex);
        for w in 1..m.saturating_sub(1) {
            triangles.push([left[0].at, left[w].at, left[w + 1].at]);
        }
    }
    mesh.triangles = triangles;
    Ok(loose)
}

/// The chart point of the first triangle beside a node marked `loose`
/// that is wound against the face, or has no area: in the chart by the
/// exact sign of its corners' turn, and in space against the face's normal
/// at its middle.
///
/// Feet, steps and splits beside a loose vertex are placed by rules that
/// keep the outline and the triangles beside it the right way round in
/// every case met so far; this is what says they did.
fn wound_against(
    mesh: &Triangulation,
    parameters: &[(f64, f64)],
    loose: &[bool],
    (surface, placement): (&SurfaceGeometry, &ogeom_math::Transform),
    (reversed, flip): (bool, bool),
    tol: Tolerances,
) -> Option<(f64, f64)> {
    use ogeom_core::{Exact, Predicates as _, Sign};
    if loose.is_empty() {
        return None;
    }
    let want = if flip { Sign::Negative } else { Sign::Positive };
    for t in &mesh.triangles {
        let [a, b, c] = t.map(|i| i as usize);
        if ![a, b, c]
            .iter()
            .any(|&i| loose.get(i).copied().unwrap_or(false))
        {
            continue;
        }
        let (ua, ub, uc) = (parameters[a], parameters[b], parameters[c]);
        let middle = ((ua.0 + ub.0 + uc.0) / 3.0, (ua.1 + ub.1 + uc.1) / 3.0);
        if Exact::orient2d([ua.0, ua.1], [ub.0, ub.1], [uc.0, uc.1]) != want {
            return Some(middle);
        }
        let (pa, pb, pc) = (mesh.positions[a], mesh.positions[b], mesh.positions[c]);
        let Some(normal) = surface
            .normal_at(middle.0, middle.1, tol)
            .ok()
            .map(|n| n.vector())
            .or_else(|| limit_normal(surface, middle.0, middle.1, tol))
        else {
            continue;
        };
        let normal = placement.apply_vector(normal);
        let normal = if reversed { -normal } else { normal };
        if (pb - pa).cross(pc - pa).dot(normal) <= 0.0 {
            return Some(middle);
        }
    }
    None
}

/// Where the surface under `mesh` folds, if a triangle of it is wound
/// against the surface there.
///
/// A triangle faces against the surface at its middle only where its
/// corners stand across a turn of the surface's normal, and that is
/// either a mesh drawn too coarsely or a surface that turns over. Each
/// such triangle is searched, over its patch of the chart, for a point
/// where the tangents run parallel: there the normal is nothing and turns
/// right round it, and no flat triangle there faces the surface's way.
fn surface_fold(
    mesh: &Triangulation,
    surface: &SurfaceGeometry,
    placement: &ogeom_math::Transform,
    reversed: bool,
    tol: Tolerances,
) -> Option<(f64, f64)> {
    let side = if reversed { -1.0 } else { 1.0 };
    for (i, t) in mesh.triangles.iter().enumerate() {
        let [a, b, c] = t.map(|k| mesh.positions[k as usize]);
        let uv = mesh.triangle_parameters(i)?;
        let middle = (
            (uv[0].0 + uv[1].0 + uv[2].0) / 3.0,
            (uv[0].1 + uv[1].1 + uv[2].1) / 3.0,
        );
        let Ok(normal) = surface.normal_at(middle.0, middle.1, tol) else {
            continue;
        };
        let normal = placement.apply_vector(normal.vector()) * side;
        if (b - a).cross(c - a).dot(normal) > 0.0 {
            continue;
        }
        if let Some(at) = parallel_tangents(surface, uv, tol) {
            return Some(at);
        }
    }
    None
}

/// A point over the chart box round `corners` where the surface's tangents
/// run parallel, both of them there ([`FOLD_SINE`], [`FOLD_TANGENTS`]).
fn parallel_tangents(
    surface: &SurfaceGeometry,
    corners: [(f64, f64); 3],
    tol: Tolerances,
) -> Option<(f64, f64)> {
    const STEPS: u32 = 8;
    let ((u0, u1), (v0, v1)) = surface.domain();
    let lo = corners.iter().fold((f64::INFINITY, f64::INFINITY), |m, p| {
        (m.0.min(p.0), m.1.min(p.1))
    });
    let hi = corners
        .iter()
        .fold((f64::NEG_INFINITY, f64::NEG_INFINITY), |m, p| {
            (m.0.max(p.0), m.1.max(p.1))
        });
    let sine = |u: f64, v: f64| {
        let (su, sv) = surface.d1_at(u, v, tol).ok()?;
        let (lu, lv) = (su.magnitude(), sv.magnitude());
        (lu.min(lv) > FOLD_TANGENTS * lu.max(lv)).then(|| su.cross(sv).magnitude() / (lu * lv))
    };
    // A grid over the box, narrowed round its least sine a step each
    // time: the sine falls to nothing at a fold, as the distance to it.
    let mut centre = (f64::midpoint(lo.0, hi.0), f64::midpoint(lo.1, hi.1));
    let mut half = ((hi.0 - lo.0) / 2.0, (hi.1 - lo.1) / 2.0);
    let mut best = (f64::INFINITY, centre);
    for _ in 0..24 {
        for i in 0..=STEPS {
            for j in 0..=STEPS {
                let u = (centre.0 - half.0 + 2.0 * half.0 * f64::from(i) / f64::from(STEPS))
                    .clamp(u0, u1);
                let v = (centre.1 - half.1 + 2.0 * half.1 * f64::from(j) / f64::from(STEPS))
                    .clamp(v0, v1);
                if let Some(s) = sine(u, v)
                    && s < best.0
                {
                    best = (s, (u, v));
                }
            }
        }
        if best.0 <= FOLD_SINE {
            return Some(best.1);
        }
        centre = best.1;
        half = (half.0 / 3.0, half.1 / 3.0);
    }
    None
}
