//! Compounds, shells, solids and compsolids.

use super::*;

/// Build a shell from faces.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a child is not
/// a face, or the list is empty.
/// Build a compsolid: solids gluing along shared faces.
///
/// A compsolid is more than a bag of solids: its members must actually
/// glue. Every pair connected through the whole is connected through shared
/// *face nodes*: the same face entity bounding two solids, once from each
/// side, which is the sharing a boolean or a sew produces. A set of solids
/// that merely touch, faces coincident but distinct, is a compound, not a
/// compsolid, and is refused as one.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// fewer than two solids are given, a member is not a solid, or the members
/// do not glue into one connected whole through shared faces.
pub fn make_compsolid(model: &mut Model, solids: &[Shape]) -> OgeomResult<Built> {
    if solids.len() < 2 {
        ogeom_bail!(
            Construction,
            "a compsolid glues at least two solids; one solid is just a solid"
        );
    }
    // Which face nodes bound each solid.
    let mut faces_of: Vec<ogeom_core::FastSet<ogeom_topo::TShapeId>> = Vec::new();
    for solid in solids {
        if model.kind_of(solid)? != ShapeType::Solid {
            ogeom_bail!(Construction, "a compsolid's members are solids");
        }
        let set = ogeom_topo::explore(model, solid, ogeom_topo::Filter::OfType(ShapeType::Face))?
            .iter()
            .map(Shape::node)
            .collect();
        faces_of.push(set);
    }
    // Connectivity over shared face nodes: a flood fill from the first.
    let mut joined = vec![false; solids.len()];
    joined[0] = true;
    let mut frontier = vec![0_usize];
    while let Some(current) = frontier.pop() {
        for (other, other_faces) in faces_of.iter().enumerate() {
            if joined[other] {
                continue;
            }
            if !faces_of[current].is_disjoint(other_faces) {
                joined[other] = true;
                frontier.push(other);
            }
        }
    }
    if joined.iter().any(|j| !j) {
        ogeom_bail!(
            Construction,
            "the solids do not glue into one connected whole: at least one              shares no face with the rest. Coincident-but-distinct faces are              a compound's arrangement, not a compsolid's; sew or fuse first."
        );
    }

    let compsolid = model.add_compsolid(solids)?;
    let mut history = History::new();
    for solid in solids {
        history.generate(solid, compsolid.clone());
    }
    Ok(Built::new(compsolid, history))
}

/// The one solid a compsolid's members make together: a solid bounded by
/// the faces only one member holds, every face two members share dropped.
///
/// The faces kept are the compsolid's own, so the solid shares every face,
/// edge and vertex of its outer boundary with the members; its history
/// reports the compsolid generating it.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `compsolid` is not a compsolid, or a face bounds more than two members.
pub fn outer_solid(model: &mut Model, compsolid: &Shape) -> OgeomResult<Built> {
    if model.kind_of(compsolid)? != ShapeType::CompSolid {
        ogeom_bail!(Construction, "only a compsolid has an outer solid");
    }
    let mut uses: Vec<(Shape, usize)> = Vec::new();
    for solid in model.children_of(compsolid)? {
        for face in ogeom_topo::explore(model, &solid, ogeom_topo::Filter::OfType(ShapeType::Face))?
        {
            match uses.iter_mut().find(|(f, _)| f.is_same(&face)) {
                Some((_, count)) => *count += 1,
                None => uses.push((face, 1)),
            }
        }
    }
    if uses.iter().any(|(_, count)| *count > 2) {
        ogeom_bail!(
            Construction,
            "a face bounds more than two members of the compsolid"
        );
    }
    let outer: Vec<Shape> = uses
        .into_iter()
        .filter_map(|(face, count)| (count == 1).then_some(face))
        .collect();
    let shell = make_shell(model, &outer)?.shape;
    let solid = make_solid(model, std::slice::from_ref(&shell))?.shape;
    let mut history = History::new();
    history.generate(compsolid, solid.clone());
    Ok(Built::new(solid, history))
}

/// Build a compound from any shapes, with history.
///
/// The grouping container: a compound holds anything, orders nothing, and
/// claims nothing about closure. What this adds over the raw model call is
/// the same thing every builder adds: a history that says what went in.
///
/// # Errors
///
/// As [`Model::add_compound`].
pub fn make_compound(model: &mut Model, shapes: &[Shape]) -> OgeomResult<Built> {
    let compound = model.add_compound(shapes)?;
    let mut history = History::new();
    for shape in shapes {
        history.generate(shape, compound.clone());
    }
    Ok(Built::new(compound, history))
}

/// Build a shell from faces.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a child is
/// not a face, or the list is empty.
pub fn make_shell(model: &mut Model, faces: &[Shape]) -> OgeomResult<Built> {
    let shell = model.add_shell(faces)?;
    let mut history = History::new();
    for face in faces {
        history.generate(face, shell.clone());
    }
    Ok(Built::new(shell, history))
}

/// Build a solid from shells.
///
/// The first shell is the outer boundary; any others are voids inside it.
///
/// Every face of a solid faces away from its material: the outer shell
/// out of the volume it bounds, a void's shell into its cavity. A closed
/// shell whose faces agree with each other (every edge walked once each
/// way) but face the other way is used turned over: the outer shell where
/// its meshed volume comes out negative, a void's where it comes out
/// positive. A shell that is open, whose faces disagree, or whose mesh
/// does not close is used as given; so is anything put together with
/// [`Model::add_solid`], for a builder whose shell faces in on purpose
/// (the material outside a closed face).
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a child is not
/// a shell, or the list is empty.
pub fn make_solid(model: &mut Model, shells: &[Shape]) -> OgeomResult<Built> {
    let mut used = Vec::with_capacity(shells.len());
    for (i, shell) in shells.iter().enumerate() {
        let encloses = encloses_material(model, shell)?;
        let inside_out = encloses.is_some_and(|out| if i == 0 { !out } else { out });
        used.push(if inside_out {
            shell.reversed()
        } else {
            shell.clone()
        });
    }
    let solid = model.add_solid(&used)?;
    let mut history = History::new();
    for shell in shells {
        history.generate(shell, solid.clone());
    }
    Ok(Built::new(solid, history))
}

/// The solids closed `shells` bound, a cavity told from a part of its own
/// by which way its faces face, each with the indices of its shells, its
/// outer boundary first.
///
/// A file or a sewing hands over closed shells with nothing else saying
/// which bounds a part and which a cavity in one. A shell is a void of
/// another only where all of this holds:
///
/// - the two are shown not to meet: every face of one against every face
///   of the other, their bounds lie apart, or every point near one stands
///   off the plane, cylinder, cone, sphere or torus the other lies on by
///   more than both faces' tolerances, or a plane stands between the two.
///   A face is held for this near points and circles of its own: a planar
///   face in the hull of its edges, a face on a cylinder or a cone between
///   the circles where its edges' run along the axis ends, widened by
///   their tolerance, and a cone face with its apex too where it may hold
///   it, a sphere within
///   its radius of its centre, a torus within its tube's radius of its core
///   circle, a B-spline patch with positive weights in the hull of its
///   control points, cut in two across its longer side up to 16 times
///   where that does not show it, and a face on any other surface in its
///   bound. Only the last moves with the axes rather than with the shells.
///   A face whose numbers are not all finite is never shown apart;
/// - the held shell's vertices lie in the other's bound, and a vertex of
///   each run of its faces joined by edges classifies inside the other;
/// - the shells holding it nest one inside the next, and the innermost of
///   them is its parent;
/// - its faces face into the volume it encloses, and its parent's face out
///   of the volume the parent encloses.
///
/// Every other shell is the outer boundary of a solid of its own: one
/// facing out, as a part lying inside another part's volume or cavity
/// does; one that crosses or touches another, or that cannot be shown
/// apart from it; and one whose facing cannot be read. A shell facing in
/// that ends a solid of its own says so in [`NestedSolid::faced_in`]. Each
/// solid is put together by [`make_solid`], which turns an outer shell to
/// face out.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `shells` is empty or holds something that is not a closed shell; as
/// bounding and classification otherwise.
pub fn nested_solids(
    model: &mut Model,
    shells: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Vec<NestedSolid>> {
    if shells.is_empty() {
        ogeom_bail!(Construction, "there are no shells to make solids of");
    }
    for shell in shells {
        if model.kind_of(shell)? != ShapeType::Shell || !is_shell_closed(model, shell)? {
            ogeom_bail!(
                Construction,
                "a solid is bounded by closed shells, and this is not one"
            );
        }
    }
    let n = shells.len();
    let mut parent: Vec<Option<usize>> = vec![None; n];
    let facing = shells
        .iter()
        .map(|s| encloses_material(model, s))
        .collect::<OgeomResult<Vec<_>>>()?;
    // Only a shell facing in is ever a cavity: with none, nothing nests.
    if n > 1 && facing.contains(&Some(false)) {
        let bounds = shells
            .iter()
            .map(|s| crate::measure::shape_bounds(model, s, tol))
            .collect::<OgeomResult<Vec<_>>>()?;
        let corners = shells
            .iter()
            .map(|s| placed_vertices(model, s))
            .collect::<OgeomResult<Vec<_>>>()?;
        let mut walls: Vec<Option<Vec<super::apart::Wall>>> = vec![None; n];
        // holds[i][j]: shell i is shown to hold shell j. A shell inside
        // another has its vertices in the other's bound; its own bound may
        // reach past it, held by a patch's control points.
        let mut holds = vec![vec![false; n]; n];
        for j in 0..n {
            let within = |i: usize| {
                corners[j]
                    .iter()
                    .all(|&(p, t)| bounds[i].distance_to(p) <= t + tol.confusion())
            };
            for i in (0..n).filter(|&i| i != j && within(i)) {
                for k in [i, j] {
                    if walls[k].is_none() {
                        walls[k] = Some(super::apart::shell_walls(model, &shells[k], tol)?);
                    }
                }
                let (Some(outer), Some(inner)) = (&walls[i], &walls[j]) else {
                    continue;
                };
                holds[i][j] = super::apart::walls_apart(outer, inner, tol)
                    && holds_shell(model, &shells[i], &shells[j], tol)?;
            }
        }
        for j in 0..n {
            let holders: Vec<usize> = (0..n).filter(|&i| holds[i][j]).collect();
            // The innermost holder, held by every other holder.
            let Some(&inner) = holders
                .iter()
                .find(|&&p| holders.iter().all(|&q| q == p || holds[q][p]))
            else {
                continue;
            };
            if facing[j] == Some(false) && facing[inner] == Some(true) {
                parent[j] = Some(inner);
            }
        }
    }
    let mut solids = Vec::new();
    for outer in (0..n).filter(|&i| parent[i].is_none()) {
        let mut bounding = vec![outer];
        bounding.extend((0..n).filter(|&j| parent[j] == Some(outer)));
        let used: Vec<Shape> = bounding.iter().map(|&k| shells[k].clone()).collect();
        let solid = make_solid(model, &used)?.shape;
        solids.push(NestedSolid {
            solid,
            shells: bounding,
            faced_in: facing[outer] == Some(false),
        });
    }
    Ok(solids)
}

/// A solid [`nested_solids`] put together.
#[derive(Debug, Clone)]
pub struct NestedSolid {
    /// The solid.
    pub solid: Shape,
    /// The indices of the shells bounding it, its outer boundary first.
    pub shells: Vec<usize>,
    /// Whether its outer shell faced into what it encloses as given, and
    /// was turned to face out: a shell that could be a cavity but was not
    /// shown to lie clear inside a shell facing out.
    pub faced_in: bool,
}

/// Every vertex of `shell` where it stands, with its tolerance.
fn placed_vertices(model: &Model, shell: &Shape) -> OgeomResult<Vec<(Point, f64)>> {
    let mut out = Vec::new();
    for vertex in ogeom_topo::explore_unique(model, shell, ShapeType::Vertex)? {
        let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex()) else {
            ogeom_bail!(Dangling, "vertex is not in this model");
        };
        out.push((
            vertex.transform(model.datums())?.apply(data.point),
            data.tolerance.get(),
        ));
    }
    Ok(out)
}

/// Whether `inner`, shown not to meet `outer` anywhere, lies inside it: a
/// vertex of each run of its faces joined by edges classifies inside, the
/// first of the run's vertices that reads. A vertex on `outer`, outside
/// it, or a run with none that reads, says no.
fn holds_shell(model: &Model, outer: &Shape, inner: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    use crate::classify::{Containment, classify_in_solid_exact};
    let faces = ogeom_topo::explore_unique(model, inner, ShapeType::Face)?;
    let mut run: Vec<usize> = (0..faces.len()).collect();
    fn root(run: &mut [usize], mut k: usize) -> usize {
        while run[k] != k {
            run[k] = run[run[k]];
            k = run[k];
        }
        k
    }
    let mut by_edge: ogeom_core::FastMap<(ogeom_topo::TShapeId, ogeom_topo::Location), usize> =
        ogeom_core::FastMap::default();
    for (k, face) in faces.iter().enumerate() {
        for edge in ogeom_topo::explore_unique(model, face, ShapeType::Edge)? {
            let key = (edge.node(), edge.location().clone());
            match by_edge.get(&key) {
                Some(&other) => {
                    let (a, b) = (root(&mut run, k), root(&mut run, other));
                    run[a] = b;
                }
                None => {
                    by_edge.insert(key, k);
                }
            }
        }
    }
    let mut settled: ogeom_core::FastMap<usize, bool> = ogeom_core::FastMap::default();
    for (k, face) in faces.iter().enumerate() {
        let r = root(&mut run, k);
        if settled.get(&r) == Some(&true) {
            continue;
        }
        for (point, _) in placed_vertices(model, face)? {
            match classify_in_solid_exact(model, outer, point, tol) {
                Ok(Containment::In) => {
                    settled.insert(r, true);
                    break;
                }
                Ok(Containment::Out | Containment::On) => return Ok(false),
                Err(ogeom_core::OgeomError::NotDone(_)) => {
                    settled.entry(r).or_insert(false);
                }
                Err(e) => return Err(e),
            }
        }
        settled.entry(r).or_insert(false);
    }
    Ok(!settled.is_empty() && settled.values().all(|&read| read))
}

/// The signed volume a closed shell's mesh encloses, positive where its
/// faces face out; `None` for anything else: an open shell, one with an
/// edge both its faces walk the same way (no whole turn makes it right),
/// or one whose mesh does not close.
fn encloses_material(model: &Model, shell: &Shape) -> OgeomResult<Option<bool>> {
    /// How many of the shell's faces are probed before it is meshed.
    const PROBED: usize = 4;
    if model.node(shell).map(ogeom_topo::TShape::kind) != Some(ShapeType::Shell)
        || !is_shell_closed(model, shell)?
        || !crate::check::walked_one_way(model, shell)?.is_empty()
    {
        return Ok(None);
    }
    // Its faces agree with each other, so any one of them says which way
    // the whole shell faces: one probed off its two sides against the
    // region the shell encloses faces out of it or into it. Probing a face
    // costs that face's mesh and a few rays, where the shell's volume costs
    // every face's mesh. But a shell that passes through itself reads out
    // at some places and in at others, so no one place decides: the probes
    // settle it only where several spread over the faces agree, and where
    // they disagree or too few read, the volume the whole shell encloses
    // does.
    let tol = Tolerances::default();
    let mut read = crate::check::Readings::default();
    if let Ok(boundary) = crate::check::probe_boundary(model, shell, tol) {
        for face in ogeom_topo::explore_unique(model, shell, ShapeType::Face)?
            .iter()
            .take(PROBED)
        {
            let wanted = crate::check::AGREEING - read.count();
            if let Ok(more) = crate::check::face_readings(model, face, &boundary, wanted, tol) {
                read.out += more.out;
                read.inward += more.inward;
            }
            if read.count() >= crate::check::AGREEING {
                break;
            }
        }
    }
    if read.count() >= crate::check::AGREEING
        && let Some(inward) = read.verdict()
    {
        return Ok(Some(!inward));
    }
    Ok(enclosed_volume(model, shell)
        .map(|v| v > 0.0)
        .or_else(|| read.verdict().map(|inward| !inward)))
}

/// The volume a closed shell whose faces agree encloses, from its mesh:
/// positive where they face out of it.
pub(super) fn enclosed_volume(model: &Model, shell: &Shape) -> Option<f64> {
    ogeom_mesh::triangulate(
        model,
        shell,
        ogeom_mesh::Deflection::default(),
        Tolerances::default(),
    )
    .ok()
    .filter(ogeom_topo::Triangulation::is_closed)
    .map(|mesh| mesh.volume())
}

/// Whether every edge in a shell is shared by exactly two faces.
///
/// The defining property of a closed shell, and the one that decides whether it
/// can bound a solid. An edge used once is a free boundary: the shell has a
/// hole. An edge used three or more times is non-manifold, which is legitimate
/// topology but not something that encloses a volume.
///
/// # Errors
///
/// As [`ogeom_topo::explore`].
pub fn is_shell_closed(model: &Model, shell: &Shape) -> OgeomResult<bool> {
    // Counted by *use*, not by how many distinct faces an edge belongs to. A
    // seam edge bounds one face twice (up one side of its parameter rectangle
    // and down the other), so counting faces would call every cylinder, sphere
    // and torus open, which is precisely backwards.
    let mut uses: FastMap<ogeom_topo::TShapeId, usize> = FastMap::default();
    // Read from the nodes as they are stored: what is counted is which edge
    // node each use names, which no placement changes.
    let children = |shape: &Shape| -> OgeomResult<&[Shape]> {
        match model.node(shape) {
            Some(node) => Ok(node.children()),
            None => ogeom_bail!(Dangling, "shape refers to a node not in this model"),
        }
    };
    for face in ogeom_topo::explore(model, shell, ogeom_topo::Filter::OfType(ShapeType::Face))? {
        for wire in children(&face)? {
            for edge in children(wire)? {
                *uses.entry(edge.node()).or_default() += 1;
            }
        }
    }
    // A degenerate edge (a sphere's pole, a cone's apex) has no length, so
    // there is no gap along it for a second face to close. Counting it would
    // call every sphere and every true cone open, and the thing that is
    // actually open, isn't. Only an edge used an odd number of times is
    // asked.
    let degenerate = |id: ogeom_topo::TShapeId| {
        model
            .node_by_id(id)
            .and_then(|n| n.data().as_edge())
            .is_some_and(|d| d.degenerate)
    };
    let counted = uses.keys().any(|id| !degenerate(*id));
    Ok(counted && uses.iter().all(|(id, n)| n % 2 == 0 || degenerate(*id)))
}
