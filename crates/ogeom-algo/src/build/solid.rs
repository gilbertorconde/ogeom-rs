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
