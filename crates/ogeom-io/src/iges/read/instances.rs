//! Subfigure instances, arrays, groups and external references.

use super::*;

impl<'a> Reader<'a> {
    /// Every independent subfigure instance placed: a singular instance
    /// (408) its definition (308), a network instance (420) its network
    /// definition (320), an array (412, 414) its base at each position it
    /// keeps. Solids are moved into place; each placement's
    /// faces are moved and sewn, closed shells becoming solids as a surface
    /// file's do; its curves are moved wires. What an instance places is
    /// built once, however many place it: the placements share its
    /// topology under their own locations.
    pub(super) fn subfigure_instances(&mut self, tol: Tolerances) -> OgeomResult<Placed> {
        let instances: Vec<i64> = self
            .file
            .entities
            .iter()
            .filter(|(_, e)| INSTANCE_KINDS.contains(&e.kind) && (e.status / 10_000) % 100 == 0)
            .map(|(de, _)| *de)
            .collect();
        let mut built: Built = FastMap::default();
        let mut placed = Placed::default();
        for de in instances {
            let copies = match self.instance(de, &mut built, 0, None) {
                Ok(found) => found,
                Err(e) => {
                    self.report
                        .warnings
                        .push(format!("D{de}: subfigure instance not placed: {e}"));
                    continue;
                }
            };
            for copy in copies {
                placed
                    .from
                    .extend(copy.solids.iter().map(|s| (de, s.clone())));
                placed
                    .from
                    .extend(copy.faces.iter().map(|f| (de, f.clone())));
                placed.solids.extend(copy.solids);
                placed.wires.extend(copy.wires);
                placed.points.extend(copy.points);
                if copy.faces.is_empty() {
                    continue;
                }
                let sewn = sew(&mut self.model, &copy.faces, tol)?;
                self.trace_colours(&copy.faces, &sewn.history, None, None);
                let lost = copy
                    .faces
                    .iter()
                    .filter(|face| sewn.history.is_deleted(face))
                    .count();
                if lost > 0 {
                    self.report.warnings.push(format!(
                        "D{de}: {lost} placed surfaces left out: once sewn their \
                         boundaries enclose nothing"
                    ));
                }
                let mut closed = Vec::new();
                for shell in &sewn.shells {
                    ogeom_algo::join_seam_columns(&mut self.model, shell, tol)?;
                    if ogeom_algo::is_shell_closed(&self.model, shell)? {
                        closed.push(shell.clone());
                    } else {
                        placed.sheets.push(shell.clone());
                    }
                }
                let whose = format!("D{de}");
                placed.solids.extend(solids_of_closed_shells(
                    &mut self.model,
                    &closed,
                    &whose,
                    &mut self.report.warnings,
                    tol,
                )?);
            }
        }
        Ok(placed)
    }

    /// One instance's placements of what it instances, one per position.
    ///
    /// The order is the format's (IGES 5.3, section 3.6.2): the scale about
    /// the instanced definition space's origin, then the instance's own
    /// matrix, then the position, which that matrix does not move. A
    /// singular instance (408) has one position, its translation, and so
    /// has a network instance (420), whose scale must be alike on every
    /// axis and which places nothing where it, or its definition where it
    /// leaves its type unspecified, is flagged logical (a schematic's). A
    /// rectangular array (412) counts its positions up the first column,
    /// then up the next, the grid turned about its corner; a circular
    /// array (414) counts them counter-clockwise round its circle from the
    /// start angle. Neither turns the copies themselves. A list keeps only
    /// the positions it names (DO) or all but those (DON'T).
    fn instance(
        &mut self,
        de: i64,
        built: &mut Built,
        depth: usize,
        forced: Option<Colour>,
    ) -> OgeomResult<Vec<Content>> {
        let entity = self.entity(de)?;
        let s = self.report.scale_mm;
        let at = |i: usize| entity.at(i).real() * s;
        let scale_at = |i: usize| match entity.at(i).real() {
            f if f > 0.0 => f,
            _ => 1.0,
        };
        // The base, the scale, and each kept position in definition space.
        let (base, factor, positions): (i64, f64, Vec<Vector>) = match entity.kind {
            408 => {
                let definition = entity.at(0).int();
                if let Some(e) = self.file.entity(definition)
                    && !matches!(e.kind, 308 | 416)
                {
                    ogeom_bail!(
                        Construction,
                        "D{de}: an instance names a type {} entity, not a subfigure \
                         definition or an external reference to one",
                        e.kind
                    );
                }
                (
                    definition,
                    scale_at(4),
                    vec![Vector::new(at(1), at(2), at(3))],
                )
            }
            412 => {
                let (columns, rows) = (entity.at(5).int(), entity.at(6).int());
                let grid = (columns >= 1 && rows >= 1)
                    .then(|| columns.checked_mul(rows))
                    .flatten();
                let count = array_count(de, grid)?;
                let kept = kept_positions(entity, 10, count);
                let corner = Vector::new(at(2), at(3), at(4));
                let (dx, dy) = (at(7), at(8));
                let (sin, cos) = entity.at(9).real().sin_cos();
                let rows = usize::try_from(rows).unwrap_or(1);
                let positions = kept
                    .into_iter()
                    .map(|k| {
                        let (column, row) = ((k - 1) / rows, (k - 1) % rows);
                        #[allow(clippy::cast_precision_loss, reason = "array sizes are small")]
                        let (x, y) = (column as f64 * dx, row as f64 * dy);
                        corner + Vector::new(cos * x - sin * y, sin * x + cos * y, 0.0)
                    })
                    .collect();
                (entity.at(0).int(), scale_at(1), positions)
            }
            420 => {
                let definition = entity.at(0).int();
                if let Some(e) = self.file.entity(definition)
                    && !matches!(e.kind, 320 | 416)
                {
                    ogeom_bail!(
                        Construction,
                        "D{de}: a network instance names a type {} entity, not a network \
                         subfigure definition or an external reference to one",
                        e.kind
                    );
                }
                // The definition itself, in the file that holds it.
                let defined = match self.file.entity(definition) {
                    Some(e) if e.kind == 416 => self
                        .referenced(definition, e)
                        .ok()
                        .and_then(|(file, target)| file.entity(target?)),
                    found => found,
                };
                // The type flag: the instance's own, or where it leaves it
                // unspecified, its definition's (after its members, at
                // 3 + NA).
                let flag = match entity.at(7).int() {
                    0 => defined
                        .filter(|e| e.kind == 320)
                        .map_or(0, |e| e.at(3 + e.count(2)).int()),
                    flag => flag,
                };
                if flag == 1 {
                    ogeom_bail!(
                        Construction,
                        "D{de}: a logical network instance is a schematic's, not the \
                         model's geometry"
                    );
                }
                // Each axis's scale: x's one where defaulted, y's and z's
                // x's. Only a scale alike on every axis places a shape
                // rigidly.
                let x = scale_at(4);
                let or_x = |i: usize| match entity.at(i).real() {
                    f if f > 0.0 => f,
                    _ => x,
                };
                let (y, z) = (or_x(5), or_x(6));
                if y != x || z != x {
                    ogeom_bail!(
                        Construction,
                        "D{de}: a network instance scales its axes unlike ({x}, {y}, {z}), \
                         which distorts what it places"
                    );
                }
                (definition, x, vec![Vector::new(at(1), at(2), at(3))])
            }
            414 => {
                let count = array_count(de, Some(entity.at(1).int()))?;
                let kept = kept_positions(entity, 8, count);
                let centre = Vector::new(at(2), at(3), at(4));
                let radius = at(5);
                let (start, delta) = (entity.at(6).real(), entity.at(7).real());
                let positions = kept
                    .into_iter()
                    .map(|k| {
                        #[allow(clippy::cast_precision_loss, reason = "array sizes are small")]
                        let (sin, cos) = (start + (k - 1) as f64 * delta).sin_cos();
                        centre + Vector::new(radius * cos, radius * sin, 0.0)
                    })
                    .collect();
                (entity.at(0).int(), 1.0, positions)
            }
            kind => ogeom_bail!(
                Construction,
                "D{de}: type {kind} is not a subfigure instance"
            ),
        };
        let (_, below) = self.colours_at(de, forced)?;
        let content = self.member(base, built, depth + 1, below)?;
        if positions.len().saturating_mul(content.len()) > MOST_PLACED {
            ogeom_bail!(
                Construction,
                "D{de}: places {} copies of {} shapes, past {MOST_PLACED}",
                positions.len(),
                content.len()
            );
        }
        let within = self.placement(entity)? * Transform::scaling(Point::ORIGIN, factor, self.tol)?;
        let mut copies = Vec::with_capacity(positions.len());
        for position in positions {
            let motion = Transform::translation(position) * within;
            let location = ogeom_topo::Location::of(self.model.add_datum(motion));
            copies.push(content.moved(&location));
        }
        Ok(copies)
    }

    /// What an entity holds at its own coordinates, as an instance places
    /// it: a subfigure definition's (308, 320) or a group's (402) members,
    /// an instance's placements within it, a solid, a face, a curve's wire
    /// or a point's vertex. Anything else holds nothing and is left for the
    /// skipped table. Built once per entity and colour forced on it, so a
    /// forced colour never reaches a member built for another.
    fn member(
        &mut self,
        de: i64,
        built: &mut Built,
        depth: usize,
        forced: Option<Colour>,
    ) -> OgeomResult<Content> {
        let key = (de, forced.map(|c| [c.r, c.g, c.b, c.a].map(f64::to_bits)));
        if let Some(found) = built.get(&key) {
            return Ok(found.clone());
        }
        if depth > 32 {
            ogeom_bail!(
                Construction,
                "D{de}: subfigures nest past any sensible depth"
            );
        }
        let Some(entity) = self.file.entity(de) else {
            ogeom_bail!(Construction, "IGES pointer D{de} names no entity");
        };
        let (kind, wire) = (entity.kind, is_wire(entity));
        let mut content = Content::default();
        match kind {
            308 | 320 => content = self.subfigure(de, built, depth, forced)?,
            416 => content = self.external(de, depth, forced)?,
            402 if matches!(entity.form, 1 | 7 | 14 | 15) => {
                content = self.group(de, built, depth)?;
            }
            408 | 412 | 414 | 420 => {
                for copy in self.instance(de, built, depth, forced)? {
                    content.extend(copy);
                }
            }
            186 => content.solids.push(self.coloured_solid(de, forced)?),
            k if matches!(k, 143 | 144)
                || UNTRIMMED_KINDS.contains(&k)
                || is_bounded_plane(entity) =>
            {
                let face = if matches!(k, 143 | 144) {
                    self.face(de)?
                } else {
                    self.untrimmed_face(de)?
                };
                self.record_face(de, &face, forced, None);
                content.faces.push(face);
            }
            k if CSG_KINDS.contains(&k) => content.solids.extend(self.csg_solids(de, forced)?),
            _ if wire => content.wires.push(self.wireframe(de, forced)?),
            116 => content.points.push(self.point(de, forced)?),
            _ => {}
        }
        built.insert(key, content.clone());
        Ok(content)
    }

    /// A subfigure definition's (308) or network subfigure definition's
    /// (320) members at the definition's own coordinates, nested instances
    /// placed within it, and the members its matrix [`carried`] moved on
    /// by it. Both list their members after a depth, a name and a count; a
    /// network definition's connect points, after, are not geometry. Only
    /// the members it carries are physically subordinate to it, and take
    /// the colour it forces.
    fn subfigure(
        &mut self,
        de: i64,
        built: &mut Built,
        depth: usize,
        forced: Option<Colour>,
    ) -> OgeomResult<Content> {
        let entity = self.entity(de)?;
        let (_, below) = self.colours_at(de, forced)?;
        let count = entity.count(2);
        let members: Vec<i64> = (0..count).map(|i| entity.at(3 + i).int()).collect();
        let placement = self.placement(entity)?;
        let (moved, left): (Vec<i64>, Vec<i64>) = members
            .iter()
            .partition(|&&m| self.file.entity(m).is_none_or(carried));
        let mut content = self.members(&moved, built, depth, below)?;
        if placement != Transform::IDENTITY {
            let location = ogeom_topo::Location::of(self.model.add_datum(placement));
            content = content.moved(&location);
        }
        content.extend(self.members(&left, built, depth, None)?);
        Ok(content)
    }

    /// A group's (402, forms 1, 7, 14 and 15) members where it stands as an
    /// array's base: each at its own coordinates, as a definition's are.
    /// Its members depend on it only logically, so no colour reaches them
    /// through it.
    fn group(&mut self, de: i64, built: &mut Built, depth: usize) -> OgeomResult<Content> {
        let entity = self.entity(de)?;
        let count = entity.count(0);
        let members: Vec<i64> = (0..count).map(|i| entity.at(1 + i).int().abs()).collect();
        self.members(&members, built, depth, None)
    }

    /// The file an external reference (416) names, and the definition in
    /// it the reference stands for: the entity the file's index (402,
    /// form 12) lists under the reference's symbolic name (form 0), or
    /// `None` for the whole file (form 1).
    fn referenced(&self, de: i64, reference: &Entity) -> OgeomResult<(&'a File, Option<i64>)> {
        let symbol = match reference.form {
            0 => match reference.at(1).text() {
                Some(name) => Some(name),
                None => ogeom_bail!(
                    Construction,
                    "D{de}: an external reference to a definition names no symbol"
                ),
            },
            1 => None,
            2 => ogeom_bail!(
                Construction,
                "D{de}: a logical external reference (416 form 2) relates two entities; \
                 it defines nothing to place"
            ),
            3 | 4 => ogeom_bail!(
                Construction,
                "D{de}: an external reference (416 form {}) to a definition the receiving \
                 system keeps natively names nothing any file holds",
                reference.form
            ),
            form => ogeom_bail!(
                Construction,
                "D{de}: external reference form {form} is not defined"
            ),
        };
        let id = reference.at(0).text().unwrap_or("");
        if file_name(id).is_empty() {
            ogeom_bail!(Construction, "D{de}: an external reference names no file");
        }
        let library = self.library;
        let file = match library.file(id) {
            Ok(file) => file,
            Err(why) => ogeom_bail!(
                Construction,
                "D{de}: an external reference names the file \"{id}\", which is not \
                 to be had: {why}"
            ),
        };
        let Some(symbol) = symbol else {
            return Ok((file, None));
        };
        let target = file
            .entities
            .values()
            .filter(|e| e.kind == 402 && e.form == 12)
            .find_map(|index| {
                (0..index.count(0)).find_map(|i| {
                    (index.at(1 + 2 * i).text() == Some(symbol)).then(|| index.at(2 + 2 * i).int())
                })
            });
        match target {
            Some(target) if file.entity(target).is_some() => Ok((file, Some(target.abs()))),
            _ => ogeom_bail!(
                Construction,
                "D{de}: \"{}\" lists no definition named \"{symbol}\" in its index",
                file_name(id)
            ),
        }
    }

    /// What an external reference (416) stands for, at its file's own
    /// coordinates and in millimetres, built into this model: the
    /// definition it names, or the whole file as one definition. Its
    /// file's warnings join this one's, named by the file.
    fn external(&mut self, de: i64, depth: usize, forced: Option<Colour>) -> OgeomResult<Content> {
        let reference = self.entity(de)?;
        let (_, below) = self.colours_at(de, forced)?;
        let (file, target) = self.referenced(de, reference)?;
        let name = file_name(reference.at(0).text().unwrap_or("")).to_owned();
        let Some(scale_mm) = file.scale_mm() else {
            ogeom_bail!(
                Construction,
                "D{de}: \"{name}\" names units this reader cannot convert to millimetres"
            );
        };
        let model = core::mem::take(&mut self.model);
        let mut there = Reader::new(file, model, scale_mm, self.library, self.tol);
        there.depth = self.depth;
        let mut built = FastMap::default();
        let content = match target {
            Some(target) => there.member(target, &mut built, depth + 1, below),
            None => there.whole_file(&mut built, depth + 1, below),
        };
        self.model = core::mem::take(&mut there.model);
        self.colours.extend(there.colours);
        self.report.warnings.extend(
            there
                .report
                .warnings
                .into_iter()
                .map(|w| format!("{name}: {w}")),
        );
        self.vertex_misses.0 += there.vertex_misses.0;
        self.vertex_misses.1 = self.vertex_misses.1.max(there.vertex_misses.1);
        self.range_holds.0 += there.range_holds.0;
        self.range_holds.1 = self.range_holds.1.max(there.range_holds.1);
        content
    }

    /// The whole file as one definition, at its own coordinates: the
    /// independent shapes [`read_iges`] reads from it, in its order (solids,
    /// trimmed surfaces, untrimmed surfaces and bounded planes, constructive
    /// solids, subfigure instances, then the curves and points that are
    /// geometry, no drawing lists, and nothing before took), its faces left
    /// to sew where they are placed.
    fn whole_file(
        &mut self,
        built: &mut Built,
        depth: usize,
        forced: Option<Colour>,
    ) -> OgeomResult<Content> {
        let file = self.file;
        let on_sheets = on_sheets(file);
        let stage = |de: i64, e: &Entity| -> Option<u8> {
            if (e.status / 10_000) % 100 != 0 && (e.kind != 186 || physically_owned(e)) {
                return None;
            }
            let loose = (e.status / 100) % 100 == 0 && !on_sheets.contains(&de);
            match e.kind {
                186 => Some(0),
                143 | 144 => Some(1),
                k if UNTRIMMED_KINDS.contains(&k) || is_bounded_plane(e) => Some(2),
                k if CSG_KINDS.contains(&k) => Some(3),
                k if INSTANCE_KINDS.contains(&k) => Some(4),
                _ if is_wire(e) && loose => Some(5),
                116 if loose => Some(6),
                _ => None,
            }
        };
        let mut content = Content::default();
        for step in 0..=6 {
            let des: Vec<i64> = file
                .entities
                .iter()
                .filter(|(de, e)| stage(**de, e) == Some(step) && !self.visited.contains_key(de))
                .map(|(de, _)| *de)
                .collect();
            content.extend(self.members(&des, built, depth, forced)?);
        }
        Ok(content)
    }

    /// What `members` hold together, at their own coordinates, each with
    /// `forced` forced on it.
    fn members(
        &mut self,
        members: &[i64],
        built: &mut Built,
        depth: usize,
        forced: Option<Colour>,
    ) -> OgeomResult<Content> {
        let trims: Vec<i64> = members
            .iter()
            .copied()
            .filter(|&m| {
                self.file
                    .entity(m)
                    .is_some_and(|e| matches!(e.kind, 143 | 144))
            })
            .collect();
        let poles = self.poles_of_trims(&trims);
        // A nested definition reads its own trims against its own poles,
        // and the enclosing ones are back in force once it is read.
        let outer_poles = core::mem::replace(&mut self.trim_poles, poles);
        let mut content = Content::default();
        let mut read_members = || -> OgeomResult<()> {
            for &member in members {
                let Some(kind) = self.file.entity(member).map(|e| e.kind) else {
                    continue;
                };
                // A solid, a trimmed surface or an instance that fails
                // fails the definition; a surface, constructive solid or
                // curve beside them that fails is reported and passed over.
                match self.member(member, built, depth + 1, forced) {
                    Ok(found) => content.extend(found),
                    Err(e) if !matches!(kind, 143 | 144 | 186 | 408) => self
                        .report
                        .warnings
                        .push(format!("D{member}: subfigure member not read: {e}")),
                    Err(e) => return Err(e),
                }
            }
            Ok(())
        };
        let read = read_members();
        self.trim_poles = outer_poles;
        read?;
        Ok(content)
    }
}
