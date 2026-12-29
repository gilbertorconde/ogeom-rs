//! Product structure, names, colours and construction geometry.

use super::*;

impl<'a> Reader<'a> {
    // --- product structure, names, colours -----------------------------------

    /// Every `GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION` and
    /// `GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION`, in file order,
    /// with the construction geometry it holds: the points, bounded curves
    /// and bounded surfaces of its geometric sets, and the axis placements
    /// that are items of its own. An element the reader cannot read is a
    /// warning, and the rest of the set still reads.
    pub(super) fn construction_sets(&mut self) -> OgeomResult<ConstructionSets> {
        let mut reps: Vec<u64> = self
            .instances
            .iter()
            .filter(|(_, inst)| {
                inst.part("GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION")
                    .is_some()
                    || inst
                        .part("GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION")
                        .is_some()
            })
            .map(|(id, _)| id)
            .collect();
        reps.sort_unstable();
        let mut out = Vec::new();
        for rep in reps {
            let items: Vec<u64> = {
                let inst = match self.lookup(rep) {
                    Ok(Some(inst)) => inst,
                    Ok(None) => continue,
                    Err(e) => {
                        self.report
                            .warnings
                            .push(format!("construction is not read: {e}"));
                        continue;
                    }
                };
                let args = inst
                    .part("GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION")
                    .or_else(|| inst.part("GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION"))
                    .unwrap_or(&[]);
                args.get(1)
                    .and_then(Arg::list)
                    .unwrap_or(&[])
                    .iter()
                    .filter_map(Arg::reference)
                    .collect()
            };
            // The set's geometry is in its own representation's units.
            let units = match self.units_of_representation(rep) {
                Ok(units) => units,
                Err(e) => {
                    self.report
                        .warnings
                        .push(format!("#{rep}: construction is not read: {e}"));
                    continue;
                }
            };
            let length = match units.length {
                Ok(length) => length,
                Err(why) => {
                    self.report
                        .warnings
                        .push(format!("#{rep}: construction is not read: {why}"));
                    continue;
                }
            };
            let held = self.held_units();
            self.put_units(length, units.angle);
            let mut read = Vec::new();
            for item in items {
                ogeom_core::progress::checkpoint()?;
                let inst = match self.lookup(item) {
                    Ok(Some(inst)) => inst,
                    Ok(None) => continue,
                    Err(e) => {
                        self.report
                            .warnings
                            .push(format!("construction is not read: {e}"));
                        continue;
                    }
                };
                let set = inst
                    .part("GEOMETRIC_CURVE_SET")
                    .or_else(|| inst.part("GEOMETRIC_SET"));
                if let Some(args) = set {
                    let elements: Vec<u64> = args
                        .get(1)
                        .and_then(Arg::list)
                        .unwrap_or(&[])
                        .iter()
                        .filter_map(Arg::reference)
                        .collect();
                    self.visited.mark(item);
                    for element in elements {
                        if let Some(found) = self.construction_item(element) {
                            read.push(found);
                        }
                    }
                } else if inst.part("AXIS2_PLACEMENT_3D").is_some() {
                    let name = item_name(inst);
                    match self.frame(item) {
                        Ok(frame) => read.push((name, ConstructionGeometry::Axis(frame))),
                        Err(e) => self
                            .report
                            .warnings
                            .push(format!("#{item}: a construction axis is not read: {e}")),
                    }
                }
            }
            let unresolved = self.unresolved_angle_read();
            self.restore_units(held);
            if let Some(why) = unresolved {
                self.report.warnings.push(format!(
                    "#{rep}: construction is not read: it states an angle: {why}"
                ));
                continue;
            }
            if !read.is_empty() {
                self.visited.mark(rep);
                out.push((rep, read));
            }
        }
        Ok(out)
    }

    /// One element of a geometric set, named: a Cartesian point, a bounded
    /// curve over its stretch (a trimmed curve's between its trims), or a
    /// bounded surface over its window (a rectangularly trimmed one's in
    /// its basis's parameters). `None`, with a warning, for what does not
    /// read or is not bounded.
    fn construction_item(&mut self, id: u64) -> Option<(String, ConstructionGeometry)> {
        let inst = match self.lookup(id) {
            Ok(found) => found?,
            Err(e) => {
                self.report
                    .warnings
                    .push(format!("a geometric set's element is not read: {e}"));
                return None;
            }
        };
        let name = item_name(inst);
        let keyword = inst.keyword().to_owned();
        let surface = inst.parts.iter().any(|(k, _)| {
            k == "PLANE"
                || k.ends_with("_SURFACE")
                || (k.starts_with("SURFACE_") && !k.ends_with("_CURVE"))
        });
        let bounded = |(lo, hi): (f64, f64)| {
            lo.is_finite() && hi.is_finite() && lo < hi && hi - lo <= SURFACE_EXTENT
        };
        let read: OgeomResult<Option<ConstructionGeometry>> =
            if inst.part("CARTESIAN_POINT").is_some() {
                self.point(id).map(|p| Some(ConstructionGeometry::Point(p)))
            } else if surface {
                self.construction_surface(id, &keyword).map(|found| {
                    found
                        .filter(|(_, u, v)| bounded(*u) && bounded(*v))
                        .map(|(surface, u, v)| ConstructionGeometry::Surface { surface, u, v })
                })
            } else if keyword == "TRIMMED_CURVE" {
                self.construction_trim(id).map(|found| {
                    found.map(|(curve, range)| ConstructionGeometry::Curve { curve, range })
                })
            } else {
                self.curve(id).map(|found| {
                    found
                        .map(|curve| (curve.domain(), curve))
                        .filter(|(range, _)| bounded(*range))
                        .map(|(range, curve)| ConstructionGeometry::Curve { curve, range })
                })
            };
        match read {
            Ok(Some(geometry)) => {
                self.construction_elements.insert(id);
                Some((name, geometry))
            }
            Ok(None) => {
                self.report.warnings.push(format!(
                    "#{id}: a geometric set's {keyword} is not read: it is not bounded, \
                     or not a kind read yet"
                ));
                None
            }
            Err(e) => {
                self.report.warnings.push(format!(
                    "#{id}: a geometric set's {keyword} is not read: {e}"
                ));
                None
            }
        }
    }

    /// A trimmed curve of a geometric set over its stretch: between its
    /// trims' parameters where the file names the parameters its master
    /// trim and the basis is one this kernel parameterizes as the file
    /// does (a line, a conic of its own frame, a spline), running forward;
    /// else as [`Self::bounded_curve`] reads it, between its trims' points.
    fn construction_trim(&mut self, id: u64) -> OgeomResult<Option<(Curve, (f64, f64))>> {
        let args = self.args(id, "TRIMMED_CURVE")?;
        let basis_id = args.get(1).and_then(Arg::reference).unwrap_or(0);
        let forward = !args.get(4).is_some_and(|a| a.is_enum("F"));
        let by_parameter = args.get(5).is_some_and(|a| a.is_enum("PARAMETER"));
        let parameter = |trim: Option<&Arg>| {
            trim.and_then(Arg::list)?
                .iter()
                .find_map(|item| match item {
                    Arg::Typed(typed) if typed.0 == "PARAMETER_VALUE" => {
                        typed.1.first().and_then(Arg::number)
                    }
                    _ => None,
                })
        };
        let (Some(v0), Some(v1)) = (parameter(args.get(2)), parameter(args.get(3))) else {
            return self.bounded_curve(id);
        };
        if !forward || !by_parameter {
            return self.bounded_curve(id);
        }
        let basis_keyword = self.instance(basis_id)?.keyword().to_owned();
        let scale = match basis_keyword.as_str() {
            "LINE" => {
                let line = self.args(basis_id, "LINE")?;
                let vector = self.args(ref_at(line, 2), "VECTOR")?;
                vector.get(2).and_then(Arg::number).unwrap_or(1.0) * self.report.scale_mm
            }
            "CIRCLE" | "ELLIPSE" => self.angle(),
            "B_SPLINE_CURVE_WITH_KNOTS" => 1.0,
            _ if self
                .instance(basis_id)?
                .part("B_SPLINE_CURVE_WITH_KNOTS")
                .is_some() =>
            {
                1.0
            }
            _ => return self.bounded_curve(id),
        };
        let Some(basis) = self.curve(basis_id)? else {
            return Ok(None);
        };
        let (a, mut b) = (v0 * scale, v1 * scale);
        if basis.is_periodic() && b <= a {
            let (lo, hi) = basis.domain();
            b += hi - lo;
        }
        if a >= b {
            return self.bounded_curve(id);
        }
        Ok(Some((basis, (a, b))))
    }

    /// A surface of a geometric set with its window: a rectangularly
    /// trimmed surface's basis over the trim's parameters, read in the
    /// file's units for the basis's kind; any other surface over its own
    /// domain.
    #[allow(clippy::type_complexity)]
    fn construction_surface(
        &mut self,
        id: u64,
        keyword: &str,
    ) -> OgeomResult<Option<(SurfaceGeometry, (f64, f64), (f64, f64))>> {
        if keyword != "RECTANGULAR_TRIMMED_SURFACE" {
            return Ok(self.surface(id)?.map(|surface| {
                let (u, v) = surface.domain();
                (surface, u, v)
            }));
        }
        let args = self.args(id, "RECTANGULAR_TRIMMED_SURFACE")?;
        let basis_id = args.get(1).and_then(Arg::reference).unwrap_or(0);
        let Some(basis) = self.surface(basis_id)? else {
            return Ok(None);
        };
        let length = self.report.scale_mm;
        // How the file measures each parameter of the basis: a plane's in
        // lengths, an angle round each axis of revolution, a spline's and a
        // swept curve's own parameter as it is.
        let (u_scale, v_scale) = match self.instance(basis_id)?.keyword() {
            "PLANE" => (length, length),
            "CYLINDRICAL_SURFACE" | "CONICAL_SURFACE" => (self.angle(), length),
            "SPHERICAL_SURFACE" | "TOROIDAL_SURFACE" | "DEGENERATE_TOROIDAL_SURFACE" => {
                (self.angle(), self.angle())
            }
            "SURFACE_OF_LINEAR_EXTRUSION" => (1.0, length),
            "SURFACE_OF_REVOLUTION" => (1.0, self.angle()),
            _ => (1.0, 1.0),
        };
        let n = |i: usize| args.get(i).and_then(Arg::number).unwrap_or(0.0);
        let (u1, u2) = (n(2) * u_scale, n(3) * u_scale);
        let (v1, v2) = (n(4) * v_scale, n(5) * v_scale);
        Ok(Some((
            basis,
            (u1.min(u2), u1.max(u2)),
            (v1.min(v2), v1.max(v2)),
        )))
    }

    /// Construction items into the document under `product`; one the
    /// document refuses is a warning.
    fn add_construction(
        &mut self,
        document: &mut ogeom_doc::Document,
        product: ogeom_doc::ProductId,
        items: Vec<(String, ConstructionGeometry)>,
    ) {
        for (name, geometry) in items {
            if let Err(e) = document.add_construction(product, &name, geometry) {
                self.report
                    .warnings
                    .push(format!("construction item '{name}' is not kept: {e}"));
            }
        }
    }

    /// Assemble the document: the model, plus everything the file says about
    /// products, assemblies, placements and appearance.
    ///
    /// Takes the model out of the reader; geometry reading is over by the
    /// time structure is read. Structure that resists becomes a warning and a
    /// flat document, never an error: the geometry is already good, and a
    /// mangled product tree should not take it down.
    pub(super) fn document(
        &mut self,
        by_item: &FastMap<u64, Shape>,
        solids: &[Shape],
        shells: &[Shape],
        construction: ConstructionSets,
    ) -> OgeomResult<ogeom_doc::Document> {
        // The graph is walked before the model moves, because frames scale
        // through the reader's own unit handling.
        let mut sets: FastMap<u64, Vec<(String, ConstructionGeometry)>> = FastMap::default();
        let order: Vec<u64> = construction.iter().map(|(rep, _)| *rep).collect();
        sets.extend(construction);
        let structure = self.product_structure(by_item, &mut sets);
        let colours = self.colours(by_item);
        let occurrence_colours = self.occurrence_colours();
        let mut pmi = self.pmi_of();

        let mut document = ogeom_doc::Document::over(std::mem::take(&mut self.model));
        match structure {
            Some(products) => {
                let (usages, left_out) = self.build_products(&mut document, products);
                self.drop_left_out_pmi(&document, &mut pmi, &left_out);
                // A colour for one usage goes on its instance. A path of
                // usages names one occurrence; an instance colour is the
                // nearest the document holds, so it goes on the usage that
                // places the part, the path's last.
                for (path, colour) in occurrence_colours {
                    let Some(&(assembly, index)) = path.last().and_then(|u| usages.get(u)) else {
                        continue;
                    };
                    let _ = document.set_instance_colour(assembly, index, colour);
                }
            }
            None => {
                for (i, solid) in solids.iter().enumerate() {
                    document.add_part(format!("solid-{i}"), solid.clone());
                }
                for (i, shell) in shells.iter().enumerate() {
                    document.add_part(format!("shell-{i}"), shell.clone());
                }
            }
        }
        // A set no product reaches is a part of its own, named as its
        // representation is.
        for (i, rep) in order.into_iter().enumerate() {
            let Some(items) = sets.remove(&rep) else {
                continue;
            };
            let name = self
                .lookup(rep)
                .ok()
                .flatten()
                .and_then(|inst| inst.parts.first())
                .and_then(|(_, args)| match args.first() {
                    Some(Arg::Str(name)) if !name.is_empty() => Some(name.clone()),
                    _ => None,
                })
                .unwrap_or_else(|| format!("construction-{i}"));
            let empty = ogeom_algo::build::make_compound(document.model_mut(), &[])?.shape;
            let part = document.add_part(name, empty);
            self.add_construction(&mut document, part, items);
        }
        let parts = crate::step::datums::Parts::of(&document);
        self.drop_unheld_items(&parts, &mut pmi);
        self.settle_datums(&parts, &mut pmi);
        for (shape, colour) in colours {
            document.set_colour(&shape, colour);
        }
        let mut views = self.read_views();
        self.drop_unwritable_locations(&document, &parts, &mut pmi, &mut views);
        *document.pmi_mut() = pmi;
        for (view, volume) in views {
            match volume {
                Some(volume) => document.add_view_with_volume(view, volume),
                None => document.add_view(view),
            };
        }
        Ok(document)
    }

    /// Take out of each annotation the faces and edges no part holds: the
    /// writer has no representation to name them through, so written and
    /// read again the annotation would be without them.
    ///
    /// A datum left with no faces is on its targets' faces: those the file
    /// relates to it, and, where no other datum states its letter, every
    /// target of the letter, which the letter resolves to it. Written, the
    /// target is related to its datum, so the datum reads back on the same
    /// faces.
    fn drop_unheld_items(&mut self, parts: &crate::step::datums::Parts, pmi: &mut ogeom_doc::Pmi) {
        let keep = |items: &mut Vec<ogeom_topo::TShapeId>| {
            items.retain(|item| parts.holds(*item));
        };
        for tolerance in &mut pmi.tolerances {
            keep(&mut tolerance.items);
        }
        for dimension in &mut pmi.dimensions {
            for end in &mut dimension.features {
                keep(end);
            }
        }
        for target in &mut pmi.targets {
            keep(&mut target.items);
        }
        let mut stating: FastMap<String, usize> = FastMap::default();
        for datum in &pmi.datums {
            *stating.entry(datum.label.clone()).or_default() += 1;
        }
        for (at, datum) in pmi.datums.iter_mut().enumerate() {
            keep(&mut datum.items);
            if !datum.items.is_empty() {
                continue;
            }
            let id = self.named.datums.get(at).copied();
            let alone = stating.get(&datum.label) == Some(&1);
            for (t, target) in pmi.targets.iter().enumerate() {
                let related = self
                    .named
                    .targets
                    .get(t)
                    .is_some_and(|(_, related)| id.is_some_and(|id| related.contains(&id)));
                if related || (alone && target.datum == datum.label) {
                    datum.items.extend(target.items.iter().copied());
                }
            }
            datum.items.sort_unstable();
            datum.items.dedup();
        }
    }

    /// Settle the datums against the parts built, by the rule the writer
    /// writes by (see `step::datums`): a datum is identified by its letter
    /// and its part (`DATUM.ur1`), and a reference to a letter resolves to
    /// the datum of that letter on exactly one of the referring
    /// annotation's parts, and otherwise to the document's only datum of
    /// the letter.
    ///
    /// Datums of one letter on the same faces, or on one part alone, the
    /// same part, are one datum, holding the faces of each. A datum the
    /// rule places on no part is left out, with a warning naming why. A
    /// tolerance or a target is left out, with a warning, where the rule
    /// does not lead back to the very datum the file names. A callout
    /// drawing what is left out goes with it, and one drawing a merged
    /// datum draws the one kept.
    fn settle_datums(&mut self, parts: &crate::step::datums::Parts, pmi: &mut ogeom_doc::Pmi) {
        use crate::step::datums::datum_keys;
        use ogeom_doc::Annotated;
        if pmi.datums.is_empty()
            && pmi.targets.is_empty()
            && pmi.tolerances.iter().all(|t| t.datums.is_empty())
        {
            return;
        }
        let named = std::mem::take(&mut self.named);
        let mut warnings = Vec::new();

        // Each datum read, by the datum it is now, and the DATUM each
        // datum now is was read as.
        let mut to_datum: Vec<Option<usize>> = (0..pmi.datums.len()).map(Some).collect();
        let mut files: Vec<u64> = (0..pmi.datums.len())
            .map(|at| named.datums.get(at).copied().unwrap_or(0))
            .collect();
        // Leaving datums out frees the parts they were refused for, so the
        // rule runs again until it places every datum there is.
        let keys = loop {
            let keys = datum_keys(pmi, parts);
            let n = pmi.datums.len();
            if keys.unplaced.is_empty() && (0..n).all(|at| keys.one_with[at] == at) {
                break keys;
            }
            let mut keep = vec![true; n];
            for (at, why) in &keys.unplaced {
                if keep[*at] {
                    warnings.push(format!(
                        "#{}: datum '{}' is left out: {why}",
                        files[*at], pmi.datums[*at].label
                    ));
                }
                keep[*at] = false;
            }
            let faces = |items: &[ogeom_topo::TShapeId]| {
                let mut items = items.to_vec();
                items.sort_unstable();
                items.dedup();
                items
            };
            for at in 0..n {
                let with = keys.one_with[at];
                if with == at || !keep[at] {
                    continue;
                }
                keep[at] = false;
                if faces(&pmi.datums[at].items) == faces(&pmi.datums[with].items) {
                    continue;
                }
                warnings.push(format!(
                    "#{}: datum '{}' is one with #{}: both lie on the part '{}' alone, and a \
                     part holds one datum per letter",
                    files[at],
                    pmi.datums[at].label,
                    files[with],
                    keys.products[with].map_or("", |p| parts.name(p))
                ));
                let extra: Vec<ogeom_topo::TShapeId> = pmi.datums[at]
                    .items
                    .iter()
                    .copied()
                    .filter(|item| !pmi.datums[with].items.contains(item))
                    .collect();
                pmi.datums[with].items.extend(extra);
            }
            let mut next = 0;
            let index: Vec<Option<usize>> = keep
                .iter()
                .map(|&k| {
                    k.then(|| {
                        next += 1;
                        next - 1
                    })
                })
                .collect();
            let now: Vec<Option<usize>> = (0..n)
                .map(|at| {
                    let with = keys.one_with[at];
                    if keep[with] { index[with] } else { None }
                })
                .collect();
            for slot in &mut to_datum {
                *slot = slot.and_then(|at| now[at]);
            }
            let mut kept = keep.iter();
            pmi.datums.retain(|_| kept.next().copied().unwrap_or(true));
            let mut kept = keep.iter();
            files.retain(|_| kept.next().copied().unwrap_or(true));
        };
        let by_file: FastMap<u64, Option<usize>> = named
            .datums
            .iter()
            .enumerate()
            .map(|(at, &id)| (id, to_datum.get(at).copied().flatten()))
            .collect();

        // What a reference resolves to against what the file names: `Err`
        // with why the annotation is left out.
        let check = |label: &str,
                     on: &[usize],
                     resolved: Option<Vec<usize>>,
                     ids: Option<&[u64]>|
         -> Result<(), String> {
            let expected: Option<Vec<Option<usize>>> =
                ids.filter(|ids| !ids.is_empty()).map(|ids| {
                    ids.iter()
                        .map(|id| by_file.get(id).copied().flatten())
                        .collect()
                });
            if let Some(expected) = &expected
                && expected.iter().any(Option::is_none)
            {
                return Err(format!(
                    "it references datum '{label}', which the document does not hold"
                ));
            }
            let Some(resolved) = resolved else {
                return Err(format!(
                    "it references datum '{label}', which resolves to none: {}",
                    keys.why_not(label, on)
                ));
            };
            match expected {
                Some(expected)
                    if expected
                        .iter()
                        .copied()
                        .ne(resolved.iter().copied().map(Some)) =>
                {
                    let name = |ids: &mut dyn Iterator<Item = u64>| {
                        ids.map(|id| format!("#{id}"))
                            .collect::<Vec<_>>()
                            .join(", ")
                    };
                    Err(format!(
                        "it references datum '{label}' as {}, where the letter on its parts \
                         is {}",
                        name(&mut ids.unwrap_or(&[]).iter().copied()),
                        name(&mut resolved.iter().map(|&i| files[i]))
                    ))
                }
                _ if resolved
                    .iter()
                    .any(|&i| keys.products[i] != keys.products[resolved[0]]) =>
                {
                    Err(format!(
                        "its common datum `{label}` joins datums of two parts, which \
                         DATUM_REFERENCE_ELEMENT.wr3 and GENERAL_DATUM_REFERENCE.wr5 forbid"
                    ))
                }
                _ => Ok(()),
            }
        };

        let mut tolerances = Vec::with_capacity(pmi.tolerances.len());
        for (at, tolerance) in pmi.tolerances.iter().enumerate() {
            let on = parts.of_items(&tolerance.items);
            let refs = named.tolerances.get(at);
            let fault = tolerance
                .datums
                .iter()
                .enumerate()
                .find_map(|(r, reference)| {
                    let ids = refs.and_then(|(_, ids)| ids.get(r)).map(Vec::as_slice);
                    let resolved = keys.members(&reference.label, &on);
                    check(&reference.label, &on, resolved, ids).err()
                });
            if let Some(why) = &fault {
                let id = refs.map_or(0, |(id, _)| *id);
                warnings.push(format!(
                    "#{id}: geometric tolerance '{}' is left out: {why}",
                    tolerance.name
                ));
            }
            tolerances.push(fault.is_none());
        }
        let mut targets = Vec::with_capacity(pmi.targets.len());
        for (at, target) in pmi.targets.iter().enumerate() {
            let on = parts.of_items(&target.items);
            let named_target = named.targets.get(at);
            let resolved = keys.resolve(&target.datum, &on).map(|i| vec![i]);
            // The file may relate a target to several DATUMs: it is a target
            // of the one the rule resolves to where that is among them.
            let related = named_target.map_or(&[][..], |(_, d)| d.as_slice());
            let ids: Vec<u64> = match related.iter().find(|id| {
                resolved
                    .as_deref()
                    .and_then(<[usize]>::first)
                    .is_some_and(|&r| by_file.get(*id).copied().flatten() == Some(r))
            }) {
                Some(&id) => vec![id],
                None => related.to_vec(),
            };
            let ids = (!ids.is_empty()).then_some(ids);
            if let Err(why) = check(&target.datum, &on, resolved, ids.as_deref()) {
                let id = named_target.map_or(0, |(id, _)| *id);
                warnings.push(format!("#{id}: a datum target is left out: {why}"));
                targets.push(false);
            } else {
                targets.push(true);
            }
        }
        let renumber = |kept: &[bool]| -> Vec<Option<usize>> {
            let mut next = 0;
            kept.iter()
                .map(|&k| {
                    k.then(|| {
                        next += 1;
                        next - 1
                    })
                })
                .collect()
        };
        let to_tolerance = renumber(&tolerances);
        let mut kept = tolerances.iter();
        pmi.tolerances
            .retain(|_| kept.next().copied().unwrap_or(true));
        let mut kept = targets.iter();
        pmi.targets.retain(|_| kept.next().copied().unwrap_or(true));
        let mut kept = tolerances.iter();
        let named_tolerances: Vec<(u64, Vec<Vec<u64>>)> = named
            .tolerances
            .into_iter()
            .filter(|_| kept.next().copied().unwrap_or(true))
            .collect();
        let mut kept = targets.iter();
        let named_targets: Vec<(u64, Vec<u64>)> = named
            .targets
            .into_iter()
            .filter(|_| kept.next().copied().unwrap_or(true))
            .collect();
        self.named = super::pmi::Named {
            datums: files,
            tolerances: named_tolerances,
            targets: named_targets,
        };

        let mut to_callout = Vec::with_capacity(pmi.callouts.len());
        let mut callouts = Vec::with_capacity(pmi.callouts.len());
        for mut callout in std::mem::take(&mut pmi.callouts) {
            let annotates = match callout.annotates {
                Some(Annotated::Datum(i)) => to_datum
                    .get(i)
                    .copied()
                    .flatten()
                    .map(|i| Some(Annotated::Datum(i))),
                Some(Annotated::Tolerance(i)) => to_tolerance
                    .get(i)
                    .copied()
                    .flatten()
                    .map(|i| Some(Annotated::Tolerance(i))),
                other => Some(other),
            };
            match annotates {
                Some(annotates) => {
                    callout.annotates = annotates;
                    to_callout.push(Some(callouts.len()));
                    callouts.push(callout);
                }
                None => {
                    warnings.push(format!(
                        "callout '{}' is dropped: what it draws is left out",
                        callout.name
                    ));
                    to_callout.push(None);
                }
            }
        }
        pmi.callouts = callouts;
        self.callout_index = std::mem::take(&mut self.callout_index)
            .into_iter()
            .filter_map(|(id, i)| Some((id, to_callout.get(i).copied().flatten()?)))
            .collect();
        warnings.sort();
        self.report.warnings.extend(warnings);
    }

    /// Take out of `pmi` every location whose ends lie on two parts, where
    /// the document is written in AP242, with a warning naming why: AP242
    /// has no form of one (`DIMENSIONAL_LOCATION.wr2`). It is written in
    /// AP242 when read in it, or when what else it holds is beyond AP214;
    /// a location beyond AP214 itself has no form in either. A callout
    /// drawing one goes with it, and the views showing that callout no
    /// longer list it.
    fn drop_unwritable_locations(
        &mut self,
        document: &ogeom_doc::Document,
        parts: &crate::step::datums::Parts,
        pmi: &mut ogeom_doc::Pmi,
        views: &mut [(ogeom_doc::View, Option<ogeom_doc::ViewVolume>)],
    ) {
        use crate::step::{datums, write};
        let parts_held = document
            .products()
            .filter(|(_, p)| matches!(p.kind, ogeom_doc::ProductKind::Part { .. }))
            .count();
        if parts_held < 2 || !pmi.dimensions.iter().any(|d| d.location) {
            return;
        }
        let crossing = datums::cross_part_locations(pmi, parts);
        if crossing.is_empty() {
            return;
        }
        let mut rest = pmi.clone();
        for &at in crossing.iter().rev() {
            rest.dimensions.remove(at);
        }
        let names: Vec<&str> = views.iter().map(|(view, _)| view.name.as_str()).collect();
        let because = write::ap242_reason(self.schema.as_deref(), &names, &rest);
        let mut dropped = vec![false; pmi.dimensions.len()];
        for &at in &crossing {
            let dimension = &pmi.dimensions[at];
            let one = std::slice::from_ref(dimension);
            let own = write::ap242_reason(
                None,
                &[],
                &ogeom_doc::Pmi {
                    dimensions: one.to_vec(),
                    ..ogeom_doc::Pmi::new()
                },
            );
            let Some(why) = because.clone().or(own) else {
                continue;
            };
            dropped[at] = true;
            self.report.warnings.push(format!(
                "dimension '{}' is left out: its ends lie on two parts, which \
                 DIMENSIONAL_LOCATION.wr2 forbids in AP242, the schema the document is \
                 written in because {why}",
                dimension.name
            ));
        }
        let mut next = 0;
        let to_dimension: Vec<Option<usize>> = dropped
            .iter()
            .map(|&gone| {
                (!gone).then(|| {
                    next += 1;
                    next - 1
                })
            })
            .collect();
        let mut kept = dropped.iter();
        pmi.dimensions
            .retain(|_| !kept.next().copied().unwrap_or(false));
        let mut to_callout = Vec::with_capacity(pmi.callouts.len());
        let mut callouts = Vec::with_capacity(pmi.callouts.len());
        for mut callout in std::mem::take(&mut pmi.callouts) {
            if let Some(ogeom_doc::Annotated::Dimension(i)) = callout.annotates {
                let Some(i) = to_dimension.get(i).copied().flatten() else {
                    self.report.warnings.push(format!(
                        "callout '{}' is dropped: the dimension it draws is left out",
                        callout.name
                    ));
                    to_callout.push(None);
                    continue;
                };
                callout.annotates = Some(ogeom_doc::Annotated::Dimension(i));
            }
            to_callout.push(Some(callouts.len()));
            callouts.push(callout);
        }
        pmi.callouts = callouts;
        for (view, _) in views {
            view.callouts = view
                .callouts
                .iter()
                .filter_map(|&i| to_callout.get(i).copied().flatten())
                .collect();
        }
    }

    /// Take out of `pmi` every annotation on a part that is left out, with a
    /// warning naming it: it has no occurrence to stand on, and written
    /// again it would attach to another product. A callout drawing one goes
    /// with it, and the drawn and the viewed keep their own.
    fn drop_left_out_pmi(
        &mut self,
        document: &ogeom_doc::Document,
        pmi: &mut ogeom_doc::Pmi,
        left_out: &[(String, Shape)],
    ) {
        if left_out.is_empty() || pmi.is_empty() {
            return;
        }
        // A part placed many times, or shapes sharing topology, are walked
        // once: each walk passes by the nodes an earlier one entered.
        let mut held: FastSet<ogeom_topo::TShapeId> = FastSet::default();
        let mut entered: FastSet<ogeom_topo::TShapeId> = FastSet::default();
        for root in document.roots() {
            let Ok(occurrences) = document.occurrences_of(root) else {
                continue;
            };
            for occurrence in occurrences {
                topology_of(
                    document.model(),
                    &occurrence.shape,
                    &mut entered,
                    &mut |id| {
                        held.insert(id);
                    },
                );
            }
        }
        let mut lost: FastMap<ogeom_topo::TShapeId, String> = FastMap::default();
        let mut entered: FastSet<ogeom_topo::TShapeId> = FastSet::default();
        for (name, shape) in left_out {
            topology_of(document.model(), shape, &mut entered, &mut |id| {
                if !held.contains(&id) {
                    lost.entry(id).or_insert_with(|| name.clone());
                }
            });
        }
        if lost.is_empty() {
            return;
        }
        let mut warnings = Vec::new();
        let keep =
            |kind: &str, name: &str, items: &[ogeom_topo::TShapeId], warnings: &mut Vec<String>| {
                match items.iter().find_map(|id| lost.get(id)) {
                    Some(part) => {
                        warnings.push(format!(
                            "{kind} '{name}' is dropped: it is on '{part}', which is left out"
                        ));
                        false
                    }
                    None => true,
                }
            };
        let renumber = |kept: &[bool]| -> Vec<Option<usize>> {
            let mut next = 0;
            kept.iter()
                .map(|&k| {
                    k.then(|| {
                        next += 1;
                        next - 1
                    })
                })
                .collect()
        };
        let dimensions: Vec<bool> = pmi
            .dimensions
            .iter()
            .map(|d| keep("dimension", &d.name, &d.features.concat(), &mut warnings))
            .collect();
        let tolerances: Vec<bool> = pmi
            .tolerances
            .iter()
            .map(|t| keep("tolerance", &t.name, &t.items, &mut warnings))
            .collect();
        let datums: Vec<bool> = pmi
            .datums
            .iter()
            .map(|d| keep("datum", &d.label, &d.items, &mut warnings))
            .collect();
        let targets: Vec<bool> = pmi
            .targets
            .iter()
            .map(|t| keep("datum target", &t.identifier(), &t.items, &mut warnings))
            .collect();
        let mut kept = targets.iter();
        pmi.targets.retain(|_| kept.next().copied().unwrap_or(true));
        let mut kept = targets.iter();
        self.named
            .targets
            .retain(|_| kept.next().copied().unwrap_or(true));
        let mut kept = tolerances.iter();
        self.named
            .tolerances
            .retain(|_| kept.next().copied().unwrap_or(true));
        let mut kept = datums.iter();
        self.named
            .datums
            .retain(|_| kept.next().copied().unwrap_or(true));
        let (to_dimension, to_tolerance, to_datum) = (
            renumber(&dimensions),
            renumber(&tolerances),
            renumber(&datums),
        );
        let mut kept = dimensions.iter();
        pmi.dimensions
            .retain(|_| kept.next().copied().unwrap_or(true));
        let mut kept = tolerances.iter();
        pmi.tolerances
            .retain(|_| kept.next().copied().unwrap_or(true));
        let mut kept = datums.iter();
        pmi.datums.retain(|_| kept.next().copied().unwrap_or(true));
        let mut callouts = Vec::new();
        for callout in std::mem::take(&mut pmi.callouts) {
            use ogeom_doc::Annotated;
            let annotates = match callout.annotates {
                None => Some(None),
                Some(Annotated::Dimension(i)) => to_dimension
                    .get(i)
                    .copied()
                    .flatten()
                    .map(|i| Some(Annotated::Dimension(i))),
                Some(Annotated::Tolerance(i)) => to_tolerance
                    .get(i)
                    .copied()
                    .flatten()
                    .map(|i| Some(Annotated::Tolerance(i))),
                Some(Annotated::Datum(i)) => to_datum
                    .get(i)
                    .copied()
                    .flatten()
                    .map(|i| Some(Annotated::Datum(i))),
            };
            match annotates {
                Some(annotates)
                    if keep("callout", &callout.name, &callout.items, &mut warnings) =>
                {
                    callouts.push(Some(ogeom_doc::Callout {
                        annotates,
                        ..callout
                    }));
                }
                Some(_) => callouts.push(None),
                None => {
                    warnings.push(format!(
                        "callout '{}' is dropped: what it draws is on a part left out",
                        callout.name
                    ));
                    callouts.push(None);
                }
            }
        }
        let to_callout = renumber(&callouts.iter().map(Option::is_some).collect::<Vec<_>>());
        pmi.callouts = callouts.into_iter().flatten().collect();
        self.callout_index = std::mem::take(&mut self.callout_index)
            .into_iter()
            .filter_map(|(id, i)| Some((id, to_callout.get(i).copied().flatten()?)))
            .collect();
        self.report.warnings.extend(warnings);
    }

    /// The file's product graph, or `None` when it has none worth the name.
    fn product_structure(
        &mut self,
        by_item: &FastMap<u64, Shape>,
        sets: &mut FastMap<u64, Vec<(String, ConstructionGeometry)>>,
    ) -> Option<Vec<PdEntry>> {
        // PRODUCT_DEFINITION -> name, via formation and product.
        let mut pds: Vec<u64> = self
            .instances
            .iter()
            .filter(|(_, inst)| inst.part("PRODUCT_DEFINITION").is_some())
            .filter(|(_, inst)| inst.part("PRODUCT_DEFINITION_RELATIONSHIP").is_none())
            .map(|(id, _)| id)
            .collect();
        pds.sort_unstable();
        if pds.is_empty() {
            return None;
        }

        // SHAPE_DEFINITION_REPRESENTATION: definition (a PRODUCT_DEFINITION_SHAPE
        // over a PD or a usage) -> shape representation.
        let mut sr_of_pd: FastMap<u64, u64> = FastMap::default();
        let sdrs: Vec<(u64, u64)> = self
            .instances
            .iter()
            .filter(|(_, inst)| inst.part("SHAPE_DEFINITION_REPRESENTATION").is_some())
            .filter_map(|(id, _)| {
                let args = self.args(id, "SHAPE_DEFINITION_REPRESENTATION").ok()?;
                Some((args.first()?.reference()?, args.get(1)?.reference()?))
            })
            .collect();
        for (pds_id, sr) in sdrs {
            if let Some(definition) = self.definition_of_shape(pds_id) {
                sr_of_pd.insert(definition, sr);
            }
        }

        // A product's solids may live one representation over: AP203 files
        // routinely tie the product to a bare axis representation and hang
        // the B-rep off it through a plain SHAPE_REPRESENTATION_RELATIONSHIP.
        // Only the plain ones are followed; the transformation-carrying kind
        // is an assembly edge, and so is any a usage's placement names, and
        // following one would leak one product's geometry into another.
        let edges: FastSet<u64> = self
            .instances
            .values()
            .filter_map(|inst| inst.part("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"))
            .filter_map(|args| args.first().and_then(Arg::reference))
            .collect();
        let mut linked: FastMap<u64, Vec<u64>> = FastMap::default();
        let mut srrs: Vec<u64> = self
            .instances
            .iter()
            .filter(|(id, inst)| {
                !edges.contains(id)
                    && inst.part("SHAPE_REPRESENTATION_RELATIONSHIP").is_some()
                    && inst
                        .part("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
                        .is_none()
            })
            .map(|(id, _)| id)
            .collect();
        srrs.sort_unstable();
        for srr in srrs {
            let args = {
                let Ok(instance) = self.instance(srr) else {
                    continue;
                };
                let Some(args) = instance
                    .part("SHAPE_REPRESENTATION_RELATIONSHIP")
                    .or_else(|| instance.part("REPRESENTATION_RELATIONSHIP"))
                else {
                    continue;
                };
                args.to_vec()
            };
            if let (Some(a), Some(b)) = (
                args.get(2).and_then(Arg::reference),
                args.get(3).and_then(Arg::reference),
            ) {
                linked.entry(a).or_default().push(b);
                linked.entry(b).or_default().push(a);
            }
        }

        let mut entries = Vec::new();
        for pd in pds {
            let name = self.product_name(pd).unwrap_or_else(|| format!("#{pd}"));
            let mut shapes: Vec<Shape> = Vec::new();
            let mut construction = Vec::new();
            if let Some(&sr) = sr_of_pd.get(&pd) {
                let mut reps = vec![sr];
                reps.extend(linked.get(&sr).into_iter().flatten().copied());
                for rep in reps {
                    if let Some(items) = self.representation_items(rep) {
                        shapes.extend(items.iter().filter_map(|item| by_item.get(item).cloned()));
                    }
                    construction.extend(sets.remove(&rep).into_iter().flatten());
                }
            }
            entries.push(PdEntry {
                pd,
                name,
                shapes,
                construction,
                children: Vec::new(),
                left_out: Vec::new(),
            });
        }

        // NEXT_ASSEMBLY_USAGE_OCCURRENCE: parent -> child, with the placement
        // recovered from the CONTEXT_DEPENDENT_SHAPE_REPRESENTATION over it.
        let mut nauos: Vec<u64> = self
            .instances
            .iter()
            .filter(|(_, inst)| inst.part("NEXT_ASSEMBLY_USAGE_OCCURRENCE").is_some())
            .map(|(id, _)| id)
            .collect();
        nauos.sort_unstable();
        let entry_of_pd: FastMap<u64, usize> =
            entries.iter().enumerate().map(|(i, e)| (e.pd, i)).collect();
        for nauo in nauos {
            let Ok(args) = self.args(nauo, "NEXT_ASSEMBLY_USAGE_OCCURRENCE") else {
                continue;
            };
            let (Some(parent), Some(child)) = (
                args.get(3).and_then(Arg::reference),
                args.get(4).and_then(Arg::reference),
            ) else {
                continue;
            };
            let name = args
                .get(5)
                .and_then(|a| match a {
                    Arg::Str(s) if !s.is_empty() => Some(s.clone()),
                    _ => None,
                })
                .or_else(|| {
                    self.args(nauo, "NEXT_ASSEMBLY_USAGE_OCCURRENCE")
                        .ok()
                        .and_then(|args| match args.get(1) {
                            Some(Arg::Str(s)) if !s.is_empty() => Some(s.clone()),
                            _ => None,
                        })
                });
            let child_sr = sr_of_pd.get(&child).copied();
            let parent_sr = sr_of_pd.get(&parent).copied();
            let at = self.usage_transform(nauo, child_sr, parent_sr, &linked);
            let Some(&at_index) = entry_of_pd.get(&parent) else {
                continue;
            };
            match at {
                Ok(at) => entries[at_index].children.push((child, at, name, nauo)),
                Err(e) => entries[at_index].left_out.push(LeftOut {
                    child,
                    usage: nauo,
                    name,
                    why: e.to_string(),
                }),
            }
        }
        Some(entries)
    }

    /// The `PRODUCT_DEFINITION` (or usage) a `PRODUCT_DEFINITION_SHAPE` is over.
    fn definition_of_shape(&mut self, pds_id: u64) -> Option<u64> {
        let args = self.args(pds_id, "PRODUCT_DEFINITION_SHAPE").ok()?;
        args.get(2).and_then(Arg::reference)
    }

    /// A product definition's product name.
    fn product_name(&mut self, pd: u64) -> Option<String> {
        let formation = self
            .args(pd, "PRODUCT_DEFINITION")
            .ok()?
            .get(2)
            .and_then(Arg::reference)?;
        // The formation, plain or with its source named (a mesh converter's
        // habit, and a modeller's for an assembly's parts) carries the
        // product in its third slot either way, whether it stands alone or
        // as one part of a complex instance.
        let product = [
            "PRODUCT_DEFINITION_FORMATION",
            "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE",
        ]
        .into_iter()
        .find_map(|keyword| {
            self.instance(formation)
                .ok()?
                .part(keyword)
                .or_else(|| self.args(formation, keyword).ok())?
                .get(2)
                .and_then(Arg::reference)
        })?;
        // The product's name, or its id where the name is blank: a mesh
        // converter fills the id and leaves the name empty.
        let args = self.args(product, "PRODUCT").ok()?;
        [args.get(1), args.first()]
            .into_iter()
            .find_map(|arg| match arg {
                Some(Arg::Str(name)) if !name.is_empty() => Some(name.clone()),
                _ => None,
            })
    }

    /// A representation's item references.
    pub(super) fn representation_items(&mut self, sr: u64) -> Option<Vec<u64>> {
        let instance = self.instance(sr).ok()?;
        // Every subtype a file names a shape representation by: the B-rep
        // kinds, the surface-model kinds a mesh converter writes, and the
        // plain one.
        let args = [
            "SHAPE_REPRESENTATION",
            "ADVANCED_BREP_SHAPE_REPRESENTATION",
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
            "FACETED_BREP_SHAPE_REPRESENTATION",
            "SHAPE_REPRESENTATION_WITH_PARAMETERS",
            "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION",
            "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION",
            "REPRESENTATION",
        ]
        .into_iter()
        .find_map(|keyword| instance.part(keyword))?
        .to_vec();
        Some(
            args.get(1)?
                .list()?
                .iter()
                .filter_map(Arg::reference)
                .collect(),
        )
    }

    /// The placement a usage's `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` states,
    /// the identity where none describes the usage, or where its relationship
    /// states no transformation and no mapped item places the child.
    ///
    /// The transformation is item-defined, aligning an axis placement in the
    /// child's space with one in the parent's, or a Cartesian operator,
    /// taking the first representation's space into the second's. Which
    /// side is the child follows from which side of the relationship is the
    /// child's own shape representation, not from argument order, because
    /// real files disagree about the order. Each placement is read in the
    /// units of the representation it is in.
    ///
    /// # Errors
    ///
    /// Where the placement the file states does not read: a transformation
    /// of another kind, one of its entities missing or listing an entity
    /// twice, a placement that is no frame, an operator between
    /// representations whose length units differ (whether its origin and
    /// scale state the one or the other the standard does not say), or
    /// several mapped items of the child, of which none is the usage's. Also
    /// where no representation describes the usage but one the file holds
    /// does not say which usage it describes, while either side it relates
    /// is the parent's or the child's shape representation, or one a plain
    /// shape relationship links to either, or it relates nothing that
    /// reads, or the parent or the child has no shape representation.
    fn usage_transform(
        &mut self,
        nauo: u64,
        child_sr: Option<u64>,
        parent_sr: Option<u64>,
        linked: &FastMap<u64, Vec<u64>>,
    ) -> OgeomResult<Transform> {
        if self.cdsr_of_nauo.is_none() {
            // One pass over the CDSRs, each resolved to the usage it
            // describes, in ascending id order, so a usage described twice
            // keeps the lowest-id one.
            let mut cdsrs: Vec<u64> = self
                .instances
                .iter()
                .filter(|(_, inst)| {
                    inst.part("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
                        .is_some()
                })
                .map(|(id, _)| id)
                .collect();
            cdsrs.sort_unstable();
            let mut index: FastMap<u64, u64> = FastMap::default();
            for id in cdsrs {
                let args = self.args(id, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION").ok();
                let owner = args
                    .and_then(|args| args.get(1))
                    .and_then(Arg::reference)
                    .and_then(|pds| self.definition_of_shape(pds));
                match owner {
                    Some(owner) => {
                        index.entry(owner).or_insert(id);
                    }
                    None => {
                        let related = args
                            .and_then(|args| args.first())
                            .and_then(Arg::reference)
                            .and_then(|rr| self.related(rr).ok());
                        self.unowned_cdsrs.push((id, related));
                    }
                }
            }
            self.cdsr_of_nauo = Some(index);
        }
        let Some(cdsr) = self
            .cdsr_of_nauo
            .as_ref()
            .and_then(|index| index.get(&nauo).copied())
        else {
            // A placement that does not say which usage it places may be
            // this one's where either side is the parent's or the child's
            // shape representation, or one a plain shape relationship links
            // to it, or where nothing it relates reads.
            let own: Vec<u64> = [child_sr, parent_sr]
                .into_iter()
                .flatten()
                .flat_map(|sr| {
                    std::iter::once(sr).chain(linked.get(&sr).into_iter().flatten().copied())
                })
                .collect();
            let mine = |pair: Option<(u64, u64)>| match (pair, child_sr, parent_sr) {
                (Some((a, b)), Some(_), Some(_)) => own.contains(&a) || own.contains(&b),
                _ => true,
            };
            if let Some(&(unowned, related)) =
                self.unowned_cdsrs.iter().find(|&&(_, pair)| mine(pair))
            {
                let why = if related.is_some() {
                    "while it relates a representation of this usage's"
                } else {
                    "and what it relates does not read"
                };
                ogeom_bail!(
                    Construction,
                    "no CONTEXT_DEPENDENT_SHAPE_REPRESENTATION names it, and #{unowned} \
                     does not say which usage it places, {why}"
                );
            }
            return Ok(Transform::IDENTITY);
        };
        let Some(rr) = self
            .args(cdsr, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")?
            .first()
            .and_then(Arg::reference)
        else {
            ogeom_bail!(
                Construction,
                "#{cdsr}: a CONTEXT_DEPENDENT_SHAPE_REPRESENTATION without a relationship"
            );
        };
        let relationship = self.instance(rr)?;
        let transformed = relationship
            .part("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
            .is_some();
        let (rep_1, rep_2) = self.related(rr)?;
        if !transformed {
            return self.mapped_transform(rep_1, rep_2, child_sr);
        }
        let Some(transformation) = self
            .args(rr, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")?
            .first()
            .and_then(Arg::reference)
        else {
            ogeom_bail!(
                Construction,
                "#{rr}: a REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION without a transformation"
            );
        };
        // rep_1 is taken into rep_2. When rep_1 is the child's
        // representation, the child lands in the parent by the motion as it
        // is; otherwise by its inverse.
        let child_first = match child_sr {
            Some(sr) => rep_1 == sr || rep_2 != sr,
            None => true,
        };
        let kind = self.instance(transformation)?;
        let motion = if kind.part("ITEM_DEFINED_TRANSFORMATION").is_some() {
            let (item_1, item_2) = {
                let args = self.args(transformation, "ITEM_DEFINED_TRANSFORMATION")?;
                match (
                    args.get(2).and_then(Arg::reference),
                    args.get(3).and_then(Arg::reference),
                ) {
                    (Some(a), Some(b)) => (a, b),
                    _ => ogeom_bail!(
                        Construction,
                        "#{transformation}: an ITEM_DEFINED_TRANSFORMATION without both items"
                    ),
                }
            };
            let frame_1 = self.in_units_of(rep_1, |reader| reader.frame(item_1))?;
            let frame_2 = self.in_units_of(rep_2, |reader| reader.frame(item_2))?;
            // Either way round, composed directly rather than inverted.
            return Ok(if child_first {
                Transform::from_frame(&frame_2) * Transform::to_frame(&frame_1)
            } else {
                Transform::from_frame(&frame_1) * Transform::to_frame(&frame_2)
            });
        } else if kind.part("CARTESIAN_TRANSFORMATION_OPERATOR_3D").is_some() {
            self.same_length_units(rep_1, rep_2, transformation)?;
            self.in_units_of(rep_2, |reader| {
                reader.transformation_operator(transformation)
            })?
        } else {
            ogeom_bail!(
                Construction,
                "#{transformation} is {}, where an ITEM_DEFINED_TRANSFORMATION or a \
                 CARTESIAN_TRANSFORMATION_OPERATOR_3D was needed",
                kind.keyword()
            );
        };
        if child_first {
            Ok(motion)
        } else {
            motion.inverse()
        }
    }

    /// The two representations relationship `rr` relates, whether it is
    /// written alone or as a part of a complex instance.
    fn related(&mut self, rr: u64) -> OgeomResult<(u64, u64)> {
        let relationship = self.instance(rr)?;
        // Written alone, the shape relationship carries the attributes its
        // supertype carries as a part of a complex instance.
        let keyword = if relationship.part("REPRESENTATION_RELATIONSHIP").is_some() {
            "REPRESENTATION_RELATIONSHIP"
        } else {
            "SHAPE_REPRESENTATION_RELATIONSHIP"
        };
        let args = self.args(rr, keyword)?;
        match (
            args.get(2).and_then(Arg::reference),
            args.get(3).and_then(Arg::reference),
        ) {
            (Some(a), Some(b)) => Ok((a, b)),
            _ => ogeom_bail!(
                Construction,
                "#{rr}: a REPRESENTATION_RELATIONSHIP without both representations"
            ),
        }
    }

    /// Refuse operator `operator` between representations `a` and `b` where
    /// their length units differ: its origin and scale could be meant in
    /// either.
    fn same_length_units(&mut self, a: u64, b: u64, operator: u64) -> OgeomResult<()> {
        let mut lengths = [0.0; 2];
        for (length, rep) in lengths.iter_mut().zip([a, b]) {
            *length = match self.units_of_representation(rep)?.length {
                Ok(length) => length,
                Err(why) => ogeom_bail!(
                    Construction,
                    "#{operator}: a transformation operator from #{rep}: {why}"
                ),
            };
        }
        let [ua, ub] = lengths;
        if !same_scale(ua, ub) {
            ogeom_bail!(
                Construction,
                "#{operator}: a transformation operator between #{a}, in {ua} mm per unit, \
                 and #{b}, in {ub} mm per unit; whether its origin and scale are meant in \
                 the one or the other the standard does not say"
            );
        }
        Ok(())
    }

    /// The placement of a usage whose relationship relates the two
    /// representations with no transformation: the one the mapped item of the
    /// child's representation in the parent's states, from the mapping's
    /// origin onto the item's target, a placement or a Cartesian operator,
    /// or the identity where there is none. The origin is read in the units
    /// of the representation mapped, the target in those of the one holding
    /// the item.
    ///
    /// # Errors
    ///
    /// Where there are several such items, where one, its mapping or either
    /// placement does not read, or where its target is an operator between
    /// representations whose length units differ.
    fn mapped_transform(
        &mut self,
        rep_1: u64,
        rep_2: u64,
        child_sr: Option<u64>,
    ) -> OgeomResult<Transform> {
        let pairs: &[(u64, u64)] = match child_sr {
            Some(sr) if sr == rep_1 => &[(rep_2, rep_1)],
            Some(sr) if sr == rep_2 => &[(rep_1, rep_2)],
            _ => &[(rep_1, rep_2), (rep_2, rep_1)],
        };
        let mut found: Option<(u64, u64, u64, u64, u64)> = None;
        for &(holder, held) in pairs {
            for item in self.representation_items(holder).unwrap_or_default() {
                // Written alone the item's name comes first; its map and its
                // target are its last two attributes either way.
                let Some([map, target]) = self
                    .instances
                    .unchecked(item)
                    .and_then(|i| i.part("MAPPED_ITEM"))
                    .and_then(|args| args.last_chunk::<2>())
                    .map(|pair| pair.each_ref().map(Arg::reference))
                else {
                    continue;
                };
                let (Some(map), Some(target)) = (map, target) else {
                    continue;
                };
                let Some([origin, mapped]) = self
                    .instances
                    .unchecked(map)
                    .and_then(|m| m.part("REPRESENTATION_MAP"))
                    .and_then(|args| args.first_chunk::<2>())
                    .map(|pair| pair.each_ref().map(Arg::reference))
                else {
                    continue;
                };
                if mapped != Some(held) {
                    continue;
                }
                self.instance(item)?;
                self.instance(map)?;
                let Some(origin) = origin else {
                    ogeom_bail!(
                        Construction,
                        "#{map}: a REPRESENTATION_MAP without an origin"
                    );
                };
                if let Some((first, ..)) = found {
                    ogeom_bail!(
                        Construction,
                        "#{first} and #{item} both map the representation it uses"
                    );
                }
                found = Some((item, origin, target, holder, held));
            }
        }
        let Some((_, origin, target, holder, held)) = found else {
            return Ok(Transform::IDENTITY);
        };
        let from = self.in_units_of(held, |reader| reader.frame(origin))?;
        let onto = self.instance(target)?;
        if onto.part("CARTESIAN_TRANSFORMATION_OPERATOR_3D").is_some() {
            self.same_length_units(holder, held, target)?;
            let motion =
                self.in_units_of(holder, |reader| reader.transformation_operator(target))?;
            return Ok(motion * Transform::to_frame(&from));
        }
        let onto = self.in_units_of(holder, |reader| reader.frame(target))?;
        Ok(Transform::from_frame(&onto) * Transform::to_frame(&from))
    }

    /// Products into the document: assemblies for the parents, parts for the
    /// shaped, instances for the usage edges.
    ///
    /// Returns each usage written as an instance, by the usage's id: the
    /// assembly it is in and its index among the assembly's instances; and
    /// the shapes of the products left out, by name. Each usage left out is
    /// warned of by its name, the product it places and the one it is in,
    /// with the products left out with it.
    fn build_products(
        &mut self,
        document: &mut ogeom_doc::Document,
        mut entries: Vec<PdEntry>,
    ) -> (Usages, Vec<(String, Shape)>) {
        let mut usages = FastMap::default();
        let mut ids: FastMap<u64, ogeom_doc::ProductId> = FastMap::default();
        let unplaced = unplaced(&entries);
        self.warn_left_out(&entries, &unplaced);
        let mut left_out = Vec::new();
        for entry in &mut entries {
            if unplaced.contains(&entry.pd) {
                left_out.extend(entry.shapes.iter().map(|s| (entry.name.clone(), s.clone())));
                continue;
            }
            let shape = match entry.shapes.len() {
                // A product whose content is all construction geometry is
                // a part over nothing, carrying it.
                0 if !entry.construction.is_empty()
                    && entry.children.is_empty()
                    && entry.left_out.is_empty() =>
                {
                    match ogeom_algo::build::make_compound(document.model_mut(), &[]) {
                        Ok(built) => Some(built.shape),
                        Err(_) => None,
                    }
                }
                0 => None,
                1 => Some(entry.shapes[0].clone()),
                _ => match ogeom_algo::build::make_compound(document.model_mut(), &entry.shapes) {
                    Ok(built) => Some(built.shape),
                    Err(_) => Some(entry.shapes[0].clone()),
                },
            };
            if entry.children.is_empty() && entry.left_out.is_empty() {
                if let Some(shape) = shape {
                    ids.insert(entry.pd, document.add_part(&entry.name, shape));
                }
                // A product with neither shape nor children holds nothing a
                // document can say; it is left out.
            } else {
                let assembly = document.add_assembly(&entry.name);
                ids.insert(entry.pd, assembly);
                // An assembly with its own geometry keeps it as a body part
                // placed at identity: rare, but files do it.
                if let Some(shape) = shape {
                    let body = document.add_part(format!("{}-body", entry.name), shape);
                    let _ = document.add_instance(assembly, body, Transform::IDENTITY, None);
                }
            }
            if let Some(&id) = ids.get(&entry.pd) {
                let items = std::mem::take(&mut entry.construction);
                self.add_construction(document, id, items);
            }
        }
        for entry in &entries {
            let Some(&parent) = ids.get(&entry.pd) else {
                continue;
            };
            for (child, at, name, nauo) in &entry.children {
                let Some(&child_id) = ids.get(child) else {
                    self.report.warnings.push(format!(
                        "#{child}: an assembly child holds nothing readable"
                    ));
                    continue;
                };
                let index = match document.get(parent).map(|p| &p.kind) {
                    Some(ogeom_doc::ProductKind::Assembly { children }) => children.len(),
                    _ => 0,
                };
                match document.add_instance(parent, child_id, *at, name.clone()) {
                    Ok(()) => {
                        usages.insert(*nauo, (parent, index));
                    }
                    Err(e) => self
                        .report
                        .warnings
                        .push(format!("assembly edge #{} -> #{child}: {e}", entry.pd)),
                }
            }
        }
        (usages, left_out)
    }

    /// One warning per usage left out: its id and why, its name, the
    /// product it places and the one it is in, and every product left out
    /// with it, which nothing else places.
    fn warn_left_out(&mut self, entries: &[PdEntry], unplaced: &FastSet<u64>) {
        let by_pd: FastMap<u64, &PdEntry> = entries.iter().map(|e| (e.pd, e)).collect();
        let named = |pd: u64| {
            by_pd
                .get(&pd)
                .map_or_else(|| format!("#{pd}"), |e| format!("'{}'", e.name))
        };
        for entry in entries {
            for gone in &entry.left_out {
                let mut lost: Vec<u64> = Vec::new();
                let mut stack = vec![gone.child];
                while let Some(pd) = stack.pop() {
                    if !unplaced.contains(&pd) || lost.contains(&pd) {
                        continue;
                    }
                    lost.push(pd);
                    if let Some(e) = by_pd.get(&pd) {
                        stack.extend(e.children.iter().map(|&(child, ..)| child));
                        stack.extend(e.left_out.iter().map(|l| l.child));
                    }
                }
                let usage = gone
                    .name
                    .as_ref()
                    .map_or_else(String::new, |name| format!(" '{name}'"));
                let with = if lost.is_empty() {
                    format!(
                        "{} stands where its other usages place it",
                        named(gone.child)
                    )
                } else {
                    let names: Vec<String> = lost.iter().map(|&pd| named(pd)).collect();
                    format!("left out with it: {}", names.join(", "))
                };
                self.report.warnings.push(format!(
                    "#{}: an assembly usage is left out, its placement is not read: {}; \
                     usage{usage} places {} in {}; {with}",
                    gone.usage,
                    gone.why,
                    named(gone.child),
                    named(entry.pd),
                ));
            }
        }
    }

    /// Colours given to one occurrence: each context-dependent overriding
    /// style, with the usages its context names, outermost first. A context
    /// may name a usage's representation relationship, its
    /// context-dependent shape representation or the usage itself.
    fn occurrence_colours(&mut self) -> Vec<(Vec<u64>, ogeom_doc::Colour)> {
        const KEYWORD: &str = "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM";
        let mut ids: Vec<u64> = self
            .instances
            .iter()
            .filter(|(_, inst)| inst.part(KEYWORD).is_some())
            .map(|(id, _)| id)
            .collect();
        if ids.is_empty() {
            return Vec::new();
        }
        ids.sort_unstable();
        // Each usage's relationship and context-dependent representation,
        // back to the usage.
        let mut usage_of: FastMap<u64, u64> = FastMap::default();
        let described: Vec<(u64, u64)> = self
            .cdsr_of_nauo
            .as_ref()
            .map(|map| map.iter().map(|(&nauo, &cdsr)| (nauo, cdsr)).collect())
            .unwrap_or_default();
        for (nauo, cdsr) in described {
            usage_of.insert(nauo, nauo);
            usage_of.insert(cdsr, nauo);
            if let Some(rr) = self
                .args(cdsr, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
                .ok()
                .and_then(|args| args.first().and_then(Arg::reference))
            {
                usage_of.insert(rr, nauo);
            }
        }
        let mut out = Vec::new();
        for id in ids {
            let Ok(args) = self.args(id, KEYWORD) else {
                continue;
            };
            let styles: Vec<u64> = args
                .get(1)
                .and_then(Arg::list)
                .map(|list| list.iter().filter_map(Arg::reference).collect())
                .unwrap_or_default();
            let path: Vec<u64> = args
                .get(4)
                .and_then(Arg::list)
                .map(|list| {
                    list.iter()
                        .filter_map(Arg::reference)
                        .filter_map(|c| usage_of.get(&c).copied())
                        .collect()
                })
                .unwrap_or_default();
            if path.is_empty() {
                continue;
            }
            if let Some(colour) = styles.iter().find_map(|&style| self.colour_in(style, 0)) {
                out.push((path, colour));
            }
        }
        out
    }

    /// Colours from styled items, keyed to the shapes they style.
    fn colours(&mut self, by_item: &FastMap<u64, Shape>) -> Vec<(Shape, ogeom_doc::Colour)> {
        let mut styled: Vec<u64> = self
            .instances
            .iter()
            .filter(|(_, inst)| {
                inst.part("STYLED_ITEM").is_some() || inst.part("OVER_RIDING_STYLED_ITEM").is_some()
            })
            .map(|(id, _)| id)
            .collect();
        // Sorted so an item styled twice resolves the same way every run;
        // overriding styles carry higher instance numbers in practice, and a
        // later same-shape entry wins the map insertion downstream.
        styled.sort_unstable();
        let mut out = Vec::new();
        for id in styled {
            let args = {
                let Ok(instance) = self.instance(id) else {
                    continue;
                };
                let Some(args) = instance
                    .part("STYLED_ITEM")
                    .or_else(|| instance.part("OVER_RIDING_STYLED_ITEM"))
                else {
                    continue;
                };
                args.to_vec()
            };
            let Some(item) = args.get(2).and_then(Arg::reference) else {
                continue;
            };
            let shapes = match by_item.get(&item).or_else(|| self.faces.get(&item)) {
                Some(shape) => vec![shape.clone()],
                None => self.edge_shapes(item),
            };
            let construction = self.construction_elements.contains(&item);
            if shapes.is_empty() && !construction {
                continue;
            }
            let styles: Vec<u64> = args
                .get(1)
                .and_then(Arg::list)
                .map(|list| list.iter().filter_map(Arg::reference).collect())
                .unwrap_or_default();
            if let Some(colour) = styles.iter().find_map(|&style| self.colour_in(style, 0)) {
                if construction {
                    self.report.warnings.push(format!(
                        "#{id}: the colour it gives construction item #{item} is not read: \
                         construction geometry carries no colour"
                    ));
                }
                out.extend(shapes.into_iter().map(|shape| (shape, colour)));
            }
        }
        out
    }

    /// The first `COLOUR_RGB` reachable from a presentation style, depth-bounded.
    ///
    /// The styled-item chain has five links and real files rearrange them, so
    /// the walk follows references rather than the textbook path.
    fn colour_in(&mut self, id: u64, depth: usize) -> Option<ogeom_doc::Colour> {
        if depth > 6 {
            return None;
        }
        let (keyword, args) = {
            let instance = self.instance(id).ok()?;
            let all: Vec<Arg> = instance
                .parts()
                .flat_map(|(_, args)| args.iter().cloned())
                .collect();
            (instance.keyword().to_owned(), all)
        };
        if keyword == "COLOUR_RGB" {
            let channel = |i: usize| args.get(i).and_then(Arg::number);
            return Some(ogeom_doc::Colour::rgb(
                channel(1)?,
                channel(2)?,
                channel(3)?,
            ));
        }
        // A colour named rather than mixed: one of the eight the standard
        // (ISO 10303-46) defines, each channel fully on or off, read in any
        // case and with any spaces around it. Any other name is no colour,
        // said once for the entity.
        if keyword == "DRAUGHTING_PRE_DEFINED_COLOUR" {
            let name = match args.first() {
                Some(Arg::Str(name)) => name.as_str(),
                _ => "",
            };
            let channels = match name.trim().to_ascii_lowercase().as_str() {
                "black" => Some((0.0, 0.0, 0.0)),
                "red" => Some((1.0, 0.0, 0.0)),
                "green" => Some((0.0, 1.0, 0.0)),
                "blue" => Some((0.0, 0.0, 1.0)),
                "yellow" => Some((1.0, 1.0, 0.0)),
                "magenta" => Some((1.0, 0.0, 1.0)),
                "cyan" => Some((0.0, 1.0, 1.0)),
                "white" => Some((1.0, 1.0, 1.0)),
                _ => None,
            };
            if channels.is_none() && self.unnamed_colours.insert(id) {
                self.report.warnings.push(format!(
                    "#{id}: DRAUGHTING_PRE_DEFINED_COLOUR '{name}' names none of the eight \
                     predefined colours; the item is left uncoloured"
                ));
            }
            return channels.map(|(r, g, b)| ogeom_doc::Colour::rgb(r, g, b));
        }
        let mut refs: Vec<u64> = Vec::new();
        collect_refs(&args, &mut refs);
        refs.into_iter()
            .find_map(|next| self.colour_in(next, depth + 1))
    }
}

/// Hand `found` the faces, edges and vertices of `shape`, and the shape
/// itself, as the topology an annotation names, entering no node `entered`
/// holds and adding each it enters.
fn topology_of(
    model: &ogeom_topo::Model,
    shape: &Shape,
    entered: &mut FastSet<ogeom_topo::TShapeId>,
    found: &mut impl FnMut(ogeom_topo::TShapeId),
) {
    use ogeom_topo::ShapeType;
    found(shape.node());
    let mut stack = vec![shape.node()];
    while let Some(id) = stack.pop() {
        if !entered.insert(id) {
            continue;
        }
        let Some(node) = model.node_by_id(id) else {
            continue;
        };
        if id != shape.node()
            && matches!(
                node.kind(),
                ShapeType::Face | ShapeType::Edge | ShapeType::Vertex
            )
        {
            found(id);
        }
        stack.extend(node.children().iter().map(Shape::node));
    }
}

/// The products placed only through usages left out, and what they hold:
/// with no placement of their own to stand at, they are left out too,
/// rather than standing at the origin as roots.
fn unplaced(entries: &[PdEntry]) -> FastSet<u64> {
    let seeds: Vec<u64> = entries
        .iter()
        .flat_map(|e| e.left_out.iter().map(|l| l.child))
        .collect();
    if seeds.is_empty() {
        return FastSet::default();
    }
    let by_pd: FastMap<u64, &PdEntry> = entries.iter().map(|e| (e.pd, e)).collect();
    let reach = |from: Vec<u64>| {
        let mut seen: FastSet<u64> = FastSet::default();
        let mut stack = from;
        while let Some(pd) = stack.pop() {
            if seen.insert(pd)
                && let Some(entry) = by_pd.get(&pd)
            {
                stack.extend(entry.children.iter().map(|&(child, ..)| child));
            }
        }
        seen
    };
    let children: FastSet<u64> = entries
        .iter()
        .flat_map(|e| {
            e.children
                .iter()
                .map(|&(child, ..)| child)
                .chain(e.left_out.iter().map(|l| l.child))
        })
        .collect();
    let roots: Vec<u64> = entries
        .iter()
        .map(|e| e.pd)
        .filter(|pd| !children.contains(pd))
        .collect();
    let placed = reach(roots);
    reach(seeds)
        .into_iter()
        .filter(|pd| !placed.contains(pd))
        .collect()
}

/// A product definition gathered from the file: its shapes and its usage
/// edges, before anything is committed to the document.
struct PdEntry {
    pd: u64,
    name: String,
    shapes: Vec<Shape>,
    /// The construction geometry its representations carry.
    construction: Vec<(String, ConstructionGeometry)>,
    /// Each usage: the child's definition, its placement, its name and the
    /// usage's own id.
    children: Vec<(u64, Transform, Option<String>, u64)>,
    /// Each usage under it left out, its placement unread: it is an
    /// assembly all the same.
    left_out: Vec<LeftOut>,
}

/// Each usage written as an instance, by the usage's id: the assembly it
/// is in and its index among the assembly's instances.
type Usages = FastMap<u64, (ogeom_doc::ProductId, usize)>;

/// A usage left out, its placement unread.
struct LeftOut {
    /// The child's definition.
    child: u64,
    /// The usage's own id.
    usage: u64,
    /// The usage's name, where it has one.
    name: Option<String>,
    /// Why its placement does not read.
    why: String,
}
