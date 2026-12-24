//! Semantic PMI: dimensions, tolerances, datums, views and callouts.

use super::*;

impl<'a> Reader<'a> {
    // --- semantic PMI --------------------------------------------------------

    /// The file's semantic PMI: dimensions, geometric tolerances, datums.
    ///
    /// Annotations that resist stay out with a warning; PMI never takes the
    /// geometry down.
    pub(super) fn pmi_of(&mut self) -> ogeom_doc::Pmi {
        let mut pmi = ogeom_doc::Pmi::new();
        // Which STEP instance each annotation came from, so the presentation
        // pass can name the annotation a callout draws exactly rather than by
        // matching a string two annotations may share.
        let mut annotation_ids: FastMap<u64, ogeom_doc::Annotated> = FastMap::default();

        // Which topology each shape aspect describes: directly through
        // GEOMETRIC_ITEM_SPECIFIC_USAGE, and one relationship step outward,
        // because composite aspects hold their pieces through relationships.
        let mut aspect_items: FastMap<u64, Vec<ogeom_topo::TShapeId>> = FastMap::default();
        let mut gisus = self.ids_with("GEOMETRIC_ITEM_SPECIFIC_USAGE");
        gisus.sort_unstable();
        for id in gisus {
            let Ok(args) = self.args(id, "GEOMETRIC_ITEM_SPECIFIC_USAGE") else {
                continue;
            };
            let (Some(aspect), Some(item)) = (
                args.get(2).and_then(Arg::reference),
                args.get(4).and_then(Arg::reference),
            ) else {
                continue;
            };
            let nodes = match self.faces.get(&item) {
                Some(face) => vec![face.node()],
                None => self.edge_shapes(item).iter().map(Shape::node).collect(),
            };
            if !nodes.is_empty() {
                aspect_items.entry(aspect).or_default().extend(nodes);
            }
        }
        let mut adjacency: FastMap<u64, Vec<u64>> = FastMap::default();
        // The same relationships, relating to related only: what a parent
        // aspect is made of, and nothing it is merely related to.
        let mut parts_of: FastMap<u64, Vec<u64>> = FastMap::default();
        for id in self.ids_with("SHAPE_ASPECT_RELATIONSHIP") {
            let Ok(args) = self.args(id, "SHAPE_ASPECT_RELATIONSHIP") else {
                continue;
            };
            if let (Some(a), Some(b)) = (
                args.get(2).and_then(Arg::reference),
                args.get(3).and_then(Arg::reference),
            ) {
                adjacency.entry(a).or_default().push(b);
                adjacency.entry(b).or_default().push(a);
                parts_of.entry(a).or_default().push(b);
            }
        }
        let items_for = |aspect: u64| -> Vec<ogeom_topo::TShapeId> {
            // Three relationship steps: a composite aspect holds components,
            // a derived aspect sits behind a composite, and a datum one link
            // behind its features: the deepest chain real files exhibit.
            let mut reach = vec![aspect];
            for _ in 0..3 {
                let mut next = reach.clone();
                for a in &reach {
                    next.extend(adjacency.get(a).into_iter().flatten().copied());
                }
                next.sort_unstable();
                next.dedup();
                reach = next;
            }
            let mut out: Vec<ogeom_topo::TShapeId> = Vec::new();
            for a in reach {
                out.extend(aspect_items.get(&a).into_iter().flatten().copied());
            }
            out.sort_unstable();
            out.dedup();
            out
        };

        // Dimensions: characteristic -> representation, values from the
        // measure items, bounds from any plus/minus tolerance over the same
        // characteristic.
        let mut plus_minus: FastMap<u64, (Option<f64>, Option<f64>)> = FastMap::default();
        for id in self.ids_with("PLUS_MINUS_TOLERANCE") {
            let Ok(args) = self.args(id, "PLUS_MINUS_TOLERANCE") else {
                continue;
            };
            let (Some(tv), Some(dim)) = (
                args.first().and_then(Arg::reference),
                args.get(1).and_then(Arg::reference),
            ) else {
                continue;
            };
            let Ok(tv_args) = self.args(tv, "TOLERANCE_VALUE") else {
                continue;
            };
            let mut bounds = [None, None];
            let mut unread = None;
            for (bound, at) in bounds.iter_mut().zip([0, 1]) {
                let Some(r) = tv_args.get(at).and_then(Arg::reference) else {
                    continue;
                };
                match self.measure_value(r) {
                    Ok(value) => *bound = value.map(|(v, _)| v),
                    Err(why) => {
                        unread = Some(format!("its bound #{r} {why}"));
                        break;
                    }
                }
            }
            if let Some(why) = unread {
                self.report
                    .warnings
                    .push(format!("#{id}: a plus-minus tolerance is left out: {why}"));
                continue;
            }
            let [lower, upper] = bounds;
            plus_minus.insert(dim, (lower, upper));
        }
        let mut dcrs = self.ids_with("DIMENSIONAL_CHARACTERISTIC_REPRESENTATION");
        dcrs.sort_unstable();
        for id in dcrs {
            let Ok(args) = self.args(id, "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION") else {
                continue;
            };
            let (Some(dim), Some(sdr)) = (
                args.first().and_then(Arg::reference),
                args.get(1).and_then(Arg::reference),
            ) else {
                continue;
            };
            let mut values = Vec::new();
            let mut kind = ogeom_doc::MeasureKind::Length;
            let mut unread = None;
            if let Ok(sdr_args) = self.args(sdr, "SHAPE_DIMENSION_REPRESENTATION") {
                for r in sdr_args
                    .get(1)
                    .and_then(Arg::list)
                    .unwrap_or(&[])
                    .iter()
                    .filter_map(Arg::reference)
                {
                    match self.measure_value(r) {
                        Ok(Some((v, k))) => {
                            values.push(v);
                            kind = k;
                        }
                        Ok(None) => {}
                        Err(why) => {
                            unread = Some(format!("its value #{r} {why}"));
                            break;
                        }
                    }
                }
            }
            if let Some(why) = unread {
                self.report
                    .warnings
                    .push(format!("#{id}: a dimension is left out: {why}"));
                continue;
            }
            let (name, location, aspects) = self.dimension_shape(dim);
            let features: Vec<Vec<ogeom_topo::TShapeId>> =
                aspects.into_iter().map(&items_for).collect();
            let (minus, plus) = plus_minus.get(&dim).copied().unwrap_or((None, None));
            annotation_ids.insert(dim, ogeom_doc::Annotated::Dimension(pmi.dimensions.len()));
            pmi.dimensions.push(ogeom_doc::Dimension {
                name,
                values,
                kind,
                plus,
                minus,
                features,
                location,
            });
        }

        // Geometric tolerances: any instance whose subtype names one. The
        // complex form keeps its attributes on the GEOMETRIC_TOLERANCE part;
        // the simple form flattens them into the subtype's own list.
        let is_subtype = |k: &str| {
            k.ends_with("_TOLERANCE")
                && !matches!(
                    k,
                    "GEOMETRIC_TOLERANCE"
                        | "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE"
                        | "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT"
                        | "GEOMETRIC_TOLERANCE_WITH_MODIFIERS"
                        | "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE"
                        | "PLUS_MINUS_TOLERANCE"
                        | "TOLERANCE_VALUE"
                )
        };
        let mut gts: Vec<u64> = self
            .instances
            .iter()
            .filter(|(_, inst)| inst.parts().any(|(k, _)| is_subtype(k)))
            .map(|(id, _)| id)
            .collect();
        gts.sort_unstable();
        for id in gts {
            let (name, magnitude_ref, aspect, kind, modifiers, datum_refs) = {
                let Ok(instance) = self.instance(id) else {
                    continue;
                };
                let subtype = instance
                    .parts()
                    .map(|(k, _)| k.to_owned())
                    .find(|k| is_subtype(k));
                let Some(subtype) = subtype else {
                    continue;
                };
                let base = instance
                    .part("GEOMETRIC_TOLERANCE")
                    .or_else(|| instance.part(&subtype))
                    .unwrap_or(&[])
                    .to_vec();
                let name = match base.first() {
                    Some(Arg::Str(s)) => s.clone(),
                    _ => String::new(),
                };
                let magnitude_ref = base.get(2).and_then(Arg::reference);
                let aspect = base.get(3).and_then(Arg::reference);
                let kind = Some(subtype.trim_end_matches("_TOLERANCE").to_lowercase());
                // Modifiers ride on their own part in the complex form, as
                // a list of enumeration words.
                let modifiers: Vec<String> = instance
                    .part("GEOMETRIC_TOLERANCE_WITH_MODIFIERS")
                    .and_then(|args| args.first())
                    .and_then(Arg::list)
                    .map(|list| {
                        list.iter()
                            .filter_map(|arg| match arg {
                                Arg::Enum(word) => Some(word.to_lowercase()),
                                _ => None,
                            })
                            .collect()
                    })
                    .unwrap_or_default();
                // The complex form keeps the datum list on its own part;
                // the simple form appends it as the subtype's fifth argument.
                let datum_refs: Vec<u64> = instance
                    .part("GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE")
                    .and_then(|args| args.first())
                    .and_then(Arg::list)
                    .or_else(|| base.get(4).and_then(Arg::list))
                    .map(|list| list.iter().filter_map(Arg::reference).collect())
                    .unwrap_or_default();
                (name, magnitude_ref, aspect, kind, modifiers, datum_refs)
            };
            let Some(kind) = kind else {
                continue;
            };
            let magnitude = match magnitude_ref.map(|r| (r, self.measure_value(r))) {
                Some((_, Ok(Some((value, _))))) => value,
                Some((r, Err(why))) => {
                    self.report.warnings.push(format!(
                        "#{id}: geometric tolerance '{name}' is left out: its magnitude #{r} {why}"
                    ));
                    continue;
                }
                _ => 0.0,
            };
            // A datum system states the whole frame, in precedence order
            // and with each reference's modifiers; any other reference is
            // one datum, or one common datum.
            let mut datums: Vec<ogeom_doc::DatumReference> = Vec::new();
            let mut datum_system = false;
            for &r in &datum_refs {
                if let Some(frame) = self.datum_system(r) {
                    datums.extend(frame);
                    datum_system = true;
                } else if let Some(letter) = self.datum_letter(r, 0) {
                    datums.push(letter.into());
                }
            }
            let items = aspect.map(items_for).unwrap_or_default();
            annotation_ids.insert(id, ogeom_doc::Annotated::Tolerance(pmi.tolerances.len()));
            pmi.tolerances.push(ogeom_doc::GeometricTolerance {
                kind,
                name,
                magnitude,
                modifiers,
                datums,
                datum_system,
                items,
            });
        }

        // Datums: the letters, with the features they mark reached through
        // the aspect graph.
        let mut datums = self.ids_with("DATUM");
        datums.sort_unstable();
        for id in datums {
            let letter = {
                let Ok(instance) = self.instance(id) else {
                    continue;
                };
                if instance.part("DATUM_FEATURE").is_some()
                    || instance.part("DATUM_REFERENCE").is_some()
                    || instance.part("DATUM_REFERENCE_COMPARTMENT").is_some()
                    || instance.part("DATUM_SYSTEM").is_some()
                {
                    continue;
                }
                let Some(args) = instance.part("DATUM") else {
                    continue;
                };
                match args.get(4) {
                    Some(Arg::Str(s)) if !s.is_empty() => s.clone(),
                    _ => continue,
                }
            };
            annotation_ids.insert(id, ogeom_doc::Annotated::Datum(pmi.datums.len()));
            pmi.datums.push(ogeom_doc::Datum {
                label: letter,
                items: items_for(id),
            });
        }

        // Datum targets: the pads a datum is actually established at. The
        // target's identifier is the letter's number (`A1` is target 1 of
        // datum A), and its placement and size come through the shape
        // representation the feature is associated with.
        let mut targets = self.ids_with("PLACED_DATUM_TARGET_FEATURE");
        targets.sort_unstable();
        for id in targets {
            if let Some(target) = self.datum_target(id, &items_for) {
                pmi.targets.push(target);
            }
        }

        // Presentation: what a viewer draws. A callout holds tessellated
        // annotation occurrences, each an indexed set of polylines over a
        // coordinates list; an annotation plane says which plane they are
        // drawn in and which callouts it holds; and a model item association
        // says which semantic annotation a callout is the picture of.
        let (callouts, callout_index) = self.callouts(&annotation_ids, &aspect_items, &parts_of);
        pmi.callouts = callouts;
        self.callout_index = callout_index;
        pmi
    }

    /// Saved views: every *named* draughting model with a camera is one;
    /// the unnamed one is the annotation-plane container this writer emits
    /// itself. The camera gives the frame and the volume; the callout items
    /// give the subset. Each view is decoded on its own: one that cannot be
    /// is skipped with a warning, and the rest of the file still reads.
    pub(super) fn read_views(&mut self, document: &mut ogeom_doc::Document) {
        let mut models = self.ids_with("DRAUGHTING_MODEL");
        models.sort_unstable();
        for id in models {
            match self.saved_view(id) {
                Ok(Some((view, Some(volume)))) => {
                    document.add_view_with_volume(view, volume);
                }
                Ok(Some((view, None))) => {
                    document.add_view(view);
                }
                Ok(None) => {}
                Err(e) => self
                    .report
                    .warnings
                    .push(format!("#{id}: a saved view is not read: {e}")),
            }
        }
    }

    /// One draughting model as a saved view, `None` when it is no view.
    fn saved_view(
        &mut self,
        id: u64,
    ) -> OgeomResult<Option<(ogeom_doc::View, Option<ogeom_doc::ViewVolume>)>> {
        let model = self.instance(id)?;
        let name = match attribute(model, REPRESENTATION_NAME) {
            Some(Arg::Str(text)) if !text.is_empty() => text.clone(),
            _ => return Ok(None),
        };
        let items = attribute(model, REPRESENTATION_ITEMS)
            .and_then(Arg::list)
            .unwrap_or(&[]);
        let mut camera = None;
        let mut callouts = Vec::new();
        for item in items {
            let Some(item) = item.reference() else {
                continue;
            };
            let instance = match self.instance(item) {
                Ok(instance) => instance,
                Err(e) => {
                    let why = self.unread(item, &e);
                    self.report.warnings.push(format!(
                        "#{id}: DRAUGHTING_MODEL '{name}' names #{item}, {why}"
                    ));
                    continue;
                }
            };
            // The camera is an item of the model, or the origin of a map
            // a mapped item of the model places. Each further camera is
            // held to the first, so a run of places each within the
            // tolerance of the last cannot drift.
            let found = if is_camera(instance) {
                Some((item, Frame::WORLD, self.listing(item)))
            } else {
                self.mapped_camera(id, &name, item)
            };
            if let Some(found) = found {
                match &camera {
                    None => camera = Some(found),
                    Some(first)
                        if !same_camera((first.0, first.1), (found.0, found.1), self.tol) =>
                    {
                        ogeom_bail!(Construction, "DRAUGHTING_MODEL '{name}' holds two cameras");
                    }
                    Some(_) => {}
                }
                continue;
            }
            if let Some(&index) = self.callout_index.get(&item) {
                callouts.push(index);
            }
        }
        let Some((camera, target, reps)) = camera else {
            return Ok(None);
        };
        // The camera, its volume and its clipping are in the units of the
        // representations holding the camera.
        let scale = match self.held_scale(&reps, UnitKind::Length) {
            Ok(scale) => scale,
            Err(why) => ogeom_bail!(Construction, "its camera #{camera} has no one unit: {why}"),
        };
        let (mut frame, volume, mut clipping) =
            self.at_length_scale(scale, |reader| reader.camera(camera, &name))?;
        // The volume is stated in the camera's own frame and moves with
        // it; the section plane is stated where the camera is, and moves
        // with it too. A target within the tolerance of the world's frame
        // moves nothing.
        if !target.is_equal(&Frame::WORLD, self.tol) {
            frame = carried(&target, &frame, self.tol)?;
            clipping = clipping
                .map(|plane| carried(&target, &plane.frame(), self.tol).map(Plane::new))
                .transpose()?;
        }
        if let Some(volume) = &volume {
            crate::view_volume::validate_view_volume(volume, &name, self.tol)?;
        }
        let view = ogeom_doc::View {
            name,
            frame,
            clipping,
            callouts,
        };
        Ok(Some((view, volume)))
    }

    /// The camera mapped item `item` of draughting model `model` places,
    /// with the placement its target carries the camera to, the world's
    /// own for a camera image, and the representations whose units the
    /// camera is in: those listing it, or else the one mapped. `None` when
    /// the item maps no camera.
    ///
    /// The target is read in the units of the representations holding the
    /// item; one they do not agree on, or an operator between units that
    /// differ from the camera's, leaves the camera out with a warning.
    ///
    /// A camera image's target is the box it is shown in, which moves
    /// nothing. A mapping this cannot follow (a missing source, origin or
    /// target, a target of another kind, or a usage mapping the model into
    /// itself) leaves the camera out with a warning naming the item. Only
    /// a camera image or a mapping through a camera usage is known to map
    /// a camera: any other mapped item is a symbol, warned of only where it
    /// names an entity the file lacks.
    fn mapped_camera(
        &mut self,
        model: u64,
        name: &str,
        item: u64,
    ) -> Option<(u64, Frame, Vec<u64>)> {
        let instance = self.instance(item).ok()?;
        if !is_mapped_item(instance) {
            return None;
        }
        let image = ["CAMERA_IMAGE", "CAMERA_IMAGE_3D_WITH_SCALE"]
            .iter()
            .any(|k| instance.part(k).is_some());
        let target = attribute(instance, MAPPING_TARGET).and_then(Arg::reference);
        let Some(source) = attribute(instance, MAPPING_SOURCE).and_then(Arg::reference) else {
            return self.unfollowed(image, item, name, "names no mapping source");
        };
        let map = match self.instance(source) {
            Ok(map) => map,
            Err(e) => {
                let why = format!(
                    "names mapping source #{source}, {}",
                    self.unread(source, &e)
                );
                return self.unfollowed(image, item, name, &why);
            }
        };
        let usage = map.part("CAMERA_USAGE").is_some();
        if map.part("REPRESENTATION_MAP").is_none() && !usage {
            if !image {
                return None;
            }
            let why = format!(
                "names mapping source #{source}, a {}, which is no camera usage",
                map.keyword()
            );
            return self.mapping_skipped(item, name, &why);
        }
        let camera_mapping = image || usage;
        let represented = attribute(map, MAPPED_REPRESENTATION).and_then(Arg::reference);
        let Some(origin) = attribute(map, MAPPING_ORIGIN).and_then(Arg::reference) else {
            if !camera_mapping {
                return None;
            }
            let why = format!("maps through #{source}, which names no origin");
            return self.mapping_skipped(item, name, &why);
        };
        let camera = match self.instance(origin) {
            Ok(camera) => camera,
            Err(e) => {
                let why = format!("maps origin #{origin}, {}", self.unread(origin, &e));
                return self.unfollowed(camera_mapping, item, name, &why);
            }
        };
        if !is_camera(camera) {
            if !camera_mapping {
                return None;
            }
            let why = format!(
                "maps origin #{origin}, a {}, which is no 3D camera",
                camera.keyword()
            );
            return self.mapping_skipped(item, name, &why);
        }
        if represented.is_some_and(|r| self.maps_into(r, model)) {
            return self.mapping_skipped(
                item,
                name,
                &format!("maps its camera through #{source} into the view's own model"),
            );
        }
        let Some(target) = target else {
            return self.mapping_skipped(item, name, "names no mapping target");
        };
        let mut camera_reps = self.listing(origin);
        if camera_reps.is_empty() {
            camera_reps.extend(represented);
        }
        let holders = self.listing(item);
        let scale = match self.held_scale(&holders, UnitKind::Length) {
            Ok(scale) => scale,
            Err(why) => {
                return self.mapping_skipped(item, name, &format!("has no one unit: {why}"));
            }
        };
        let placed = match self.instance(target) {
            Ok(placed) => placed,
            Err(e) => {
                let why = format!(
                    "names mapping target #{target}, {}",
                    self.unread(target, &e)
                );
                return self.mapping_skipped(item, name, &why);
            }
        };
        let kind = placed.keyword().to_owned();
        // CAMERA_IMAGE WR1: an image is shown in a planar box.
        if image {
            if placed.part("PLANAR_BOX").is_none() {
                return self.mapping_skipped(
                    item,
                    name,
                    &format!(
                        "shows its camera in #{target}, a {kind}, where an image needs a PLANAR_BOX"
                    ),
                );
            }
            return match self.at_length_scale(scale, |reader| reader.image_box(target)) {
                Ok(()) => Some((origin, Frame::WORLD, camera_reps)),
                Err(e) => self.mapping_skipped(
                    item,
                    name,
                    &format!("shows its camera in PLANAR_BOX #{target}, which is not read: {e}"),
                ),
            };
        }
        if placed.part("AXIS2_PLACEMENT_3D").is_some() {
            return match self.at_length_scale(scale, |reader| reader.frame(target)) {
                Ok(frame) => Some((origin, frame, camera_reps)),
                Err(e) => self.mapping_skipped(item, name, &e.to_string()),
            };
        }
        // An operator carries the camera as a placement does where it is a
        // motion; a view holds no mirrored or scaled camera.
        if placed
            .part("CARTESIAN_TRANSFORMATION_OPERATOR_3D")
            .is_some()
        {
            // Whether an operator's origin and scale are meant in the
            // camera's units or the item's the standard does not say.
            match self.held_scale(&camera_reps, UnitKind::Length) {
                Ok(own) if same_scale(own, scale) => {}
                Ok(own) => {
                    let why = format!(
                        "maps its camera, in {own} mm per unit, through #{target}, a \
                         transformation operator in {scale} mm per unit; whether its origin \
                         and scale are meant in the one or the other the standard does not say"
                    );
                    return self.mapping_skipped(item, name, &why);
                }
                Err(why) => {
                    let why = format!("maps a camera that has no one unit: {why}");
                    return self.mapping_skipped(item, name, &why);
                }
            }
            let carried = match self
                .at_length_scale(scale, |reader| reader.transformation_operator(target))
            {
                Ok(motion)
                    if !motion.preserves_handedness()
                        || (motion.scale_factor() - 1.0).abs() > 1e-12 =>
                {
                    Err(format!(
                        "maps its camera through #{target}, a transformation operator \
                         that mirrors or scales, which a camera's placement cannot hold"
                    ))
                }
                Ok(motion) => (|| {
                    Frame::new(
                        motion.apply(Point::ORIGIN),
                        motion.apply_direction(Direction::Z, self.tol)?,
                        motion.apply_direction(Direction::X, self.tol)?,
                        self.tol,
                    )
                })()
                .map_err(|e| {
                    format!("maps its camera through #{target}, which does not read: {e}")
                }),
                Err(e) => Err(format!(
                    "maps its camera through #{target}, which does not read: {e}"
                )),
            };
            return match carried {
                Ok(frame) => Some((origin, frame, camera_reps)),
                Err(why) => self.mapping_skipped(item, name, &why),
            };
        }
        self.mapping_skipped(
            item,
            name,
            &format!("maps its camera onto #{target}, a {kind}, which places no camera this reads"),
        )
    }

    /// Check the `PLANAR_BOX` `id` a camera image is shown in: a finite,
    /// positive size and a placement that reads.
    fn image_box(&mut self, id: u64) -> OgeomResult<()> {
        let planar = self.instance(id)?;
        for (axis, at) in [("X", EXTENT_X), ("Y", EXTENT_Y)] {
            let size = attribute(planar, at).and_then(Arg::number);
            if !size.is_some_and(|s| s.is_finite() && s > 0.0) {
                ogeom_bail!(
                    Construction,
                    "#{id}: a PLANAR_BOX without a positive size in {axis}"
                );
            }
        }
        self.box_placement(id, 0.0).map(|_| ())
    }

    /// The placement of the `PLANAR_BOX` `id` in the view plane at height
    /// `z`, and whether the file states it in 3D: an `AXIS2_PLACEMENT_2D`
    /// is a placement in that plane, its location a length, and an
    /// `AXIS2_PLACEMENT_3D` is read as it is.
    fn box_placement(&mut self, id: u64, z: f64) -> OgeomResult<(Frame, bool)> {
        let planar = self.instance(id)?;
        let Some(placement) = attribute(planar, BOX_PLACEMENT).and_then(Arg::reference) else {
            ogeom_bail!(Construction, "#{id}: a PLANAR_BOX without a placement");
        };
        let at = self.instance(placement)?;
        if at.part("AXIS2_PLACEMENT_3D").is_some() {
            return Ok((self.frame(placement)?, true));
        }
        if at.part("AXIS2_PLACEMENT_2D").is_none() {
            ogeom_bail!(
                Construction,
                "#{id}: a PLANAR_BOX placed by #{placement}, a {}",
                at.keyword()
            );
        }
        let Some(location) = attribute(at, PLACEMENT_LOCATION).and_then(Arg::reference) else {
            ogeom_bail!(
                Construction,
                "#{placement}: an AXIS2_PLACEMENT_2D without a location"
            );
        };
        let x = match attribute(at, REF_DIRECTION_2D).and_then(Arg::reference) {
            Some(r) => self.direction2(r)?.vector(),
            None => ogeom_math::Vector2::new(1.0, 0.0),
        };
        let origin = self.point(location)?;
        let frame = Frame::new(
            Point::new(origin.x, origin.y, z),
            Direction::Z,
            Direction::new(Vector::new(x.x, x.y, 0.0), self.tol)?,
            self.tol,
        )?;
        Ok((frame, false))
    }

    /// Why `id` is not read, `error` being what its lookup refused.
    fn unread(&self, id: u64, error: &ogeom_core::OgeomError) -> String {
        if !self.instances.contains(id) {
            "which does not exist".to_owned()
        } else {
            format!("which is not read: {error}")
        }
    }

    /// Leave out mapped item `item` of view `name`, which this cannot
    /// follow for `why`: with the camera warning where the item is known
    /// to map a camera, and as a broken item of the view otherwise.
    fn unfollowed<T>(&mut self, camera: bool, item: u64, name: &str, why: &str) -> Option<T> {
        if camera {
            return self.mapping_skipped(item, name, why);
        }
        self.report.warnings.push(format!(
            "#{item}: a mapped item of view '{name}' is left out: the item {why}"
        ));
        None
    }

    /// Warn that the mapped item `item` of view `name` places no camera
    /// this reads, and why.
    fn mapping_skipped<T>(&mut self, item: u64, name: &str, why: &str) -> Option<T> {
        self.report.warnings.push(format!(
            "#{item}: the mapped camera of view '{name}' is not read: the item {why}"
        ));
        None
    }

    /// Whether representation `from` is `model`, or holds a mapped item
    /// that maps, however deep, a representation that is.
    fn maps_into(&mut self, from: u64, model: u64) -> bool {
        let mut seen = FastSet::default();
        let mut stack = vec![from];
        while let Some(representation) = stack.pop() {
            if representation == model {
                return true;
            }
            if !seen.insert(representation) {
                continue;
            }
            let Ok(instance) = self.instance(representation) else {
                continue;
            };
            for item in attribute(instance, REPRESENTATION_ITEMS)
                .and_then(Arg::list)
                .unwrap_or(&[])
                .iter()
                .filter_map(Arg::reference)
            {
                let Some(source) = self
                    .instance(item)
                    .ok()
                    .filter(|i| is_mapped_item(i))
                    .and_then(|i| attribute(i, MAPPING_SOURCE))
                    .and_then(Arg::reference)
                else {
                    continue;
                };
                if let Some(next) = self
                    .instance(source)
                    .ok()
                    .filter(|map| {
                        map.part("REPRESENTATION_MAP").is_some()
                            || map.part("CAMERA_USAGE").is_some()
                    })
                    .and_then(|map| attribute(map, MAPPED_REPRESENTATION))
                    .and_then(Arg::reference)
                {
                    stack.push(next);
                }
            }
        }
        false
    }

    /// A 3D camera's frame, volume and section plane.
    ///
    /// Clipping this document cannot hold (several planes, a union or
    /// an intersection) is left out with a warning; the view stays.
    #[allow(clippy::type_complexity, reason = "the three things a camera states")]
    fn camera(
        &mut self,
        id: u64,
        name: &str,
    ) -> OgeomResult<(Frame, Option<ogeom_doc::ViewVolume>, Option<Plane>)> {
        let instance = self.instance(id)?;
        if instance.complex && instance.part("CAMERA_MODEL_D3").is_none() {
            ogeom_bail!(
                Construction,
                "#{id}: a complex camera without CAMERA_MODEL_D3"
            );
        }
        let placement = attribute(instance, CAMERA_PLACEMENT);
        let volume = attribute(instance, CAMERA_VOLUME);
        let clipping = instance
            .part("CAMERA_MODEL_D3_MULTI_CLIPPING")
            .and_then(|_| attribute(instance, CAMERA_CLIPPING));
        let Some(Arg::Ref(placement)) = placement else {
            ogeom_bail!(Construction, "#{id}: CAMERA_MODEL_D3 without a placement");
        };
        let frame = self.frame(*placement)?;
        let volume = match volume {
            Some(Arg::Ref(volume)) => Some(self.view_volume(*volume)?),
            // Older files leave the volume unset.
            Some(Arg::Null) => None,
            _ => ogeom_bail!(Construction, "#{id}: CAMERA_MODEL_D3 without a volume"),
        };
        let clipping = match clipping {
            None => None,
            Some(Arg::List(elements)) if !elements.is_empty() => {
                let mut planes = Vec::with_capacity(elements.len());
                for element in elements {
                    let Some(element) = element.reference() else {
                        ogeom_bail!(
                            Construction,
                            "#{id}: a camera clipping that is no reference"
                        );
                    };
                    let clip = self.instance(element)?;
                    if clip.part("PLANE").is_some() {
                        let Some(position) =
                            attribute(clip, PLANE_POSITION).and_then(Arg::reference)
                        else {
                            ogeom_bail!(Construction, "#{element}: a PLANE without a position");
                        };
                        planes.push(position);
                    } else if clip.part("CAMERA_MODEL_D3_MULTI_CLIPPING_UNION").is_none()
                        && clip
                            .part("CAMERA_MODEL_D3_MULTI_CLIPPING_INTERSECTION")
                            .is_none()
                    {
                        ogeom_bail!(
                            Construction,
                            "#{id}: camera clipping #{element} is {}",
                            clip.keyword()
                        );
                    }
                }
                match planes.as_slice() {
                    [only] if elements.len() == 1 => Some(Plane::new(self.frame(*only)?)),
                    _ => {
                        self.report.warnings.push(format!(
                            "#{id}: view '{name}' clips by several planes or a union of \
                             them, where a view holds one plane; it is read without its \
                             clipping"
                        ));
                        None
                    }
                }
            }
            Some(_) => ogeom_bail!(Construction, "#{id}: a camera clipping that is no set"),
        };
        Ok((frame, volume, clipping))
    }

    fn view_volume(&mut self, id: u64) -> OgeomResult<ogeom_doc::ViewVolume> {
        let args = self.args(id, "VIEW_VOLUME")?;
        let window_id = ref_at(args, 8);
        self.args(window_id, "PLANAR_BOX")?;
        let window = self.instance(window_id)?;
        let scale = self.report.scale_mm;
        let length = |value: Option<&Arg>| -> OgeomResult<f64> {
            let Some(value) = value.and_then(Arg::number) else {
                ogeom_bail!(Construction, "#{id}: missing VIEW_VOLUME length");
            };
            Ok(value * scale)
        };
        let flag = |i: usize| -> OgeomResult<bool> {
            match args.get(i) {
                Some(a) if a.is_enum("T") => Ok(true),
                Some(a) if a.is_enum("F") => Ok(false),
                _ => ogeom_bail!(Construction, "#{id}: invalid VIEW_VOLUME clipping flag"),
            }
        };
        let central = match args.first() {
            Some(a) if a.is_enum("CENTRAL") => true,
            Some(a) if a.is_enum("PARALLEL") => false,
            _ => ogeom_bail!(Construction, "#{id}: invalid VIEW_VOLUME projection"),
        };
        let distance = length(args.get(2))?;
        // WR2 states the distance and a 3D window's Z coordinate equal. A
        // writer computing them apart may round them apart: they are one
        // coordinate when they are within the confusion distance.
        let (placement, spatial) = self.box_placement(window_id, distance)?;
        if spatial && (distance - placement.origin().z).abs() > self.tol.confusion() {
            ogeom_bail!(
                Construction,
                "#{id}: VIEW_VOLUME distance {distance} differs from its PLANAR_BOX Z {}",
                placement.origin().z
            );
        }
        Ok(ogeom_doc::ViewVolume {
            central,
            projection_point: self.point(ref_at(args, 1))?,
            window: placement,
            width: length(attribute(window, EXTENT_X))?,
            height: length(attribute(window, EXTENT_Y))?,
            front: length(args.get(3))?,
            back: length(args.get(5))?,
            clip_front: flag(4)?,
            clip_back: flag(6)?,
            clip_sides: flag(7)?,
        })
    }

    /// One placed datum target: which datum, which number, where and how big.
    /// A target any part of which does not read (its identifier, its datum,
    /// a property entity on the way to its placement and sizes, or a size)
    /// is left out with a warning naming it and what did not read. An
    /// identifier that ends in no number is read as target 1, with a
    /// warning; one that starts with no letter takes its datum's.
    fn datum_target(
        &mut self,
        id: u64,
        items_for: &dyn Fn(u64) -> Vec<ogeom_topo::TShapeId>,
    ) -> Option<ogeom_doc::DatumTarget> {
        match self.datum_target_read(id, items_for) {
            Ok(target) => Some(target),
            Err(why) => {
                self.report
                    .warnings
                    .push(format!("#{id}: a datum target is left out, {why}"));
                None
            }
        }
    }

    /// [`Self::datum_target`], or why it is left out.
    fn datum_target_read(
        &mut self,
        id: u64,
        items_for: &dyn Fn(u64) -> Vec<ogeom_topo::TShapeId>,
    ) -> Result<ogeom_doc::DatumTarget, String> {
        let (target_id, description) = {
            let instance = self
                .instance(id)
                .map_err(|e| format!("it is not read: {e}"))?;
            let Some(args) = instance.part("PLACED_DATUM_TARGET_FEATURE") else {
                return Err(format!("it is a {}", instance.keyword()));
            };
            let target = match args.get(4) {
                Some(Arg::Str(s)) if !s.is_empty() => s.clone(),
                _ => return Err("it states no target identifier".to_owned()),
            };
            let description = match args.get(1) {
                Some(Arg::Str(s)) => s.to_ascii_lowercase(),
                _ => String::new(),
            };
            (target, description)
        };
        // `A1`: the letter is the datum, the digits its number.
        let split = target_id
            .find(|c: char| c.is_ascii_digit())
            .unwrap_or(target_id.len());
        let (letter, number) = target_id.split_at(split);
        // The document holds a target's number only: one the identifier
        // does not end in is read as target 1, with a warning.
        let index = match number.parse::<u32>() {
            Ok(index) => index,
            Err(_) => {
                self.report.warnings.push(format!(
                    "#{id}: datum target '{target_id}' ends in no target number; it is \
                     read as target 1"
                ));
                1
            }
        };
        let datum = if letter.is_empty() {
            match self.target_datum(id) {
                Some(letter) => letter,
                None => return Err("no datum it is a target of reads".to_owned()),
            }
        } else {
            letter.to_owned()
        };

        // The target's placement and size live in a shape representation the
        // target's own property definition names: the placement in that
        // representation's units, each size in the unit it names. Both hops
        // go through the indexes rather than a scan of every entity per
        // property *per target*.
        self.ensure_property_indexes();
        let mut frame = None;
        let mut lengths: Vec<f64> = Vec::new();
        let properties: Vec<u64> = self
            .properties_of_definition
            .as_ref()
            .and_then(|m| m.get(&id).cloned())
            .unwrap_or_default();
        for property in properties {
            let sdrs: Vec<u64> = self
                .sdrs_of_property
                .as_ref()
                .and_then(|m| m.get(&property).cloned())
                .unwrap_or_default();
            for sdr in sdrs {
                let args = self
                    .args(sdr, "SHAPE_DEFINITION_REPRESENTATION")
                    .map_err(|e| format!("its property #{sdr} is not read: {e}"))?;
                let Some(rep) = args.get(1).and_then(Arg::reference) else {
                    return Err(format!("its property #{sdr} names no representation"));
                };
                let Some(items) = self.representation_items(rep) else {
                    return Err(format!(
                        "its property #{sdr} names #{rep}, which is no representation this reads"
                    ));
                };
                for item in items {
                    let keyword = match self.instance(item) {
                        Ok(instance) => instance.keyword().to_owned(),
                        Err(e) => {
                            let why = self.unread(item, &e);
                            return Err(format!("its representation #{rep} names #{item}, {why}"));
                        }
                    };
                    match keyword.as_str() {
                        "AXIS2_PLACEMENT_3D" => {
                            // In the units of the representations holding
                            // it, which must agree.
                            let reps = self.listing(item);
                            let scale =
                                self.held_scale(&reps, UnitKind::Length).map_err(|why| {
                                    format!("its placement #{item} has no one unit: {why}")
                                })?;
                            match self.at_length_scale(scale, |reader| reader.frame(item)) {
                                Ok(found) => frame = Some(found),
                                Err(e) => return Err(format!("its placement is not read: {e}")),
                            }
                        }
                        "LENGTH_MEASURE_WITH_UNIT" | "MEASURE_REPRESENTATION_ITEM" => {
                            match self.length_value(item) {
                                Ok(Some(value)) => lengths.push(value),
                                Ok(None) => {
                                    return Err(format!(
                                        "its size #{item} is no length that reads"
                                    ));
                                }
                                Err(why) => return Err(format!("its size #{item} {why}")),
                            }
                        }
                        _ => {}
                    }
                }
            }
        }

        // What the target *is* follows from the description the file gives
        // and how many sizes it carries: an area needs two, a circle one, a
        // line one, a point none.
        let kind = if description.contains("circle") || description.contains("circular") {
            ogeom_doc::DatumTargetKind::Circle {
                diameter: lengths.first().copied().unwrap_or(0.0),
            }
        } else if description.contains("rectangle") || lengths.len() >= 2 {
            ogeom_doc::DatumTargetKind::Rectangle {
                length: lengths.first().copied().unwrap_or(0.0),
                width: lengths.get(1).copied().unwrap_or(0.0),
            }
        } else if description.contains("line") || lengths.len() == 1 {
            ogeom_doc::DatumTargetKind::Line {
                length: lengths.first().copied().unwrap_or(0.0),
            }
        } else {
            ogeom_doc::DatumTargetKind::Point
        };
        let Some(frame) = frame else {
            return Err("it states no placement".to_owned());
        };
        Ok(ogeom_doc::DatumTarget {
            datum,
            index,
            kind,
            at: frame.origin(),
            frame: Some(frame),
            items: items_for(id),
        })
    }

    /// The letter of the datum target `id` is a target of: the datum a
    /// shape aspect relationship relates it to, either way round, the
    /// lowest-numbered first, or else one its own attributes reach.
    fn target_datum(&mut self, id: u64) -> Option<String> {
        let mut relationships = self.ids_with("SHAPE_ASPECT_RELATIONSHIP");
        relationships.sort_unstable();
        for relationship in relationships {
            let Ok(args) = self.args(relationship, "SHAPE_ASPECT_RELATIONSHIP") else {
                continue;
            };
            let other = match (
                args.get(2).and_then(Arg::reference),
                args.get(3).and_then(Arg::reference),
            ) {
                (Some(a), Some(b)) if a == id => b,
                (Some(a), Some(b)) if b == id => a,
                _ => continue,
            };
            let is_datum = self
                .instances
                .unchecked(other)
                .is_some_and(|i| i.part("DATUM").is_some());
            if is_datum && let Some(letter) = self.datum_letter(other, 0) {
                return Some(letter);
            }
        }
        self.datum_letter(id, 0)
    }

    /// The drawn annotations: callouts, their polylines, their planes, and
    /// which semantic annotation each one draws.
    fn callouts(
        &mut self,
        annotation_ids: &FastMap<u64, ogeom_doc::Annotated>,
        aspect_items: &FastMap<u64, Vec<ogeom_topo::TShapeId>>,
        parts_of: &FastMap<u64, Vec<u64>>,
    ) -> (Vec<ogeom_doc::Callout>, FastMap<u64, usize>) {
        // Which callout each annotation plane holds, and the plane's frame,
        // read in the units of the representations holding the plane. A
        // callout is in the units of the representations holding it, its
        // occurrences or a plane it is drawn in.
        let mut plane_of: FastMap<u64, Frame> = FastMap::default();
        let mut holders: FastMap<u64, Vec<u64>> = FastMap::default();
        let mut planes = self.ids_with("ANNOTATION_PLANE");
        planes.sort_unstable();
        for id in planes {
            let Ok(annotation_plane) = self.instance(id) else {
                continue;
            };
            let callouts: Vec<u64> = attribute(annotation_plane, ANNOTATION_PLANE_ELEMENTS)
                .and_then(Arg::list)
                .unwrap_or(&[])
                .iter()
                .filter_map(Arg::reference)
                .collect();
            let reps = self.listing(id);
            for &callout in &callouts {
                holders.entry(callout).or_default().extend(&reps);
            }
            let Some(placement) = attribute(annotation_plane, STYLED_ITEM_ITEM)
                .and_then(Arg::reference)
                .and_then(|plane| {
                    let plane = self.instance(plane).ok()?;
                    plane.part("PLANE")?;
                    attribute(plane, PLANE_POSITION).and_then(Arg::reference)
                })
            else {
                continue;
            };
            let scale = match self.held_scale(&reps, UnitKind::Length) {
                Ok(scale) => scale,
                Err(why) => {
                    self.report.warnings.push(format!(
                        "#{id}: an annotation plane is left out, and its callouts are read \
                         without it: {why}"
                    ));
                    continue;
                }
            };
            let Ok(frame) = self.at_length_scale(scale, |reader| reader.frame(placement)) else {
                continue;
            };
            for callout in callouts {
                plane_of.insert(callout, frame);
            }
        }

        // Which semantic annotation each callout draws. The association names
        // the annotation's own STEP id, so the link is made by matching that
        // against the ids the semantic pass already resolved.
        // A callout may be associated more than once (once with the shape
        // aspect the annotation is *about*, once with the annotation itself),
        // so every association is kept and the first that resolves to a
        // semantic annotation is the answer.
        let mut draws: FastMap<u64, Vec<u64>> = FastMap::default();
        let mut associations = self.ids_with("DRAUGHTING_MODEL_ITEM_ASSOCIATION");
        associations.sort_unstable();
        for id in associations {
            let Ok(args) = self.args(id, "DRAUGHTING_MODEL_ITEM_ASSOCIATION") else {
                continue;
            };
            if let (Some(definition), Some(item)) = (
                args.get(2).and_then(Arg::reference),
                args.get(4).and_then(Arg::reference),
            ) {
                draws.entry(item).or_default().push(definition);
            }
        }

        let mut out = Vec::new();
        let mut index_of: FastMap<u64, usize> = FastMap::default();
        let mut callouts = self.ids_with("DRAUGHTING_CALLOUT");
        callouts.sort_unstable();
        for id in callouts {
            let Ok(args) = self.args(id, "DRAUGHTING_CALLOUT") else {
                continue;
            };
            let name = match args.first() {
                Some(Arg::Str(s)) => s.clone(),
                _ => String::new(),
            };
            let occurrences: Vec<u64> = args
                .get(1)
                .and_then(Arg::list)
                .unwrap_or(&[])
                .iter()
                .filter_map(Arg::reference)
                .collect();
            let mut reps = self.listing(id);
            reps.extend(holders.get(&id).into_iter().flatten());
            for &occurrence in &occurrences {
                reps.extend(self.listing(occurrence));
            }
            reps.sort_unstable();
            reps.dedup();
            let scale = match self.held_scale(&reps, UnitKind::Length) {
                Ok(scale) => scale,
                Err(why) => {
                    self.report.warnings.push(format!(
                        "#{id}: DRAUGHTING_CALLOUT '{name}' is left out: {why}"
                    ));
                    continue;
                }
            };
            let mut polylines = Vec::new();
            let mut text: Option<String> = None;
            for occurrence in occurrences {
                if let Some(words) = self.annotation_text(occurrence) {
                    text.get_or_insert(words);
                    continue;
                }
                polylines.extend(
                    self.at_length_scale(scale, |reader| reader.annotation_polylines(occurrence)),
                );
            }
            if polylines.is_empty() && text.is_none() {
                self.report.warnings.push(format!(
                    "#{id}: DRAUGHTING_CALLOUT '{name}' draws no strokes or text this reads; \
                     it is left out"
                ));
                continue;
            }
            index_of.insert(id, out.len());
            let definitions = draws.get(&id).cloned().unwrap_or_default();
            let annotates = definitions
                .iter()
                .find_map(|d| annotation_ids.get(d).copied());
            // A note draws no semantic annotation; what it is about is the
            // shape aspect it is associated with, and the aspects that
            // aspect is made of, followed from relating to related only.
            let mut items: Vec<ogeom_topo::TShapeId> = Vec::new();
            if annotates.is_none() {
                let mut seen: FastSet<u64> = FastSet::default();
                let mut stack: Vec<u64> = definitions.clone();
                while let Some(aspect) = stack.pop() {
                    if !seen.insert(aspect) {
                        continue;
                    }
                    for &node in aspect_items.get(&aspect).into_iter().flatten() {
                        if !items.contains(&node) {
                            items.push(node);
                        }
                    }
                    stack.extend(parts_of.get(&aspect).into_iter().flatten());
                }
            }
            out.push(ogeom_doc::Callout {
                name,
                plane: plane_of.get(&id).copied(),
                polylines,
                annotates,
                items,
                text,
            });
        }
        (out, index_of)
    }

    /// The words an annotation text occurrence carries: its text literal's.
    fn annotation_text(&mut self, occurrence: u64) -> Option<String> {
        let literal = {
            let instance = self.instance(occurrence).ok()?;
            instance.part("ANNOTATION_TEXT_OCCURRENCE")?;
            attribute(instance, STYLED_ITEM_ITEM).and_then(Arg::reference)?
        };
        let args = self.args(literal, "TEXT_LITERAL").ok()?;
        match args.get(1) {
            Some(Arg::Str(words)) => Some(words.clone()),
            _ => None,
        }
    }

    /// The polylines one annotation occurrence draws.
    ///
    /// A tessellated occurrence names a curve set, which names a coordinates
    /// list and gives each polyline as *one-based* indices into it. That is
    /// the whole of the drawn geometry, and it is read as it is written
    /// rather than resampled.
    fn annotation_polylines(&mut self, occurrence: u64) -> Vec<Vec<Point>> {
        let item = {
            let Ok(instance) = self.instance(occurrence) else {
                return Vec::new();
            };
            let occurs = [
                "TESSELLATED_ANNOTATION_OCCURRENCE",
                "ANNOTATION_OCCURRENCE",
                "STYLED_ITEM",
            ]
            .iter()
            .any(|k| instance.part(k).is_some());
            match attribute(instance, STYLED_ITEM_ITEM)
                .filter(|_| occurs)
                .and_then(Arg::reference)
            {
                Some(item) => item,
                None => return Vec::new(),
            }
        };
        self.tessellated_polylines(item, 0)
    }

    /// The polylines a tessellated item holds, however deep it nests them.
    ///
    /// The drawn geometry of one annotation is a *set*: a frame's box, its
    /// leader, its text strokes, each its own curve set over its own
    /// coordinates list, gathered under one item, which may itself be
    /// repositioned by a placement, and that placement is applied here rather
    /// than left for a consumer to discover.
    fn tessellated_polylines(&mut self, item: u64, depth: usize) -> Vec<Vec<Point>> {
        if depth > 4 {
            return Vec::new();
        }
        let (children, curve_set, placement) = {
            let Ok(instance) = self.instance(item) else {
                return Vec::new();
            };
            let children: Vec<u64> = instance
                .part("TESSELLATED_GEOMETRIC_SET")
                .and_then(|args| args.last().and_then(Arg::list))
                .map(|list| list.iter().filter_map(Arg::reference).collect())
                .unwrap_or_default();
            let curve_set = instance.part("TESSELLATED_CURVE_SET").map(|_| {
                (
                    attribute(instance, CURVE_SET_COORDINATES).and_then(Arg::reference),
                    attribute(instance, CURVE_SET_STRIPS)
                        .and_then(Arg::list)
                        .unwrap_or(&[]),
                )
            });
            let placement = instance
                .part("REPOSITIONED_TESSELLATED_ITEM")
                .and_then(|_| attribute(instance, REPOSITIONED_LOCATION))
                .and_then(Arg::reference);
            (children, curve_set, placement)
        };

        let mut out = Vec::new();
        for child in children {
            out.extend(self.tessellated_polylines(child, depth + 1));
        }
        if let Some((Some(list), strips)) = curve_set {
            let points = self.coordinates_list(list);
            for line in strips {
                let Some(indices) = line.list() else { continue };
                let mut polyline = Vec::with_capacity(indices.len());
                for index in indices {
                    // One-based, as the format states them.
                    let Some(k) = index.number() else { continue };
                    #[expect(
                        clippy::cast_possible_truncation,
                        clippy::cast_sign_loss,
                        reason = "an index into a list the file itself sized"
                    )]
                    let k = k as usize;
                    if k >= 1 && k <= points.len() {
                        polyline.push(points[k - 1]);
                    }
                }
                if polyline.len() >= 2 {
                    out.push(polyline);
                }
            }
        }
        if let Some(placement) = placement
            && let Ok(frame) = self.frame(placement)
        {
            for polyline in &mut out {
                for p in polyline.iter_mut() {
                    *p = frame.to_world(*p);
                }
            }
        }
        out
    }

    /// A `COORDINATES_LIST`'s points, in millimetres at the scale in force.
    fn coordinates_list(&mut self, id: u64) -> Vec<Point> {
        let Ok(args) = self.args(id, "COORDINATES_LIST") else {
            return Vec::new();
        };
        let scale = self.report.scale_mm;
        args.get(2)
            .and_then(Arg::list)
            .unwrap_or(&[])
            .iter()
            .filter_map(|entry| {
                let coords = entry.list()?;
                let value = |i: usize| coords.get(i).and_then(Arg::number).unwrap_or(0.0) * scale;
                Some(Point::new(value(0), value(1), value(2)))
            })
            .collect()
    }

    /// Every instance id carrying a part with this keyword.
    pub(super) fn ids_with(&self, keyword: &str) -> Vec<u64> {
        self.instances
            .iter()
            .filter(|(_, inst)| inst.part(keyword).is_some())
            .map(|(id, _)| id)
            .collect()
    }

    /// One pass over the exchange builds both property-chain indexes:
    /// definition → its `PROPERTY_DEFINITION`s (by the definition argument),
    /// property → its `SHAPE_DEFINITION_REPRESENTATION`s (by the definition
    /// they represent). Ascending ids inside each list, so a lookup visits
    /// candidates in file order, lowest id first.
    fn ensure_property_indexes(&mut self) {
        if self.properties_of_definition.is_some() {
            return;
        }
        let mut properties: FastMap<u64, Vec<u64>> = FastMap::default();
        let mut sdrs: FastMap<u64, Vec<u64>> = FastMap::default();
        let instances = self.instances;
        for (id, instance) in instances.iter() {
            // An instance listing an entity twice states two of what it
            // relates; it is left out of the index, with a warning where it
            // is one the index holds.
            if instance.repeats {
                if ["PROPERTY_DEFINITION", "SHAPE_DEFINITION_REPRESENTATION"]
                    .iter()
                    .any(|k| instance.part(k).is_some())
                    && let Err(e) = self.lookup(id)
                {
                    self.report.warnings.push(format!("{e}; it is not read"));
                }
                continue;
            }
            if let Some(args) = instance.part("PROPERTY_DEFINITION") {
                // Read for the index is read: the skipped table should not
                // claim the reader never looked.
                self.visited.mark(id);
                if let Some(definition) = args.get(2).and_then(Arg::reference) {
                    properties.entry(definition).or_default().push(id);
                }
            }
            if let Some(args) = instance.part("SHAPE_DEFINITION_REPRESENTATION") {
                self.visited.mark(id);
                if let Some(property) = args.first().and_then(Arg::reference) {
                    sdrs.entry(property).or_default().push(id);
                }
            }
        }
        for list in properties.values_mut().chain(sdrs.values_mut()) {
            list.sort_unstable();
        }
        self.properties_of_definition = Some(properties);
        self.sdrs_of_property = Some(sdrs);
    }

    /// A measure item's value and kind, in millimetres or radians as the
    /// unit it names states; `Ok(None)` where it is no measure.
    ///
    /// # Errors
    ///
    /// Why its unit gives no scale, as [`Self::measure_scale`] says.
    fn measure_value(&mut self, id: u64) -> Result<Option<(f64, ogeom_doc::MeasureKind)>, String> {
        let Some(args) = self
            .instance(id)
            .ok()
            .and_then(|instance| instance.part("MEASURE_WITH_UNIT"))
        else {
            return Ok(None);
        };
        let Some(Arg::Typed(typed)) = args.first() else {
            return Ok(None);
        };
        let Some(value) = typed.1.first().and_then(Arg::number) else {
            return Ok(None);
        };
        let (kind, unit) = if typed.0.contains("ANGLE") {
            (ogeom_doc::MeasureKind::Angle, UnitKind::Angle)
        } else {
            (ogeom_doc::MeasureKind::Length, UnitKind::Length)
        };
        Ok(Some((value * self.measure_scale(args.get(1), unit)?, kind)))
    }

    /// A dimensional characteristic's name, kind and aspects.
    ///
    /// Sizes apply to one feature; locations (linear or angular) run
    /// between two. `ANGULAR_SIZE` and `ANGULAR_LOCATION` are the same
    /// shapes with an extra angle-selection argument at the end.
    fn dimension_shape(&mut self, dim: u64) -> (String, bool, Vec<u64>) {
        let size = {
            let Ok(instance) = self.instance(dim) else {
                return (String::new(), false, Vec::new());
            };
            instance
                .part("DIMENSIONAL_SIZE")
                .or_else(|| instance.part("ANGULAR_SIZE"))
        };
        if let Some(args) = size {
            let name = match args.get(1) {
                Some(Arg::Str(s)) => s.clone(),
                _ => String::new(),
            };
            let aspects = args.first().and_then(Arg::reference).into_iter().collect();
            return (name, false, aspects);
        }
        let location = {
            let Ok(instance) = self.instance(dim) else {
                return (String::new(), false, Vec::new());
            };
            instance
                .part("DIMENSIONAL_LOCATION")
                .or_else(|| instance.part("ANGULAR_LOCATION"))
        };
        if let Some(args) = location {
            let name = match args.first() {
                Some(Arg::Str(s)) => s.clone(),
                _ => String::new(),
            };
            let aspects = [args.get(2), args.get(3)]
                .into_iter()
                .flatten()
                .filter_map(Arg::reference)
                .collect();
            return (name, true, aspects);
        }
        (String::new(), false, Vec::new())
    }

    /// The references of a datum system, primary first: each compartment's
    /// datum (a common datum's letters hyphen-joined) and its modifiers.
    /// `None` when `id` is no datum system, or names a datum no letter
    /// resolves, the caller then reading it as a plain reference.
    fn datum_system(&mut self, id: u64) -> Option<Vec<ogeom_doc::DatumReference>> {
        let compartments: Vec<u64> = {
            let instance = self.instance(id).ok()?;
            instance
                .part("DATUM_SYSTEM")?
                .get(4)
                .and_then(Arg::list)?
                .iter()
                .filter_map(Arg::reference)
                .collect()
        };
        let mut out = Vec::with_capacity(compartments.len());
        for compartment in compartments {
            let args = self.args(compartment, "DATUM_REFERENCE_COMPARTMENT").ok()?;
            let label = match args.get(4)? {
                Arg::Ref(base) => self.datum_letter(*base, 0)?,
                Arg::List(elements) => self.common_datum(elements)?,
                // The typed list is written with its own parentheses,
                // `COMMON_DATUM_LIST((#a,#b))`, or with the list's
                // elements as the typed value's arguments.
                Arg::Typed(t) if t.0 == "COMMON_DATUM_LIST" => {
                    let elements = match t.1.as_slice() {
                        [Arg::List(elements)] => elements.as_slice(),
                        elements => elements,
                    };
                    self.common_datum(elements)?
                }
                _ => return None,
            };
            let mut modifiers = Vec::new();
            for modifier in args.get(5).and_then(Arg::list).unwrap_or(&[]) {
                match modifier {
                    Arg::Typed(typed) => {
                        if let Some(Arg::Enum(word)) = typed.1.first() {
                            modifiers.push(ogeom_doc::DatumModifier::Simple(word.to_lowercase()));
                        }
                    }
                    Arg::Enum(word) => {
                        modifiers.push(ogeom_doc::DatumModifier::Simple(word.to_lowercase()));
                    }
                    Arg::Ref(valued) => {
                        if let Some(modifier) = self.datum_modifier_with_value(*valued) {
                            modifiers.push(modifier);
                        }
                    }
                    _ => {}
                }
            }
            out.push(ogeom_doc::DatumReference { label, modifiers });
        }
        Some(out)
    }

    /// A common datum's letters, hyphen-joined: one element per
    /// constituent, each naming its datum as a compartment does.
    fn common_datum(&mut self, elements: &[Arg]) -> Option<String> {
        let mut letters = Vec::with_capacity(elements.len());
        for element in elements {
            let element = element.reference()?;
            let datum = match self.args(element, "DATUM_REFERENCE_ELEMENT") {
                Ok(args) => args.get(4).and_then(Arg::reference)?,
                Err(_) => element,
            };
            letters.push(self.datum_letter(datum, 0)?);
        }
        (!letters.is_empty()).then(|| letters.join("-"))
    }

    /// A `DATUM_REFERENCE_MODIFIER_WITH_VALUE`: its kind and its length.
    fn datum_modifier_with_value(&mut self, id: u64) -> Option<ogeom_doc::DatumModifier> {
        let args = self.args(id, "DATUM_REFERENCE_MODIFIER_WITH_VALUE").ok()?;
        let kind = match args.first()? {
            Arg::Enum(word) => ogeom_doc::DatumModifierKind::from_word(word)?,
            _ => return None,
        };
        let measure = args.get(1)?.reference()?;
        match self.length_value(measure) {
            Ok(value) => Some(ogeom_doc::DatumModifier::WithValue {
                kind,
                value: value?,
            }),
            Err(why) => {
                self.report.warnings.push(format!(
                    "#{id}: a datum modifier is left out: its value #{measure} {why}"
                ));
                None
            }
        }
    }

    /// A length measure with unit, in millimetres as the unit it names
    /// states, whether written as the complex measure item, as the plain
    /// entity or as a plain measure item; `Ok(None)` where it states no
    /// length.
    ///
    /// # Errors
    ///
    /// Why its unit gives no scale, as [`Self::measure_scale`] says.
    fn length_value(&mut self, id: u64) -> Result<Option<f64>, String> {
        let Ok(instance) = self.instance(id) else {
            return Ok(None);
        };
        // A complex instance holds the measure in its `MEASURE_WITH_UNIT`
        // part; written alone, the plain entity lists the measure's value
        // and unit as its own, and a measure item its name before them.
        let args = if let Some(args) = instance.part("MEASURE_WITH_UNIT") {
            args
        } else if instance.complex {
            return Ok(None);
        } else if let Some(args) = instance.part("LENGTH_MEASURE_WITH_UNIT") {
            args
        } else {
            match instance
                .part("MEASURE_REPRESENTATION_ITEM")
                .and_then(|args| args.get(1..))
            {
                Some(args) => args,
                None => return Ok(None),
            }
        };
        match args.first() {
            Some(Arg::Typed(typed)) if typed.0.ends_with("LENGTH_MEASURE") => {
                let Some(value) = typed.1.first().and_then(Arg::number) else {
                    return Ok(None);
                };
                Ok(Some(
                    value * self.measure_scale(args.get(1), UnitKind::Length)?,
                ))
            }
            _ => Ok(None),
        }
    }

    /// The datum letter reachable from a datum reference, depth-bounded: the
    /// reference chain runs through compartments and systems, and files
    /// arrange it differently.
    fn datum_letter(&mut self, id: u64, depth: usize) -> Option<String> {
        if depth > 4 {
            return None;
        }
        let (letter, members, refs) = {
            let instance = self.instance(id).ok()?;
            let letter = instance.part("DATUM").and_then(|args| match args.get(4) {
                Some(Arg::Str(s)) if !s.is_empty() => Some(s.clone()),
                _ => None,
            });
            // A compartment or common datum carrying a list of constituent
            // references is a composite: every constituent contributes a
            // letter, and the letters act as one datum.
            let members: Vec<u64> = ["DATUM_REFERENCE_COMPARTMENT", "COMMON_DATUM"]
                .iter()
                .find_map(|k| instance.part(k))
                .into_iter()
                .flatten()
                .find_map(Arg::list)
                .map(|list| list.iter().filter_map(Arg::reference).collect())
                .unwrap_or_default();
            let mut refs = Vec::new();
            for (_, args) in instance.parts() {
                collect_refs(args, &mut refs);
            }
            (letter, members, refs)
        };
        if let Some(letter) = letter {
            return Some(letter);
        }
        if !members.is_empty() {
            let letters: Vec<String> = members
                .into_iter()
                .filter_map(|r| self.datum_letter(r, depth + 1))
                .collect();
            if !letters.is_empty() {
                return Some(letters.join("-"));
            }
        }
        refs.into_iter()
            .find_map(|r| self.datum_letter(r, depth + 1))
    }
}

/// Whether `instance` is a mapped item, a camera image among them.
fn is_mapped_item(instance: &Instance) -> bool {
    ["MAPPED_ITEM", "CAMERA_IMAGE", "CAMERA_IMAGE_3D_WITH_SCALE"]
        .iter()
        .any(|k| instance.part(k).is_some())
}

/// Whether two cameras a view holds are one: the same camera, carried
/// to places within the tolerance of one another.
fn same_camera(a: (u64, Frame), b: (u64, Frame), tol: Tolerances) -> bool {
    a.0 == b.0 && a.1.is_equal(&b.1, tol)
}

/// `frame` carried by the motion taking the world's frame to `target`.
fn carried(target: &Frame, frame: &Frame, tol: Tolerances) -> OgeomResult<Frame> {
    Frame::new(
        target.to_world(frame.origin()),
        Direction::new(target.vector_to_world(frame.z().vector()), tol)?,
        Direction::new(target.vector_to_world(frame.x().vector()), tol)?,
        tol,
    )
}

const REPRESENTATION_NAME: Attribute = Attribute {
    entity: "REPRESENTATION",
    own: 0,
    flat: 0,
};
const REPRESENTATION_ITEMS: Attribute = Attribute {
    entity: "REPRESENTATION",
    own: 1,
    flat: 1,
};
const MAPPING_SOURCE: Attribute = Attribute {
    entity: "MAPPED_ITEM",
    own: 0,
    flat: 1,
};
const MAPPING_TARGET: Attribute = Attribute {
    entity: "MAPPED_ITEM",
    own: 1,
    flat: 2,
};
const MAPPING_ORIGIN: Attribute = Attribute {
    entity: "REPRESENTATION_MAP",
    own: 0,
    flat: 0,
};
const MAPPED_REPRESENTATION: Attribute = Attribute {
    entity: "REPRESENTATION_MAP",
    own: 1,
    flat: 1,
};
const CAMERA_PLACEMENT: Attribute = Attribute {
    entity: "CAMERA_MODEL_D3",
    own: 0,
    flat: 1,
};
const CAMERA_VOLUME: Attribute = Attribute {
    entity: "CAMERA_MODEL_D3",
    own: 1,
    flat: 2,
};
const CAMERA_CLIPPING: Attribute = Attribute {
    entity: "CAMERA_MODEL_D3_MULTI_CLIPPING",
    own: 0,
    flat: 3,
};
const PLANE_POSITION: Attribute = Attribute {
    entity: "ELEMENTARY_SURFACE",
    own: 0,
    flat: 1,
};
const PLACEMENT_LOCATION: Attribute = Attribute {
    entity: "PLACEMENT",
    own: 0,
    flat: 1,
};
const REF_DIRECTION_2D: Attribute = Attribute {
    entity: "AXIS2_PLACEMENT_2D",
    own: 0,
    flat: 2,
};
const EXTENT_X: Attribute = Attribute {
    entity: "PLANAR_EXTENT",
    own: 0,
    flat: 1,
};
const EXTENT_Y: Attribute = Attribute {
    entity: "PLANAR_EXTENT",
    own: 1,
    flat: 2,
};
const BOX_PLACEMENT: Attribute = Attribute {
    entity: "PLANAR_BOX",
    own: 0,
    flat: 3,
};
const STYLED_ITEM_ITEM: Attribute = Attribute {
    entity: "STYLED_ITEM",
    own: 1,
    flat: 2,
};
const CURVE_SET_COORDINATES: Attribute = Attribute {
    entity: "TESSELLATED_CURVE_SET",
    own: 0,
    flat: 1,
};
const CURVE_SET_STRIPS: Attribute = Attribute {
    entity: "TESSELLATED_CURVE_SET",
    own: 1,
    flat: 2,
};
const REPOSITIONED_LOCATION: Attribute = Attribute {
    entity: "REPOSITIONED_TESSELLATED_ITEM",
    own: 0,
    flat: 1,
};
const ANNOTATION_PLANE_ELEMENTS: Attribute = Attribute {
    entity: "ANNOTATION_PLANE",
    own: 0,
    flat: 3,
};

/// Whether an instance is a 3D camera, simple or complex, of any subtype.
fn is_camera(instance: &Instance) -> bool {
    [
        "CAMERA_MODEL_D3",
        "CAMERA_MODEL_D3_MULTI_CLIPPING",
        "CAMERA_MODEL_D3_WITH_HLHSR",
        "CAMERA_MODEL_WITH_LIGHT_SOURCES",
    ]
    .iter()
    .any(|k| instance.part(k).is_some())
}
