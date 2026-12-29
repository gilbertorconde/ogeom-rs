//! Semantic PMI: dimensions, tolerances, datums, views and callouts.

use super::*;

/// The file's instances the datums, tolerances and targets read are, each
/// list in the order of the PMI's own, with the DATUM instances each
/// tolerance reference and each target names: what the file says a
/// letter means where several parts state it.
#[derive(Default)]
pub(super) struct Named {
    /// Each datum's DATUM instance.
    pub(super) datums: Vec<u64>,
    /// Each tolerance's instance, and for each of its references the DATUM
    /// instances it names, a common datum's in order.
    pub(super) tolerances: Vec<(u64, Vec<Vec<u64>>)>,
    /// Each target's instance and the DATUM instances the file relates it
    /// to, by instance number.
    pub(super) targets: Vec<(u64, Vec<u64>)>,
}

/// The DATUM instances each reference of a datum frame names, a common
/// datum's in order.
type NamedFrame = Vec<Vec<u64>>;

/// A tolerance read, with the DATUM instances its references name.
type ReadTolerance = (ogeom_doc::GeometricTolerance, NamedFrame);

/// A datum frame read: its references, whether a datum system states it,
/// and the DATUM instances they name.
type ReadFrame = (Vec<ogeom_doc::DatumReference>, bool, NamedFrame);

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
            // A location is a relationship too, but one that measures
            // between its two aspects: neither is made of the other.
            if self
                .instance(id)
                .is_ok_and(|i| i.part("DIMENSIONAL_LOCATION").is_some())
            {
                continue;
            }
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
        // A datum and a datum target are where the walk stops: a datum
        // relates every feature and target of it, and walked through, each
        // would take the others' faces. A datum reached keeps the faces
        // its own usages name; a target reached keeps its faces to itself.
        let datum_ids: FastSet<u64> = self.ids_with("DATUM").into_iter().collect();
        let mut target_ids: FastSet<u64> = FastSet::default();
        for keyword in ["DATUM_TARGET", "PLACED_DATUM_TARGET_FEATURE"] {
            target_ids.extend(self.ids_with(keyword));
        }
        let items_for = |aspect: u64| -> Vec<ogeom_topo::TShapeId> {
            // Three relationship steps: a composite aspect holds components,
            // a derived aspect sits behind a composite, and a datum one link
            // behind its features: the deepest chain real files exhibit.
            // A datum or a target reached from elsewhere is not walked
            // through; a datum's own faces are read, a target's are not.
            let mut reach: FastSet<u64> = FastSet::default();
            reach.insert(aspect);
            let mut frontier = vec![aspect];
            let mut out: Vec<ogeom_topo::TShapeId> = Vec::new();
            for step in 0..=3 {
                let mut next = Vec::new();
                for &a in &frontier {
                    let start = a == aspect;
                    if !start && target_ids.contains(&a) {
                        continue;
                    }
                    out.extend(aspect_items.get(&a).into_iter().flatten().copied());
                    if step == 3 || (!start && datum_ids.contains(&a)) {
                        continue;
                    }
                    for &b in adjacency.get(&a).into_iter().flatten() {
                        if reach.insert(b) {
                            next.push(b);
                        }
                    }
                }
                frontier = next;
            }
            out.sort_unstable();
            out.dedup();
            out
        };

        // Dimensions: characteristic -> representation, values from the
        // measure items, bounds from any plus/minus tolerance over the same
        // characteristic. A dimension any part of which does not read, its
        // bounds included, is left out: shown without them, it would state
        // a tolerance the file does not.
        let mut plus_minus: FastMap<u64, (u64, Bounds)> = FastMap::default();
        let mut tolerances = self.ids_with("PLUS_MINUS_TOLERANCE");
        tolerances.sort_unstable();
        for id in tolerances {
            let Ok(args) = self.args(id, "PLUS_MINUS_TOLERANCE") else {
                continue;
            };
            let Some(dim) = args.get(1).and_then(Arg::reference) else {
                self.report.warnings.push(format!(
                    "#{id}: a plus-minus tolerance names no dimension; it is left out"
                ));
                continue;
            };
            let bounds = self.plus_minus_bounds(args.first());
            if let Some((first, _)) = plus_minus.insert(dim, (id, bounds)) {
                let why = format!("is not the only one on the dimension: #{first} is another");
                plus_minus.insert(dim, (id, Err(why)));
            }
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
                self.report.warnings.push(format!(
                    "#{id}: a dimension is left out: it names no characteristic or no representation"
                ));
                continue;
            };
            match self.dimension(dim, sdr, plus_minus.get(&dim).cloned(), &items_for) {
                Ok(dimension) => {
                    annotation_ids
                        .insert(dim, ogeom_doc::Annotated::Dimension(pmi.dimensions.len()));
                    pmi.dimensions.push(dimension);
                }
                Err(why) => self
                    .report
                    .warnings
                    .push(format!("#{id}: a dimension is left out: {why}")),
            }
        }

        // Geometric tolerances: any instance whose subtype names one. A
        // tolerance any part of which does not read, or that states what
        // the document holds no form of, is left out with a warning.
        let zones = self.zone_definitions();
        let mut gts: Vec<u64> = self
            .instances
            .iter()
            .filter(|(_, inst)| inst.parts().any(|(k, _)| is_tolerance_kind(k)))
            .map(|(id, _)| id)
            .collect();
        gts.sort_unstable();
        for id in gts {
            match self.tolerance(id, &zones, &items_for) {
                Ok((tolerance, datums)) => {
                    self.named.tolerances.push((id, datums));
                    annotation_ids
                        .insert(id, ogeom_doc::Annotated::Tolerance(pmi.tolerances.len()));
                    pmi.tolerances.push(tolerance);
                }
                Err((name, why)) => self.report.warnings.push(format!(
                    "#{id}: geometric tolerance '{name}' is left out: {why}"
                )),
            }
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
                    _ => {
                        self.report
                            .warnings
                            .push(format!("#{id}: a datum states no letter; it is left out"));
                        continue;
                    }
                }
            };
            // A datum established by its targets alone, with no faces of its
            // own or of a feature, is on the faces its targets name, each
            // target's own.
            let mut items = items_for(id);
            if items.is_empty() {
                for related in adjacency.get(&id).into_iter().flatten() {
                    if target_ids.contains(related) {
                        items.extend(aspect_items.get(related).into_iter().flatten().copied());
                    }
                }
                items.sort_unstable();
                items.dedup();
            }
            annotation_ids.insert(id, ogeom_doc::Annotated::Datum(pmi.datums.len()));
            self.named.datums.push(id);
            pmi.datums.push(ogeom_doc::Datum {
                label: letter,
                items,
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
                // A target establishes its datum: where no datum of its
                // letter reads, it marks nothing the document holds.
                if !pmi.datums.iter().any(|d| d.label == target.datum) {
                    self.report.warnings.push(format!(
                        "#{id}: a datum target is left out: no datum '{}' it is a target of \
                         reads",
                        target.datum
                    ));
                    continue;
                }
                let datums = self.related_datums(id);
                self.named.targets.push((id, datums));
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
    pub(super) fn read_views(&mut self) -> Vec<(ogeom_doc::View, Option<ogeom_doc::ViewVolume>)> {
        let mut views = Vec::new();
        let mut models = self.ids_with("DRAUGHTING_MODEL");
        models.sort_unstable();
        for id in models {
            match self.saved_view(id) {
                Ok(Some(view)) => views.push(view),
                Ok(None) => {}
                Err(e) => self
                    .report
                    .warnings
                    .push(format!("#{id}: a saved view is not read: {e}")),
            }
        }
        views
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
    /// camera is in: those listing it and the one mapped, which the view
    /// then holds to one unit. `None` when the item maps no camera.
    ///
    /// The target, a placement or an operator, is read in the units of the
    /// representations holding the item; one they do not agree on leaves
    /// the camera out with a warning.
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
        camera_reps.extend(represented);
        camera_reps.sort_unstable();
        camera_reps.dedup();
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
    /// is left out with a warning naming it and what did not read, and so
    /// is one whose identifier ends in no number, whose description names
    /// no form the document holds, or whose sizes are not the form's. An
    /// identifier that starts with no letter takes its datum's.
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
                    .push(format!("#{id}: a datum target is left out: {why}"));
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
        // The document holds a target by its number: an identifier that
        // ends in none leaves the target out.
        let Ok(index) = number.parse::<u32>() else {
            return Err(format!(
                "its identifier '{target_id}' ends in no target number"
            ));
        };
        // Else its letter is its datum's: each DATUM a shape aspect
        // relationship relates it to, either way round, states one letter,
        // or else one its own attributes reach.
        let datum = if letter.is_empty() {
            let mut letters: Vec<String> = Vec::new();
            for datum in self.related_datums(id) {
                letters.extend(self.datum_letter(datum, 0));
            }
            letters.sort_unstable();
            letters.dedup();
            match letters.as_slice() {
                [one] => one.clone(),
                [] => match self.datum_letter(id, 0) {
                    Some(letter) => letter,
                    None => return Err("no datum it is a target of reads".to_owned()),
                },
                several => {
                    return Err(format!(
                        "it is a target of datums of several letters, '{}'",
                        several.join("', '")
                    ));
                }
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
        let mut lengths: Vec<(String, f64)> = Vec::new();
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
                        _ if self
                            .instances
                            .unchecked(item)
                            .and_then(measure_parts)
                            .is_some() =>
                        {
                            let value = self
                                .length_value(item, Some(rep))
                                .map_err(|why| format!("its size #{item} {why}"))?;
                            let named = self
                                .instances
                                .unchecked(item)
                                .map(item_name)
                                .unwrap_or_default();
                            lengths.push((named, value));
                        }
                        _ => {}
                    }
                }
            }
        }

        // What the target *is* the description the file gives says, and
        // each form takes its own number of sizes: a circle its diameter, a
        // line its length, a rectangle its length and width, a point none.
        // A size the file names goes where its name says.
        let sized = |name: &str| {
            lengths
                .iter()
                .find(|(named, _)| spaced(named).eq_ignore_ascii_case(name))
                .map(|&(_, value)| value)
        };
        // A curve target, a circular one included, is a line on the part,
        // none of the forms the document holds.
        let (form, needs) = if description.contains("curve") {
            return Err(format!(
                "its description '{description}' names a curve target, which the document \
                 holds no form of"
            ));
        } else if description.contains("circle") || description.contains("circular") {
            ("circle", 1)
        } else if description.contains("rectangle") {
            ("rectangle", 2)
        } else if description.contains("line") {
            ("line", 1)
        } else if description.contains("point") {
            ("point", 0)
        } else {
            return Err(format!(
                "its description '{description}' names no target form the document holds"
            ));
        };
        if lengths.len() != needs {
            return Err(format!(
                "it is a {form} target with {} sizes, where a {form} has {needs}",
                lengths.len()
            ));
        }
        let at = |i: usize| lengths[i].1;
        let kind = match form {
            "circle" => ogeom_doc::DatumTargetKind::Circle {
                diameter: sized("target diameter").unwrap_or_else(|| at(0)),
            },
            "rectangle" => {
                let (length, width) = rectangle_sizes(&lengths).ok_or_else(|| {
                    "it is a rectangle target whose sizes are not named 'target length' and \
                     'target width'"
                        .to_owned()
                })?;
                ogeom_doc::DatumTargetKind::Rectangle { length, width }
            }
            "line" => ogeom_doc::DatumTargetKind::Line {
                length: sized("target length").unwrap_or_else(|| at(0)),
            },
            _ => ogeom_doc::DatumTargetKind::Point,
        };
        let Some(frame) = frame else {
            return Err("it states no placement".to_owned());
        };
        let target = ogeom_doc::DatumTarget {
            datum,
            index,
            kind,
            at: frame.origin(),
            frame: Some(frame),
            items: items_for(id),
        };
        match crate::step::write::target_fault(&target) {
            Some(why) => Err(why),
            None => Ok(target),
        }
    }

    /// The DATUMs stating a letter a shape aspect relationship relates
    /// aspect `id` to, either way round, by instance number.
    fn related_datums(&mut self, id: u64) -> Vec<u64> {
        let mut relationships = self.ids_with("SHAPE_ASPECT_RELATIONSHIP");
        relationships.sort_unstable();
        let mut out = Vec::new();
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
            if is_datum && self.datum_letter(other, 0).is_some() {
                out.push(other);
            }
        }
        out.sort_unstable();
        out.dedup();
        out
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
        // Callouts left out with their plane, which the plane's warning names.
        let mut lost: FastSet<u64> = FastSet::default();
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
            let placement = match attribute(annotation_plane, STYLED_ITEM_ITEM)
                .and_then(Arg::reference)
                .map(|plane| (plane, self.instance(plane)))
            {
                Some((plane, Ok(instance))) if instance.part("PLANE").is_some() => {
                    attribute(instance, PLANE_POSITION)
                        .and_then(Arg::reference)
                        .ok_or_else(|| format!("its plane #{plane} names no position"))
                }
                Some((plane, Ok(instance))) => Err(format!(
                    "it is drawn in #{plane}, a {}, which is no plane",
                    instance.keyword()
                )),
                Some((plane, Err(e))) => Err(format!(
                    "it is drawn in #{plane}, {}",
                    self.unread(plane, &e)
                )),
                None => Err("it names no plane".to_owned()),
            };
            let placement = match placement {
                Ok(placement) => placement,
                Err(why) => {
                    self.report.warnings.push(format!(
                        "#{id}: an annotation plane is left out, and its callouts are read \
                         without it: {why}"
                    ));
                    continue;
                }
            };
            // The callouts the plane holds are in its units too: where those
            // do not agree, they are left out with it.
            let scale = match self.held_scale(&reps, UnitKind::Length) {
                Ok(scale) => scale,
                Err(why) => {
                    let named: Vec<String> = callouts
                        .iter()
                        .map(|&callout| {
                            let name = self
                                .instances
                                .unchecked(callout)
                                .and_then(|i| i.part("DRAUGHTING_CALLOUT"))
                                .and_then(<[Arg]>::first)
                                .and_then(|arg| match arg {
                                    Arg::Str(name) => Some(name.clone()),
                                    _ => None,
                                })
                                .unwrap_or_default();
                            format!("#{callout} '{name}'")
                        })
                        .collect();
                    let lost_with = if named.is_empty() {
                        "it holds no callout".to_owned()
                    } else {
                        format!("with it the callouts it holds, {}", named.join(", "))
                    };
                    self.report.warnings.push(format!(
                        "#{id}: an annotation plane is left out, and {lost_with}: {why}"
                    ));
                    lost.extend(callouts);
                    continue;
                }
            };
            let frame = match self.at_length_scale(scale, |reader| reader.frame(placement)) {
                Ok(frame) => frame,
                Err(e) => {
                    self.report.warnings.push(format!(
                        "#{id}: an annotation plane is left out, and its callouts are read \
                         without it: its placement #{placement} is not read: {e}"
                    ));
                    continue;
                }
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
            if lost.contains(&id) {
                continue;
            }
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
            let mut unread = None;
            for occurrence in occurrences {
                if let Some(words) = self.annotation_text(occurrence) {
                    text.get_or_insert(words);
                    continue;
                }
                match self.at_length_scale(scale, |reader| reader.annotation_polylines(occurrence))
                {
                    Ok(drawn) => polylines.extend(drawn),
                    Err(why) => {
                        unread = Some(format!("its occurrence #{occurrence} {why}"));
                        break;
                    }
                }
            }
            if let Some(why) = unread {
                self.report.warnings.push(format!(
                    "#{id}: DRAUGHTING_CALLOUT '{name}' is left out: {why}"
                ));
                continue;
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

    /// The polylines one annotation occurrence draws; none where it is
    /// no occurrence of tessellated strokes.
    ///
    /// A tessellated occurrence names a curve set, which names a coordinates
    /// list and gives each polyline as *one-based* indices into it. That is
    /// the whole of the drawn geometry, and it is read as it is written
    /// rather than resampled.
    ///
    /// # Errors
    ///
    /// Where the strokes it holds do not read, as
    /// [`Self::tessellated_polylines`] says.
    fn annotation_polylines(&mut self, occurrence: u64) -> Result<Vec<Vec<Point>>, String> {
        let item = {
            let instance = self
                .instance(occurrence)
                .map_err(|e| self.unread(occurrence, &e))?;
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
                None => return Ok(Vec::new()),
            }
        };
        self.tessellated_polylines(item, 0)
    }

    /// The polylines a tessellated item holds, however deep it nests them;
    /// none where it is no tessellated item.
    ///
    /// The drawn geometry of one annotation is a *set*: a frame's box, its
    /// leader, its text strokes, each its own curve set over its own
    /// coordinates list, gathered under one item, which may itself be
    /// repositioned by a placement, and that placement is applied here rather
    /// than left for a consumer to discover.
    ///
    /// # Errors
    ///
    /// Where an item does not exist, the sets nest deeper than four, a
    /// stroke names a point the list does not hold, a coordinate is no
    /// number, or a placement does not read.
    fn tessellated_polylines(
        &mut self,
        item: u64,
        depth: usize,
    ) -> Result<Vec<Vec<Point>>, String> {
        if depth > 4 {
            return Err(format!(
                "nests tessellated sets deeper than four, at #{item}"
            ));
        }
        let (children, curve_set, placement) = {
            let instance = self
                .instance(item)
                .map_err(|e| format!("holds #{item}, {}", self.unread(item, &e)))?;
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
            out.extend(self.tessellated_polylines(child, depth + 1)?);
        }
        if let Some((list, strips)) = curve_set {
            let Some(list) = list else {
                return Err(format!(
                    "holds the curve set #{item}, which names no coordinates"
                ));
            };
            let points = self.coordinates_list(list)?;
            for line in strips {
                let Some(indices) = line.list() else {
                    return Err(format!(
                        "holds the curve set #{item}, a stroke of which is no list"
                    ));
                };
                let mut polyline = Vec::with_capacity(indices.len());
                for index in indices {
                    // One-based, as the format states them.
                    let point = index
                        .number()
                        .filter(|k| k.fract() == 0.0 && *k >= 1.0)
                        .and_then(|k| {
                            #[expect(
                                clippy::cast_possible_truncation,
                                clippy::cast_sign_loss,
                                reason = "a whole, positive index, checked against the list"
                            )]
                            let k = k as usize;
                            points.get(k - 1).copied()
                        });
                    let Some(point) = point else {
                        return Err(format!(
                            "holds the curve set #{item}, a stroke of which names a point \
                             #{list} does not hold"
                        ));
                    };
                    polyline.push(point);
                }
                if polyline.len() >= 2 {
                    out.push(polyline);
                }
            }
        }
        if let Some(placement) = placement {
            let frame = self.frame(placement).map_err(|e| {
                format!("holds #{item}, whose placement #{placement} is not read: {e}")
            })?;
            for polyline in &mut out {
                for p in polyline.iter_mut() {
                    *p = frame.to_world(*p);
                }
            }
        }
        Ok(out)
    }

    /// A `COORDINATES_LIST`'s points, in millimetres at the scale in force.
    ///
    /// # Errors
    ///
    /// Where it does not read, or a point of it is not three numbers.
    fn coordinates_list(&mut self, id: u64) -> Result<Vec<Point>, String> {
        let args = self
            .args(id, "COORDINATES_LIST")
            .map_err(|e| format!("draws over #{id}, which is not read: {e}"))?;
        let scale = self.report.scale_mm;
        let mut out = Vec::new();
        for entry in args.get(2).and_then(Arg::list).unwrap_or(&[]) {
            let coords: Option<Vec<f64>> = entry
                .list()
                .map(|coords| coords.iter().map(Arg::number).collect())
                .and_then(|coords: Option<Vec<f64>>| coords);
            let Some([x, y, z]) = coords.as_deref().and_then(|c| <[f64; 3]>::try_from(c).ok())
            else {
                return Err(format!(
                    "draws over #{id}, a point of which is not three numbers"
                ));
            };
            out.push(Point::new(x * scale, y * scale, z * scale));
        }
        Ok(out)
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

    /// The bounds the range of a plus-minus tolerance states, `range`
    /// being its range argument: the lower and the upper and what they
    /// measure.
    ///
    /// # Errors
    ///
    /// Where the range is no tolerance value, a bound does not read, or
    /// the two measure different kinds.
    fn plus_minus_bounds(&mut self, range: Option<&Arg>) -> Bounds {
        let Some(range) = range.and_then(Arg::reference) else {
            return Err("names no range".to_owned());
        };
        let instance = self
            .instance(range)
            .map_err(|e| format!("names #{range}, {}", self.unread(range, &e)))?;
        let Some(args) = instance.part("TOLERANCE_VALUE") else {
            return Err(format!(
                "has the range #{range}, a {}, which the document holds no form of",
                instance.keyword()
            ));
        };
        let mut bounds = [(0.0, ogeom_doc::MeasureKind::Length); 2];
        for (bound, at) in bounds.iter_mut().zip([0, 1]) {
            let Some(r) = args.get(at).and_then(Arg::reference) else {
                return Err(format!(
                    "has the range #{range}, which states no bound {at}"
                ));
            };
            *bound = self
                .required_measure(r, None)
                .map_err(|why| format!("has the bound #{r}, which {why}"))?;
        }
        let [(lower, low_kind), (upper, high_kind)] = bounds;
        if low_kind != high_kind {
            return Err(format!(
                "has bounds measuring {} and {}",
                kind_name(low_kind),
                kind_name(high_kind)
            ));
        }
        Ok((lower, upper, low_kind))
    }

    /// The dimension that characteristic `dim` and its representation
    /// `rep` state, with the plus-minus tolerance `bounds` over it, if any.
    ///
    /// # Errors
    ///
    /// Why it is left out: its characteristic or representation does not
    /// read, a value or a bound does not, or they measure different kinds.
    fn dimension(
        &mut self,
        dim: u64,
        rep: u64,
        bounds: Option<(u64, Bounds)>,
        items_for: &dyn Fn(u64) -> Vec<ogeom_topo::TShapeId>,
    ) -> Result<ogeom_doc::Dimension, String> {
        let (name, location, angular, aspects) = self.dimension_shape(dim)?;
        if self.ap242
            && location
            && let [Some(a), Some(b)] = [aspects.first(), aspects.get(1)]
                .map(|aspect| aspect.and_then(|&aspect| self.of_shape(aspect)))
            && a != b
        {
            return Err(format!(
                "its ends are aspects of two products, #{a} and #{b}, which \
                 DIMENSIONAL_LOCATION.wr2 forbids in AP242"
            ));
        }
        let instance = self
            .instance(rep)
            .map_err(|e| format!("its representation #{rep}, {}", self.unread(rep, &e)))?;
        let Some((items, _)) = representation_parts(instance) else {
            return Err(format!(
                "its representation #{rep} is a {}, which is no representation",
                instance.keyword()
            ));
        };
        let items: Vec<u64> = items.iter().filter_map(Arg::reference).collect();
        let mut values: Vec<(u64, f64, ogeom_doc::MeasureKind)> = Vec::new();
        // The values qualified as a limit, each with the limit it is.
        let mut limits: Vec<(u64, &'static str)> = Vec::new();
        for r in items {
            match self.measure(r, Some(rep)) {
                Ok(Some((value, kind))) => {
                    if let Some(limit) = self.limit_qualifier(r) {
                        limits.push((r, limit));
                    }
                    values.push((r, value, kind));
                }
                Ok(None) => {
                    let range = self
                        .value_range(r, rep)
                        .map_err(|why| format!("its value range #{r} {why}"))?;
                    values.extend(range.into_iter().map(|(value, kind)| (r, value, kind)));
                }
                Err(why) => return Err(format!("its value #{r} {why}")),
            }
        }
        // A value qualified as the maximum, the minimum or the average is
        // no nominal value; only a minimum and a maximum together, the
        // dimension's only values, state its limits.
        if !limits.is_empty() {
            let limit = |name: &str| {
                let (r, _) = limits.iter().find(|&&(_, l)| l == name)?;
                values.iter().find(|v| v.0 == *r).map(|v| v.1)
            };
            let pair = values.len() == 2
                && limits.len() == 2
                && limits[0].0 != limits[1].0
                && matches!(
                    (limit("minimum"), limit("maximum")),
                    (Some(low), Some(high)) if low <= high
                );
            if !pair {
                let (r, limit) = limits[0];
                return Err(format!(
                    "its value #{r} is qualified as the {limit}, where the document holds a \
                     nominal value or a minimum and a maximum"
                ));
            }
            values.sort_by(|a, b| a.1.total_cmp(&b.1));
        }
        if values.is_empty() {
            return Err(format!(
                "its representation #{rep} states no value this reads"
            ));
        }
        let bounds = match bounds {
            None => None,
            Some((tolerance, Ok(found))) => Some((tolerance, found)),
            Some((tolerance, Err(why))) => {
                return Err(format!("its plus-minus tolerance #{tolerance} {why}"));
            }
        };
        let kind = values
            .first()
            .map(|&(_, _, kind)| kind)
            .or(bounds.map(|(_, (_, _, kind))| kind))
            .unwrap_or(if angular {
                ogeom_doc::MeasureKind::Angle
            } else {
                ogeom_doc::MeasureKind::Length
            });
        if let Some(&(r, _, other)) = values.iter().find(|&&(_, _, k)| k != kind) {
            return Err(format!(
                "its value #{r} is {}, where another is {}",
                kind_name(other),
                kind_name(kind)
            ));
        }
        if angular && kind != ogeom_doc::MeasureKind::Angle {
            return Err(format!(
                "it is an angular dimension whose values are {}",
                kind_name(kind)
            ));
        }
        if let Some((tolerance, (_, _, bound))) = bounds
            && bound != kind
        {
            return Err(format!(
                "its plus-minus tolerance #{tolerance} bounds {} by {}",
                kind_name(kind),
                kind_name(bound)
            ));
        }
        let features = aspects.into_iter().map(items_for).collect();
        let dimension = ogeom_doc::Dimension {
            name,
            values: values.into_iter().map(|(_, value, _)| value).collect(),
            kind,
            plus: bounds.map(|(_, (_, upper, _))| upper),
            minus: bounds.map(|(_, (lower, _, _))| lower),
            features,
            location,
        };
        match crate::step::write::dimension_fault(&dimension) {
            Some(why) => Err(why),
            None => Ok(dimension),
        }
    }

    /// The limit a qualifier of item `id` says its value is: `maximum`,
    /// `minimum` or `average`, where a type qualifier names one.
    fn limit_qualifier(&mut self, id: u64) -> Option<&'static str> {
        let qualifiers: Vec<u64> = self
            .instances
            .unchecked(id)?
            .part("QUALIFIED_REPRESENTATION_ITEM")?
            .first()?
            .list()?
            .iter()
            .filter_map(Arg::reference)
            .collect();
        qualifiers.into_iter().find_map(|q| {
            let name = match self
                .instances
                .unchecked(q)?
                .part("TYPE_QUALIFIER")?
                .first()?
            {
                Arg::Str(name) => name.to_ascii_lowercase(),
                _ => return None,
            };
            ["maximum", "minimum", "average"]
                .into_iter()
                .find(|limit| name == *limit)
        })
    }

    /// The measures a value range `id` holds, least first; empty where it
    /// is no value range, as a qualifier or a descriptive item is not.
    ///
    /// # Errors
    ///
    /// Where a measure it holds does not read.
    fn value_range(
        &mut self,
        id: u64,
        within: u64,
    ) -> Result<Vec<(f64, ogeom_doc::MeasureKind)>, String> {
        let elements: Vec<u64> = {
            let Ok(instance) = self.instance(id) else {
                return Ok(Vec::new());
            };
            if instance.part("VALUE_RANGE").is_none() {
                return Ok(Vec::new());
            }
            let mut refs = Vec::new();
            if let Some(element) = attribute(instance, COMPOUND_ITEM_ELEMENT) {
                collect_refs(std::slice::from_ref(element), &mut refs);
            }
            refs
        };
        if elements.is_empty() {
            return Err("holds no measure".to_owned());
        }
        let mut out = Vec::with_capacity(elements.len());
        for element in elements {
            out.push(
                self.required_measure(element, Some(within))
                    .map_err(|why| format!("holds #{element}, which {why}"))?,
            );
        }
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
        Ok(out)
    }

    /// The measure `id` states: its value and kind, a length in
    /// millimetres and an angle in radians as the unit it names states, a
    /// ratio or a count as written; `Ok(None)` where `id` is no measure, as
    /// a qualifier or a descriptive item is not. `within` is the
    /// representation it is an item of, where the caller knows it.
    ///
    /// Every form the schema allows reads: the measure with unit, plain or
    /// as one of its subtypes, and the measure item, simple or complex;
    /// its value typed or bare, a bare one taking its kind from the subtype
    /// or else from its unit. A value item states no unit: it is in the
    /// units of the representation it is an item of. A value and a unit
    /// that agree on an angle where the subtype says length read as the
    /// angle they agree on, with a warning.
    ///
    /// # Errors
    ///
    /// Why a measure does not read: it does not exist, its value is no
    /// number, it measures what no annotation holds or its parts disagree
    /// on what, its unit gives no scale, as [`Self::measure_scale`] says,
    /// or the scaled value is no finite number.
    fn measure(
        &mut self,
        id: u64,
        within: Option<u64>,
    ) -> Result<Option<(f64, ogeom_doc::MeasureKind)>, String> {
        let instance = match self.instance(id) {
            Ok(instance) => instance,
            Err(_) if !self.instances.contains(id) => return Err("does not exist".to_owned()),
            Err(e) => return Err(format!("is not read: {e}")),
        };
        if let Some(args) = instance.part("VALUE_REPRESENTATION_ITEM") {
            let value = if instance.complex {
                args.first()
            } else {
                args.get(1)
            };
            return self.value_item(id, value, within).map(Some);
        }
        let Some(parts) = measure_parts(instance) else {
            return Ok(None);
        };
        let (value, typed) = measure_number(parts.value)?;
        let stated = match typed {
            Some(typed) => Some(measure_type_kind(typed).ok_or_else(|| {
                format!("states a value typed {typed}, which no annotation holds")
            })?),
            None => None,
        };
        let entity = match parts.subtype.and_then(subtype_measure) {
            Some(measure) => Some(measure_type_kind(measure).ok_or_else(|| {
                format!(
                    "is written as {}, which no annotation holds",
                    parts.subtype.unwrap_or_default()
                )
            })?),
            None => None,
        };
        let unit_id = parts.unit.and_then(Arg::reference);
        let unit = match unit_id {
            Some(unit) => match self.instances.unchecked(unit) {
                Some(instance) => Some((unit, instance)),
                None => return Err(format!("names the unit #{unit}, which does not exist")),
            },
            None => None,
        };
        let unit_kind = unit.and_then(|(_, unit)| match unit_class(unit) {
            Some(Ok(kind)) => Some(kind.measure_kind()),
            _ => None,
        });
        let kind = match (stated, entity) {
            (Some(a), Some(b)) if a != b && unit_kind == Some(a) => {
                self.report.warnings.push(format!(
                    "#{id}: a measure written as {} states {} in the {} unit #{}; it is read \
                     as {}",
                    parts.subtype.unwrap_or_default(),
                    typed.unwrap_or_default(),
                    kind_word(a),
                    unit_id.unwrap_or_default(),
                    kind_name(a)
                ));
                a
            }
            (Some(a), Some(b)) if a != b => {
                return Err(format!(
                    "is written as {} with a value typed {}",
                    parts.subtype.unwrap_or_default(),
                    typed.unwrap_or_default()
                ));
            }
            (Some(kind), _) | (None, Some(kind)) => kind,
            (None, None) => match (unit, unit_kind) {
                (Some((_, unit)), _) if unit.part("RATIO_UNIT").is_some() => {
                    ogeom_doc::MeasureKind::Ratio
                }
                (Some(_), Some(kind)) => kind,
                _ => {
                    return Err(
                        "states a bare number, and neither it nor its unit says what it measures"
                            .to_owned(),
                    );
                }
            },
        };
        let scale = match kind {
            ogeom_doc::MeasureKind::Length => self.measure_scale(parts.unit, UnitKind::Length)?,
            ogeom_doc::MeasureKind::Angle => self.measure_scale(parts.unit, UnitKind::Angle)?,
            ogeom_doc::MeasureKind::Ratio | ogeom_doc::MeasureKind::Count => {
                // Nothing scales a ratio or a count: a unit of a quantity
                // says it is no ratio or count after all.
                if let Some((unit, instance)) = unit
                    && let Some(quantity) = unitless_contradiction(instance)
                {
                    return Err(format!(
                        "is {} stated in #{unit}, which is a {quantity}",
                        kind_name(kind)
                    ));
                }
                1.0
            }
        };
        scaled(value, scale, kind).map(Some)
    }

    /// The value a value item `id` states as `value`, in the units of the
    /// representation `within`, or of those listing it where that is not
    /// known.
    ///
    /// # Errors
    ///
    /// Where the value is no typed number of a kind an annotation holds,
    /// or the units it is in give no scale.
    fn value_item(
        &mut self,
        id: u64,
        value: Option<&Arg>,
        within: Option<u64>,
    ) -> Result<(f64, ogeom_doc::MeasureKind), String> {
        let (value, typed) = measure_number(value)?;
        let Some(typed) = typed else {
            return Err(
                "is a value item stating a bare number, which says nothing of what it measures"
                    .to_owned(),
            );
        };
        let kind = measure_type_kind(typed)
            .ok_or_else(|| format!("states a value typed {typed}, which no annotation holds"))?;
        let unit = match kind {
            ogeom_doc::MeasureKind::Length => UnitKind::Length,
            ogeom_doc::MeasureKind::Angle => UnitKind::Angle,
            ogeom_doc::MeasureKind::Ratio | ogeom_doc::MeasureKind::Count => {
                return scaled(value, 1.0, kind);
            }
        };
        let scale = match within {
            Some(rep) => match self.units_of_representation(rep) {
                Ok(units) => unit
                    .of(&units)
                    .clone()
                    .map_err(|why| format!("is in the units of #{rep}: {why}"))?,
                Err(e) => return Err(format!("is in the units of #{rep}, which do not read: {e}")),
            },
            None => {
                let reps = self.listing(id);
                self.held_scale(&reps, unit)
                    .map_err(|why| format!("has no one unit: {why}"))?
            }
        };
        scaled(value, scale, kind)
    }

    /// [`Self::measure`], where `id` must be one.
    ///
    /// # Errors
    ///
    /// As [`Self::measure`], and where `id` is no measure.
    fn required_measure(
        &mut self,
        id: u64,
        within: Option<u64>,
    ) -> Result<(f64, ogeom_doc::MeasureKind), String> {
        match self.measure(id, within)? {
            Some(found) => Ok(found),
            None => Err(format!(
                "is a {}, which is no measure",
                self.instances
                    .unchecked(id)
                    .map_or("", |instance| instance.keyword())
            )),
        }
    }

    /// A length measure, in millimetres as the unit it names states.
    ///
    /// # Errors
    ///
    /// As [`Self::required_measure`], and where it measures no length.
    fn length_value(&mut self, id: u64, within: Option<u64>) -> Result<f64, String> {
        match self.required_measure(id, within)? {
            (value, ogeom_doc::MeasureKind::Length) => Ok(value),
            (_, kind) => Err(format!("is {}, where a length was needed", kind_name(kind))),
        }
    }

    /// A dimensional characteristic's name, whether it is a location and
    /// whether it is angular, and its aspects.
    ///
    /// Sizes apply to one feature; locations (linear or angular) run
    /// between two. `ANGULAR_SIZE` and `ANGULAR_LOCATION` are the same
    /// shapes with an extra angle-selection argument at the end, and a
    /// directed location is a location from its first aspect to its second.
    ///
    /// # Errors
    ///
    /// Where `dim` does not read, is no size or location, or is measured
    /// along a path, which the document holds no form of.
    fn dimension_shape(&mut self, dim: u64) -> Result<(String, bool, bool, Vec<u64>), String> {
        let instance = self
            .instance(dim)
            .map_err(|e| format!("its characteristic #{dim}, {}", self.unread(dim, &e)))?;
        let keyword = instance.keyword();
        if instance.parts().any(|(k, _)| k.ends_with("_WITH_PATH")) {
            return Err(format!(
                "its characteristic #{dim}, a {keyword}, is measured along a path, which the \
                 document holds no form of"
            ));
        }
        let angular =
            instance.part("ANGULAR_SIZE").is_some() || instance.part("ANGULAR_LOCATION").is_some();
        let text = |arg: Option<&Arg>| match arg {
            Some(Arg::Str(s)) => s.clone(),
            _ => String::new(),
        };
        // A size or location that is also a datum feature is a subtype of
        // `DATUM_FEATURE` first: written simple, the four attributes of
        // its `SHAPE_ASPECT` come before those of the size or location.
        let at = |field: Attribute| {
            if !instance.complex && keyword.ends_with("_WITH_DATUM_FEATURE") {
                instance
                    .parts
                    .first()
                    .and_then(|(_, args)| args.get(SHAPE_ASPECT_ATTRIBUTES + field.flat))
            } else {
                attribute(instance, field)
            }
        };
        let size = if instance.complex {
            instance.part("DIMENSIONAL_SIZE").is_some()
        } else {
            matches!(
                keyword,
                "DIMENSIONAL_SIZE" | "ANGULAR_SIZE" | "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE"
            )
        };
        if size {
            let name = text(at(SIZE_NAME));
            let aspects = at(SIZE_APPLIES_TO)
                .and_then(Arg::reference)
                .into_iter()
                .collect();
            return Ok((name, false, angular, aspects));
        }
        let location = if instance.complex {
            instance.part("DIMENSIONAL_LOCATION").is_some()
        } else {
            matches!(
                keyword,
                "DIMENSIONAL_LOCATION"
                    | "ANGULAR_LOCATION"
                    | "DIRECTED_DIMENSIONAL_LOCATION"
                    | "DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE"
            )
        };
        if location {
            let name = text(at(RELATIONSHIP_NAME));
            let aspects = [at(RELATING_ASPECT), at(RELATED_ASPECT)]
                .into_iter()
                .flatten()
                .filter_map(Arg::reference)
                .collect();
            return Ok((name, true, angular, aspects));
        }
        Err(format!(
            "its characteristic #{dim} is a {keyword}, which is no dimensional size or location"
        ))
    }

    /// The zone definitions stating each tolerance's zone, by tolerance:
    /// the definition and its keyword.
    fn zone_definitions(&mut self) -> FastMap<u64, Vec<(u64, String)>> {
        let mut tolerances_of: FastMap<u64, Vec<u64>> = FastMap::default();
        for zone in self.ids_with("TOLERANCE_ZONE") {
            let Ok(instance) = self.instance(zone) else {
                continue;
            };
            let mut refs = Vec::new();
            if let Some(defining) = attribute(instance, ZONE_DEFINING_TOLERANCE) {
                collect_refs(std::slice::from_ref(defining), &mut refs);
            }
            tolerances_of.insert(zone, refs);
        }
        let mut out: FastMap<u64, Vec<(u64, String)>> = FastMap::default();
        let definitions: Vec<u64> = self
            .instances
            .iter()
            .filter(|(_, inst)| inst.parts().any(|(k, _)| k.ends_with("ZONE_DEFINITION")))
            .map(|(id, _)| id)
            .collect();
        for definition in definitions {
            let Ok(instance) = self.instance(definition) else {
                continue;
            };
            let keyword = instance
                .parts()
                .map(|(k, _)| k)
                .find(|k| k.ends_with("ZONE_DEFINITION") && *k != "TOLERANCE_ZONE_DEFINITION")
                .unwrap_or("TOLERANCE_ZONE_DEFINITION")
                .to_owned();
            let Some(zone) = attribute(instance, ZONE_OF_DEFINITION).and_then(Arg::reference)
            else {
                continue;
            };
            // A plain definition states the zone's boundaries and nothing
            // else: one that names none states nothing the tolerance lacks.
            if keyword == "TOLERANCE_ZONE_DEFINITION"
                && attribute(instance, ZONE_BOUNDARIES)
                    .and_then(Arg::list)
                    .is_some_and(<[Arg]>::is_empty)
            {
                continue;
            }
            for &tolerance in tolerances_of.get(&zone).into_iter().flatten() {
                out.entry(tolerance)
                    .or_default()
                    .push((definition, keyword.clone()));
            }
        }
        for list in out.values_mut() {
            list.sort_unstable();
        }
        out
    }

    /// The geometric tolerance `id` states, and the DATUM instances each of
    /// its references names.
    ///
    /// # Errors
    ///
    /// Its name and why it is left out: its kind is ambiguous, its
    /// magnitude, a modifier or a datum reference does not read, or it
    /// states a unit size, a maximum, an unequal displacement or a zone
    /// definition, none of which the document holds a form of.
    fn tolerance(
        &mut self,
        id: u64,
        zones: &FastMap<u64, Vec<(u64, String)>>,
        items_for: &dyn Fn(u64) -> Vec<ogeom_topo::TShapeId>,
    ) -> Result<ReadTolerance, (String, String)> {
        let instance = self
            .instance(id)
            .map_err(|e| (String::new(), format!("it is not read: {e}")))?;
        let kinds: Vec<&str> = instance
            .parts()
            .map(|(k, _)| k)
            .filter(|k| is_tolerance_kind(k))
            .collect();
        // The complex form keeps its attributes on the GEOMETRIC_TOLERANCE
        // part; the simple form flattens them into the subtype's own list.
        let base = instance
            .part("GEOMETRIC_TOLERANCE")
            .or_else(|| kinds.first().and_then(|k| instance.part(k)))
            .unwrap_or(&[]);
        let name = match base.first() {
            Some(Arg::Str(s)) => s.clone(),
            _ => String::new(),
        };
        let fail = |why: String| (name.clone(), why);
        let [kind] = kinds.as_slice() else {
            return Err(fail(format!("it is each of {}", kinds.join(", "))));
        };
        for (part, what) in [
            ("GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT", "a unit size"),
            ("GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT", "a unit area"),
            (
                "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE",
                "a maximum tolerance",
            ),
            (
                "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE",
                "an unequal displacement",
            ),
        ] {
            if instance.part(part).is_some() {
                return Err(fail(format!(
                    "it is written as {part}, stating {what}, which the document holds no form of"
                )));
            }
        }
        if let Some((definition, keyword)) = zones.get(&id).and_then(|list| list.first()) {
            return Err(fail(format!(
                "its zone is defined by #{definition}, a {keyword}, which the document holds no \
                 form of"
            )));
        }
        let kind = kind.trim_end_matches("_TOLERANCE").to_lowercase();
        let magnitude_ref = base.get(2).and_then(Arg::reference);
        let aspect = base.get(3).and_then(Arg::reference);
        // Modifiers ride on their own part in the complex form, as a list
        // of enumeration words; an older schema's modified tolerance states
        // one material condition.
        let mut modifiers: Vec<String> = Vec::new();
        if let Some(args) = instance.part("GEOMETRIC_TOLERANCE_WITH_MODIFIERS") {
            let Some(list) = args.first().and_then(Arg::list) else {
                return Err(fail("its modifiers are no list".to_owned()));
            };
            for modifier in list {
                let Arg::Enum(word) = modifier else {
                    return Err(fail(
                        "one of its modifiers is no enumeration word".to_owned(),
                    ));
                };
                modifiers.push(word.to_lowercase());
            }
        }
        if let Some(args) = instance.part("MODIFIED_GEOMETRIC_TOLERANCE") {
            match args.first() {
                Some(a) if a.is_enum("MAXIMUM_MATERIAL_CONDITION") => {
                    modifiers.push(ogeom_doc::MAXIMUM_MATERIAL.to_owned());
                }
                Some(a) if a.is_enum("LEAST_MATERIAL_CONDITION") => {
                    modifiers.push(ogeom_doc::LEAST_MATERIAL.to_owned());
                }
                Some(a) if a.is_enum("REGARDLESS_OF_FEATURE_SIZE") => {}
                _ => {
                    return Err(fail(
                        "its material condition is none the schema defines".to_owned(),
                    ));
                }
            }
        }
        // The complex form keeps the datum list on its own part; the simple
        // form appends it as the subtype's fifth argument.
        let datum_refs: Vec<u64> = match instance.part("GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE") {
            Some(args) => match args.first().and_then(Arg::list) {
                Some(list) => list.iter().filter_map(Arg::reference).collect(),
                None => return Err(fail("its datum references are no list".to_owned())),
            },
            None => base
                .get(4)
                .and_then(Arg::list)
                .map(|list| list.iter().filter_map(Arg::reference).collect())
                .unwrap_or_default(),
        };
        let Some(magnitude_ref) = magnitude_ref else {
            return Err(fail("it states no magnitude".to_owned()));
        };
        let magnitude = self
            .length_value(magnitude_ref, None)
            .map_err(|why| fail(format!("its magnitude #{magnitude_ref} {why}")))?;
        let (datums, datum_system, named) = self.datum_frame(&datum_refs).map_err(fail)?;
        let tolerance = ogeom_doc::GeometricTolerance {
            kind,
            name,
            magnitude,
            modifiers: crate::step::write::tolerance_modifier_set(&modifiers),
            datums,
            datum_system,
            items: aspect.map(items_for).unwrap_or_default(),
        };
        match crate::step::write::tolerance_fault(&tolerance) {
            Some(why) => Err((tolerance.name, why)),
            None => Ok((tolerance, named)),
        }
    }

    /// The datum reference frame a tolerance's datum references `refs`
    /// state, primary first, whether a datum system states it, and the
    /// DATUM instances each reference names.
    ///
    /// The references are a SET, which orders nothing, and one listed
    /// twice is one reference: a datum system states the frame as its list
    /// of compartments, and plain references each state their precedence,
    /// the least first, a whole number written as a real among them. One
    /// reference needs no order. A compartment or a common datum element
    /// named directly reads as a datum system's compartment does,
    /// modifiers and all.
    ///
    /// # Errors
    ///
    /// Where a reference does not read, two state one precedence, a
    /// datum system stands beside another reference, or one of several
    /// states no whole-number precedence: the frame read in the order
    /// they are listed would be another frame.
    fn datum_frame(&mut self, refs: &[u64]) -> Result<ReadFrame, String> {
        let mut refs = refs.to_vec();
        refs.sort_unstable();
        refs.dedup();
        let mut systems = Vec::new();
        let mut ranked: Vec<(i64, u64)> = Vec::new();
        let mut unranked = Vec::new();
        for &r in &refs {
            let instance = self
                .instance(r)
                .map_err(|e| format!("its datum reference #{r}, {}", self.unread(r, &e)))?;
            if instance.part("DATUM_SYSTEM").is_some() {
                systems.push(r);
            } else if let Some(args) = instance.part("DATUM_REFERENCE") {
                match args.first().and_then(whole_number) {
                    Some(precedence) => ranked.push((precedence, r)),
                    None => unranked.push(r),
                }
            } else {
                unranked.push(r);
            }
        }
        let named = |ids: &[u64]| -> String {
            let ids: Vec<String> = ids.iter().map(|r| format!("#{r}")).collect();
            match ids.as_slice() {
                [] => String::new(),
                [one] => one.clone(),
                [rest @ .., last] => format!("{} and {last}", rest.join(", ")),
            }
        };
        if let [system] = systems.as_slice() {
            if refs.len() > 1 {
                return Err(format!(
                    "its datum references {} hold the datum system #{system} beside others, \
                     which a SET states in no order",
                    named(&refs)
                ));
            }
            let (frame, named) = self.datum_system(*system)?;
            return Ok((frame, true, named));
        }
        if !systems.is_empty() {
            return Err(format!(
                "its datum references {} are several datum systems, which a SET states in no \
                 order",
                named(&refs)
            ));
        }
        if refs.len() > 1 && !unranked.is_empty() {
            let verb = if unranked.len() == 1 {
                "states"
            } else {
                "state"
            };
            return Err(format!(
                "its datum references {} are several, and {} {verb} no whole-number \
                 precedence to order them by",
                named(&refs),
                named(&unranked)
            ));
        }
        ranked.sort_unstable();
        if let Some(pair) = ranked.windows(2).find(|pair| pair[0].0 == pair[1].0) {
            let (low, high) = (pair[0].1.min(pair[1].1), pair[0].1.max(pair[1].1));
            return Err(format!(
                "its datum references #{low} and #{high} both state precedence {}",
                pair[0].0
            ));
        }
        let mut frame = Vec::with_capacity(refs.len());
        let mut named = Vec::with_capacity(refs.len());
        for r in ranked.into_iter().map(|(_, r)| r).chain(unranked) {
            let general = self.instances.unchecked(r).is_some_and(|i| {
                i.part("DATUM_REFERENCE_COMPARTMENT").is_some()
                    || i.part("DATUM_REFERENCE_ELEMENT").is_some()
            });
            let start = self.datum_trail.len();
            if general {
                frame.push(self.compartment(r)?);
            } else {
                match self.datum_letter(r, 0) {
                    Some(letter) => frame.push(letter.into()),
                    None => {
                        return Err(format!("its datum reference #{r} reaches no datum letter"));
                    }
                }
            }
            named.push(self.datum_trail.split_off(start));
        }
        Ok((frame, false, named))
    }

    /// The references of a datum system, primary first: each compartment's
    /// datum (a common datum's letters hyphen-joined) and its modifiers.
    ///
    /// # Errors
    ///
    /// Where `id` lists no compartments, or a compartment, its datum or one
    /// of its modifiers does not read: the frame without it would be
    /// another frame.
    fn datum_system(
        &mut self,
        id: u64,
    ) -> Result<(Vec<ogeom_doc::DatumReference>, NamedFrame), String> {
        let compartments: Vec<u64> = {
            let args = self
                .args(id, "DATUM_SYSTEM")
                .map_err(|e| format!("its datum system #{id} is not read: {e}"))?;
            let Some(list) = args.get(4).and_then(Arg::list) else {
                return Err(format!("its datum system #{id} lists no compartments"));
            };
            list.iter().filter_map(Arg::reference).collect()
        };
        let mut out = Vec::with_capacity(compartments.len());
        let mut named = Vec::with_capacity(compartments.len());
        for compartment in compartments {
            let part = self
                .instances
                .unchecked(compartment)
                .is_some_and(|i| i.part("DATUM_REFERENCE_COMPARTMENT").is_some());
            if !part {
                let what = self.instances.unchecked(compartment).map_or_else(
                    || "which does not exist".to_owned(),
                    |i| format!("a {}", i.keyword()),
                );
                return Err(format!(
                    "its datum system #{id} names #{compartment}, {what}, where a compartment \
                     belongs"
                ));
            }
            let start = self.datum_trail.len();
            out.push(self.compartment(compartment)?);
            named.push(self.datum_trail.split_off(start));
        }
        Ok((out, named))
    }

    /// One compartment of a datum system, or a common datum element named
    /// as one: its datum (a common datum's letters hyphen-joined) and its
    /// modifiers.
    ///
    /// # Errors
    ///
    /// Where its datum or one of its modifiers does not read, or a member
    /// of its common datum states modifiers of its own, which the document
    /// holds no form of.
    fn compartment(&mut self, compartment: u64) -> Result<ogeom_doc::DatumReference, String> {
        let (base, stated) = {
            let instance = self.instance(compartment).map_err(|e| {
                format!(
                    "its datum compartment #{compartment}, {}",
                    self.unread(compartment, &e)
                )
            })?;
            let own = general_reference(instance).unwrap_or(&[]);
            (own.first().cloned(), own.get(1).cloned())
        };
        let unread = || format!("its datum compartment #{compartment} names no datum that reads");
        let label = match base {
            Some(Arg::Ref(base)) => self.datum_letter(base, 0).ok_or_else(unread)?,
            Some(Arg::List(elements)) => self.common_datum(&elements)?.ok_or_else(unread)?,
            // The typed list is written with its own parentheses,
            // `COMMON_DATUM_LIST((#a,#b))`, or with the list's elements
            // as the typed value's arguments.
            Some(Arg::Typed(t)) if t.0 == "COMMON_DATUM_LIST" => {
                let elements = match t.1.as_slice() {
                    [Arg::List(elements)] => elements.clone(),
                    elements => elements.to_vec(),
                };
                self.common_datum(&elements)?.ok_or_else(unread)?
            }
            _ => return Err(unread()),
        };
        let modifiers = self.datum_modifiers(compartment, stated.as_ref())?;
        Ok(ogeom_doc::DatumReference { label, modifiers })
    }

    /// The modifiers `stated` on the general datum reference `id`.
    ///
    /// # Errors
    ///
    /// Where they are no list or one is no modifier this reads.
    fn datum_modifiers(
        &mut self,
        id: u64,
        stated: Option<&Arg>,
    ) -> Result<Vec<ogeom_doc::DatumModifier>, String> {
        let stated = match stated {
            None | Some(Arg::Null) => &[][..],
            Some(Arg::List(list)) => list.as_slice(),
            Some(_) => {
                return Err(format!(
                    "its datum compartment #{id} states modifiers that are no list"
                ));
            }
        };
        let mut modifiers = Vec::with_capacity(stated.len());
        let word = |word: &str| {
            let word = word.to_ascii_lowercase();
            if crate::step::write::SIMPLE_DATUM_REFERENCE_MODIFIERS.contains(&word.as_str()) {
                Ok(ogeom_doc::DatumModifier::Simple(word))
            } else {
                Err(format!(
                    "its datum compartment #{id} states the modifier .{}., which no simple \
                     datum reference modifier is",
                    word.to_ascii_uppercase()
                ))
            }
        };
        for modifier in stated {
            match modifier {
                Arg::Typed(typed) if typed.0 == "SIMPLE_DATUM_REFERENCE_MODIFIER" => {
                    let Some(Arg::Enum(stated)) = typed.1.first() else {
                        return Err(format!(
                            "its datum compartment #{id} states a modifier that is no word"
                        ));
                    };
                    modifiers.push(word(stated)?);
                }
                Arg::Enum(stated) => modifiers.push(word(stated)?),
                Arg::Ref(valued) => modifiers.push(self.datum_modifier_with_value(*valued)?),
                _ => {
                    return Err(format!(
                        "its datum compartment #{id} states a modifier that is no modifier"
                    ));
                }
            }
        }
        Ok(crate::step::write::datum_modifier_set(&modifiers))
    }

    /// A common datum's letters, hyphen-joined: one element per
    /// constituent, each naming its datum as a compartment does. `None`
    /// where one names no datum that reads.
    ///
    /// # Errors
    ///
    /// Where an element states modifiers of its own: the document holds a
    /// common datum's modifiers for the whole of it, and an element's
    /// left out would make it another datum.
    fn common_datum(&mut self, elements: &[Arg]) -> Result<Option<String>, String> {
        let mut letters = Vec::with_capacity(elements.len());
        let mut shapes: Vec<(u64, u64)> = Vec::new();
        for element in elements {
            let Some(element) = element.reference() else {
                return Ok(None);
            };
            let general = self
                .instance(element)
                .ok()
                .filter(|i| i.part("DATUM_REFERENCE_ELEMENT").is_some())
                .and_then(general_reference);
            let datum = match general {
                Some(args) => {
                    let own = match args.get(1) {
                        None | Some(Arg::Null) => false,
                        Some(Arg::List(list)) => !list.is_empty(),
                        Some(_) => true,
                    };
                    if own {
                        return Err(format!(
                            "its common datum element #{element} states modifiers of its \
                             own, which the document holds no form of"
                        ));
                    }
                    match args.first().and_then(Arg::reference) {
                        Some(datum) => datum,
                        None => return Ok(None),
                    }
                }
                None => element,
            };
            if let Some(of) = self.of_shape(datum) {
                shapes.push((datum, of));
            }
            match self.datum_letter(datum, 0) {
                Some(letter) => letters.push(letter),
                None => return Ok(None),
            }
        }
        if let [(first, of), ..] = shapes[..]
            && let Some(&(other, _)) = shapes.iter().find(|&&(_, o)| o != of)
        {
            return Err(format!(
                "its common datum joins #{first} and #{other}, datums of two products, which \
                 DATUM_REFERENCE_ELEMENT.wr3 and GENERAL_DATUM_REFERENCE.wr5 forbid"
            ));
        }
        Ok((!letters.is_empty()).then(|| letters.join("-")))
    }

    /// The product definition shape the file says shape aspect `id` is an
    /// aspect of.
    fn of_shape(&self, id: u64) -> Option<u64> {
        let instance = self.instances.unchecked(id)?;
        let args = if instance.complex {
            instance.part("SHAPE_ASPECT")?
        } else {
            &instance.parts.first()?.1
        };
        args.get(2)?.reference()
    }

    /// A `DATUM_REFERENCE_MODIFIER_WITH_VALUE`: its kind and its length.
    ///
    /// # Errors
    ///
    /// Where it does not read, states a kind the document holds no form
    /// of, or its value does not read as a length.
    fn datum_modifier_with_value(&mut self, id: u64) -> Result<ogeom_doc::DatumModifier, String> {
        let args = self
            .args(id, "DATUM_REFERENCE_MODIFIER_WITH_VALUE")
            .map_err(|e| format!("its datum modifier #{id} is not read: {e}"))?;
        let kind = match args.first() {
            Some(Arg::Enum(word)) => ogeom_doc::DatumModifierKind::from_word(word).ok_or_else(|| {
                format!("its datum modifier #{id} is of the kind {word}, which the document holds no form of")
            })?,
            _ => return Err(format!("its datum modifier #{id} states no kind")),
        };
        let Some(measure) = args.get(1).and_then(Arg::reference) else {
            return Err(format!("its datum modifier #{id} states no value"));
        };
        let value = self.length_value(measure, None).map_err(|why| {
            format!("its datum modifier #{id} has the value #{measure}, which {why}")
        })?;
        if value <= 0.0 {
            return Err(format!(
                "its datum modifier #{id} has the value #{measure}, which is no positive length"
            ));
        }
        Ok(ogeom_doc::DatumModifier::WithValue { kind, value })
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
            self.datum_trail.push(id);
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

/// The whole number `arg` states: an integer, or a real with no fraction
/// within the integers a precedence can be.
fn whole_number(arg: &Arg) -> Option<i64> {
    match *arg {
        Arg::Int(n) => Some(n),
        Arg::Real(x) if x.fract() == 0.0 && x.abs() < 1e15 => {
            #[expect(
                clippy::cast_possible_truncation,
                reason = "a whole number checked to fit"
            )]
            let n = x as i64;
            Some(n)
        }
        _ => None,
    }
}

/// A general datum reference's own attributes, its base and its
/// modifiers, of a compartment or a common datum element: on their own
/// part in the complex form, after the shape aspect's in the simple one.
fn general_reference(instance: &Instance) -> Option<&[Arg]> {
    if instance.complex {
        return instance.part("GENERAL_DATUM_REFERENCE");
    }
    ["DATUM_REFERENCE_COMPARTMENT", "DATUM_REFERENCE_ELEMENT"]
        .iter()
        .find_map(|k| instance.part(k))
        .and_then(|args| args.get(SHAPE_ASPECT_ATTRIBUTES..))
}

/// A rectangle target's length and width from its two sizes, each with
/// the name it carries. The representation lists its items as a SET, so
/// only the names say which is which: `target length` and `target width`,
/// or one of them and an unnamed size, the other. Two sizes the names do
/// not tell apart are one rectangle only where they are equal.
fn rectangle_sizes(sizes: &[(String, f64)]) -> Option<(f64, f64)> {
    let [(first, a), (second, b)] = sizes else {
        return None;
    };
    // Spaces around and between the words name nothing.
    let (first, second) = (spaced(first), spaced(second));
    let named = |name: &str| {
        if name.eq_ignore_ascii_case("target length") {
            Some(true)
        } else if name.eq_ignore_ascii_case("target width") {
            Some(false)
        } else {
            None
        }
    };
    match (named(&first), named(&second)) {
        (Some(true), Some(false)) => Some((*a, *b)),
        (Some(false), Some(true)) => Some((*b, *a)),
        (Some(true), None) | (None, Some(false)) if first.is_empty() || second.is_empty() => {
            Some((*a, *b))
        }
        (Some(false), None) | (None, Some(true)) if first.is_empty() || second.is_empty() => {
            Some((*b, *a))
        }
        _ if a == b => Some((*a, *b)),
        _ => None,
    }
}

/// `name` with its words one space apart and nothing around them.
fn spaced(name: &str) -> String {
    name.split_whitespace().collect::<Vec<_>>().join(" ")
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

/// A plus-minus tolerance's lower and upper bounds and what they measure,
/// or why they do not read.
type Bounds = Result<(f64, f64, ogeom_doc::MeasureKind), String>;

/// `value` times `scale`, of `kind`.
///
/// # Errors
///
/// Where the product is no finite number.
fn scaled(
    value: f64,
    scale: f64,
    kind: ogeom_doc::MeasureKind,
) -> Result<(f64, ogeom_doc::MeasureKind), String> {
    let product = value * scale;
    if product.is_finite() {
        Ok((product, kind))
    } else {
        Err(format!(
            "states {value:e} at {scale:e} per unit, which is no finite {}",
            kind_word(kind)
        ))
    }
}

/// What a unit of a quantity is, where it is one: a ratio or a count
/// stated in it is none. A ratio unit and a unit that names no quantity
/// are not.
fn unitless_contradiction(unit: &Instance) -> Option<String> {
    if unit.part("RATIO_UNIT").is_some() {
        return None;
    }
    match unit_class(unit)? {
        Ok(kind) => Some(format!("{} unit", kind.name())),
        Err(other) if other == "NAMED_UNIT" => None,
        Err(other) => Some(other),
    }
}

/// A measure kind as a report names it, bare.
const fn kind_word(kind: ogeom_doc::MeasureKind) -> &'static str {
    match kind {
        ogeom_doc::MeasureKind::Length => "length",
        ogeom_doc::MeasureKind::Angle => "angle",
        ogeom_doc::MeasureKind::Ratio => "ratio",
        ogeom_doc::MeasureKind::Count => "count",
    }
}

/// A measure kind as a report names it, with its article.
const fn kind_name(kind: ogeom_doc::MeasureKind) -> &'static str {
    match kind {
        ogeom_doc::MeasureKind::Length => "a length",
        ogeom_doc::MeasureKind::Angle => "an angle",
        ogeom_doc::MeasureKind::Ratio => "a ratio",
        ogeom_doc::MeasureKind::Count => "a count",
    }
}

/// Whether part `keyword` names a geometric tolerance's kind, as
/// `FLATNESS_TOLERANCE` does, rather than a quality any kind may have.
fn is_tolerance_kind(keyword: &str) -> bool {
    keyword.ends_with("_TOLERANCE")
        && !matches!(
            keyword,
            "GEOMETRIC_TOLERANCE"
                | "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE"
                | "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT"
                | "GEOMETRIC_TOLERANCE_WITH_MODIFIERS"
                | "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE"
                | "MODIFIED_GEOMETRIC_TOLERANCE"
                | "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE"
                | "PLUS_MINUS_TOLERANCE"
        )
}

/// How many attributes a `SHAPE_ASPECT` has: name, description, the shape
/// and whether it is product definitional.
const SHAPE_ASPECT_ATTRIBUTES: usize = 4;

const SIZE_APPLIES_TO: Attribute = Attribute {
    entity: "DIMENSIONAL_SIZE",
    own: 0,
    flat: 0,
};
const SIZE_NAME: Attribute = Attribute {
    entity: "DIMENSIONAL_SIZE",
    own: 1,
    flat: 1,
};
const RELATIONSHIP_NAME: Attribute = Attribute {
    entity: "SHAPE_ASPECT_RELATIONSHIP",
    own: 0,
    flat: 0,
};
const RELATING_ASPECT: Attribute = Attribute {
    entity: "SHAPE_ASPECT_RELATIONSHIP",
    own: 2,
    flat: 2,
};
const RELATED_ASPECT: Attribute = Attribute {
    entity: "SHAPE_ASPECT_RELATIONSHIP",
    own: 3,
    flat: 3,
};
const COMPOUND_ITEM_ELEMENT: Attribute = Attribute {
    entity: "COMPOUND_REPRESENTATION_ITEM",
    own: 0,
    flat: 1,
};
const ZONE_DEFINING_TOLERANCE: Attribute = Attribute {
    entity: "TOLERANCE_ZONE",
    own: 0,
    flat: 4,
};
const ZONE_OF_DEFINITION: Attribute = Attribute {
    entity: "TOLERANCE_ZONE_DEFINITION",
    own: 0,
    flat: 0,
};
const ZONE_BOUNDARIES: Attribute = Attribute {
    entity: "TOLERANCE_ZONE_DEFINITION",
    own: 1,
    flat: 1,
};
