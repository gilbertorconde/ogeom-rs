//! Names, the document and colours.

use super::*;

impl<'a> Reader<'a> {
    /// The name an entity carries in a Name property (406 form 15), past
    /// the eight columns of its label.
    pub(super) fn long_name(&mut self, de: i64) -> Option<String> {
        let entity = self.file.entity(de)?;
        for pointer in property_pointers(entity)? {
            let Some(property) = self.file.entity(pointer) else {
                continue;
            };
            if property.kind == 406 && property.form == 15 {
                self.visited.insert(pointer.abs(), ());
                if let Some(Value::Text(name)) = property.params.get(1) {
                    let name = name.trim();
                    if !name.is_empty() {
                        return Some(name.to_owned());
                    }
                }
            }
        }
        None
    }

    pub(super) fn document(
        &mut self,
        solids: &[(i64, Shape)],
        names: &[Option<String>],
        sheets: &[Shape],
        construction: Vec<(String, ogeom_doc::ConstructionGeometry)>,
    ) -> ogeom_doc::Document {
        // A deck states no product its construction geometry belongs to:
        // it goes with the first part, or a part of its own holding no
        // body where there is none.
        let bare = (solids.is_empty() && sheets.is_empty() && !construction.is_empty())
            .then(|| ogeom_algo::make_compound(&mut self.model, &[]).map(|built| built.shape));
        let mut document = ogeom_doc::Document::over(std::mem::take(&mut self.model));
        for body in solids.iter().map(|(_, s)| s).chain(sheets) {
            let own = self.colours.get(&body.node()).copied();
            let faces = ogeom_topo::explore(
                document.model(),
                body,
                ogeom_topo::Filter::OfType(ogeom_topo::ShapeType::Face),
            )
            .unwrap_or_default();
            let shown = |face: &Shape| self.colours.get(&face.node()).copied();
            // A uniform set of explicit colours can be represented on the
            // body alone. Otherwise the body keeps its own colour, which
            // shows only on faces with none.
            let uniform = faces.split_first().and_then(|(first, rest)| {
                shown(first).filter(|&c| rest.iter().all(|f| shown(f) == Some(c)))
            });
            let own = uniform.or(own);
            if let Some(colour) = own {
                document.set_colour(body, colour);
            }
            for face in &faces {
                if let Some(colour) = shown(face).filter(|c| Some(*c) != own) {
                    document.set_colour(face, colour);
                }
            }
        }
        for (i, (de, solid)) in solids.iter().enumerate() {
            let label = names
                .get(i)
                .cloned()
                .flatten()
                .or_else(|| {
                    self.file
                        .entity(*de)
                        .map(|e| e.label.clone())
                        .filter(|l| !l.is_empty())
                })
                .unwrap_or_else(|| format!("solid-{i}"));
            document.add_part(label, solid.clone());
        }
        for (i, sheet) in sheets.iter().enumerate() {
            document.add_part(format!("sheet-{i}"), sheet.clone());
        }
        let owner = match bare {
            Some(Ok(nothing)) => Some(document.add_part("construction", nothing)),
            Some(Err(e)) => {
                self.report
                    .warnings
                    .push(format!("construction geometry has no part to go in: {e}"));
                None
            }
            None => document.products().next().map(|(id, _)| id),
        };
        if let Some(owner) = owner {
            for (name, geometry) in construction {
                if let Err(e) = document.add_construction(owner, name.clone(), geometry) {
                    self.report
                        .warnings
                        .push(format!("construction item '{name}' was refused: {e}"));
                }
            }
        }
        document
    }

    /// The colour an entity shows, and the colour it forces on the entities
    /// physically subordinate to it, given the colour an ancestor forces on
    /// it (IGES 5.3, section 2.2.4.4.9.4). An ancestor at global top down
    /// (00) forces its colour on everything physically below it, whatever
    /// their own hierarchy flags, so a forced colour passes on unchanged.
    /// Otherwise a coloured entity forces its colour at 00 and none at
    /// global defer (01), its subordinates showing their own; at 02 its
    /// hierarchy property's colour flag chooses between the two, and
    /// without a readable one it forces none, with a warning naming it. An
    /// uncoloured entity forces nothing, whatever its flag.
    pub(super) fn colours_at(
        &mut self,
        de: i64,
        forced: Option<Colour>,
    ) -> OgeomResult<(Option<Colour>, Option<Colour>)> {
        let shown = self.shown_colour(de, forced);
        if forced.is_some() || shown.is_none() {
            return Ok((shown, forced));
        }
        let flag = self.file.entity(de).map_or(0, |e| e.status % 100);
        let below = match flag {
            0 => shown,
            1 => None,
            2 => match self.colour_hierarchy(de) {
                Ok(top_down) => top_down.then_some(shown).flatten(),
                Err(missing) => {
                    let warning = format!(
                        "D{de}: colour hierarchy 02 {missing}; its colour is not passed down"
                    );
                    self.colour_warning(de, ColourWarning::Hierarchy, warning);
                    None
                }
            },
            flag => ogeom_bail!(
                Construction,
                "D{de}: colour hierarchy {flag:02} is not one the specification defines \
                 (00, 01 or 02)"
            ),
        };
        Ok((shown, below))
    }

    /// The colour an entity shows: the one forced on it, else its own. Its
    /// own is read either way, so a colour definition it names counts as
    /// read and a field naming none is reported.
    pub(super) fn shown_colour(&mut self, de: i64, forced: Option<Colour>) -> Option<Colour> {
        let own = self.colour_of(de);
        forced.or(own)
    }

    /// Whether the Hierarchy property (406 form 10) among an entity's
    /// properties passes its colour down: its colour flag, the seventh
    /// parameter after the count of six (IGES 5.3, section 4.106), is 0
    /// (global top down) or 1 (global defer). Several must agree. The
    /// error says what is missing.
    fn colour_hierarchy(&mut self, de: i64) -> Result<bool, &'static str> {
        const NONE: &str = "without a hierarchy property (406 form 10)";
        let entity = self.file.entity(de).ok_or(NONE)?;
        let mut top_down = None;
        for pointer in property_pointers(entity).ok_or(NONE)? {
            let Some(property) = self
                .file
                .entity(pointer)
                .filter(|p| p.kind == 406 && p.form == 10)
            else {
                continue;
            };
            self.visited.insert(pointer.abs(), ());
            let stated = match (property.params.first(), property.params.get(6)) {
                (Some(Value::Int(6)), Some(Value::Int(flag @ (0 | 1)))) => *flag == 0,
                _ => {
                    return Err(
                        "with a hierarchy property (406 form 10) whose colour flag is not 0 or 1",
                    );
                }
            };
            if top_down.is_some_and(|t| t != stated) {
                return Err("with hierarchy properties (406 form 10) whose colour flags disagree");
            }
            top_down = Some(stated);
        }
        top_down.ok_or(NONE)
    }

    /// A colour forced on the face outranks its own, which outranks its
    /// surface's, which outranks `fallback`: the colour of a solid or
    /// shell above it that shows one without forcing it.
    pub(super) fn record_face(
        &mut self,
        de: i64,
        face: &Shape,
        forced: Option<Colour>,
        fallback: Option<Colour>,
    ) {
        let own = self.colour_of(de);
        let colour = forced
            .or(own)
            .or_else(|| {
                let entity = self.file.entity(de)?;
                let surface = match entity.kind {
                    510 | 144 => entity.at(0).int(),
                    143 => entity.at(1).int(),
                    _ => return None,
                };
                self.colour_of(surface)
            })
            .or(fallback);
        if let Some(colour) = colour {
            self.colours.insert(face.node(), colour);
        }
    }

    /// Sewing and booleans can split a face, copy it or discard it. A
    /// boolean also makes the operand's body colour local to its faces.
    pub(super) fn trace_colours(
        &mut self,
        faces: &[Shape],
        history: &ogeom_algo::History,
        body: Option<Colour>,
        tree: Option<i64>,
    ) {
        for face in faces {
            let Some(colour) = self.colours.get(&face.node()).copied().or(body) else {
                continue;
            };
            for image in history.trace(face) {
                let kept = self.colours.entry(image.node()).or_insert(colour);
                if *kept != colour
                    && let Some(de) = tree
                {
                    self.colour_warning(
                        de,
                        ColourWarning::Merge,
                        format!("D{de}: boolean tree merges differently coloured faces, keeping the first colour"),
                    );
                }
            }
        }
    }

    /// The colour a directory entry states: a negated field points at a 314
    /// entity's RGB percentages; a positive one names the specification's
    /// palette, 1 to 8. A pointer to anything but a colour definition, a
    /// definition without three finite components from 0 to 100, and a
    /// number past the palette give no colour, and a warning naming the
    /// entity at fault, once.
    pub(super) fn colour_of(&mut self, de: i64) -> Option<Colour> {
        let entity = self.file.entity(de)?;
        let c = entity.colour;
        if c == 0 {
            return None;
        }
        if c < 0 {
            let Some(definition) = self.file.entity(-c).filter(|e| e.kind == 314) else {
                self.colour_warning(
                    de,
                    ColourWarning::Invalid,
                    format!("D{de}: its colour field {c} points at no colour definition (314); its colour is ignored"),
                );
                return None;
            };
            self.visited.insert(-c, ());
            let component = |i: usize| {
                match definition.params.get(i) {
                    Some(Value::Int(n)) => i32::try_from(*n).ok().map(f64::from),
                    Some(Value::Real(x)) => Some(*x),
                    _ => None,
                }
                .filter(|v| (0.0..=100.0).contains(v))
            };
            let [Some(r), Some(g), Some(b)] = [component(0), component(1), component(2)] else {
                self.colour_warning(
                    -c,
                    ColourWarning::Invalid,
                    format!(
                        "D{}: the colour definition does not give three components from 0 to 100; \
                         the colours pointing at it are ignored",
                        -c
                    ),
                );
                return None;
            };
            return Some(ogeom_doc::Colour::rgb(r / 100.0, g / 100.0, b / 100.0));
        }
        // 1 black, 2 red, 3 green, 4 blue, 5 yellow, 6 magenta, 7 cyan,
        // 8 white: the specification's own palette.
        let palette = [
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 1.0),
            (1.0, 1.0, 0.0),
            (1.0, 0.0, 1.0),
            (0.0, 1.0, 1.0),
            (1.0, 1.0, 1.0),
        ];
        let found = usize::try_from(c - 1)
            .ok()
            .and_then(|i| palette.get(i))
            .map(|&(r, g, b)| ogeom_doc::Colour::rgb(r, g, b));
        if found.is_none() {
            self.colour_warning(
                de,
                ColourWarning::Invalid,
                format!("D{de}: its colour number {c} is not in the palette (1 to 8); its colour is ignored"),
            );
        }
        found
    }

    pub(super) fn colour_warning(&mut self, de: i64, kind: ColourWarning, warning: String) {
        if self.colour_warned.insert((de, kind)) {
            self.report.warnings.push(warning);
        }
    }
}

/// The directory pointers of an entity's properties: the second group of
/// additional pointers, after the parameters its type defines and the
/// back pointers (IGES 5.3, section 2.2.4.5.2). `None` for a type
/// [`defined_parameters`] does not count, or a list that runs past the
/// entity's parameters.
fn property_pointers(entity: &Entity) -> Option<Vec<i64>> {
    let back_at = defined_parameters(entity)?;
    let back = usize::try_from(entity.params.get(back_at)?.int()).ok()?;
    let count_at = back_at.checked_add(back)?.checked_add(1)?;
    let properties = usize::try_from(entity.params.get(count_at)?.int()).ok()?;
    (1..=properties)
        .map(|i| Some(entity.params.get(count_at.checked_add(i)?)?.int()))
        .collect()
}

/// How many parameters an entity's type defines before its back-pointer
/// and property lists: the types the reader takes a Name property (406
/// form 15) from, a point, a line, a circular or conic arc, a
/// transformation matrix, a B-spline curve or surface and a trimmed
/// surface, and the types whose colour hierarchy it resolves, the
/// constructive solids, manifold solids and shells, and the subfigure
/// definitions, instances and external references. `None` for any other
/// type.
fn defined_parameters(entity: &Entity) -> Option<usize> {
    Some(match entity.kind {
        116 => 4,
        110 => 6,
        102 => 1 + entity.count(0),
        100 => 7,
        104 => 11,
        124 => 12,
        // Constructive solids: block, wedge, cylinder, cone frustum,
        // sphere, torus, solid of revolution, extrusion and ellipsoid.
        158 => 4,
        164 => 5,
        154 | 160 | 162 => 8,
        156 => 9,
        150 | 168 => 12,
        152 => 13,
        // A boolean tree's post-order list, an assembly's items and their
        // matrices, a solid instance's solid.
        180 => 1 + entity.count(0),
        184 => 1 + 2 * entity.count(0),
        430 => 1,
        186 => 3 + 2 * entity.count(2),
        514 => 1 + 2 * entity.count(0),
        144 => 4 + entity.count(2),
        // A subfigure's members; a network subfigure's members, type flag,
        // designator and its template, then its connect points.
        308 => 3 + entity.count(2),
        320 => {
            let members = entity.count(2);
            7 + members + entity.count(6 + members)
        }
        // An instance's place and scale; an array's layout and its
        // position list; a network instance's place, scales, type flag,
        // designator and its template, then its connect points.
        408 => 5,
        412 => 12 + entity.count(10),
        414 => 10 + entity.count(8),
        420 => 11 + entity.count(10),
        // A file and a name, or a name with its file or library, or one of
        // the two alone.
        416 => match entity.form {
            1 | 3 => 1,
            _ => 2,
        },
        // Six counts and flags, the knots, the weights and control points,
        // the parameter range and the plane's normal.
        126 => {
            let (k, m) = (entity.count(0), entity.count(1));
            6 + (k + m + 2) + 4 * (k + 1) + 2 + 3
        }
        // Nine counts and flags, both knot sequences, the weights and
        // control points, and the two parameter ranges.
        128 => {
            let (k1, k2) = (entity.count(0), entity.count(1));
            let (m1, m2) = (entity.count(2), entity.count(3));
            9 + (k1 + m1 + 2) + (k2 + m2 + 2) + 4 * (k1 + 1) * (k2 + 1) + 4
        }
        _ => return None,
    })
}
