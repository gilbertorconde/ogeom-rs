//! Names, the document and colours.

use super::*;

impl<'a> Reader<'a> {
    /// The name an entity carries in a Name property (406 form 15), past
    /// the eight columns of its label: the property pointers follow the
    /// parameters its type defines (see [`defined_parameters`]) and its
    /// back pointers.
    pub(super) fn long_name(&mut self, de: i64) -> Option<String> {
        let entity = self.file.entity(de)?;
        let back_at = defined_parameters(entity)?;
        let back = usize::try_from(entity.params.get(back_at)?.int()).ok()?;
        let count_at = back_at + 1 + back;
        let properties = usize::try_from(entity.params.get(count_at)?.int()).ok()?;
        for i in 0..properties {
            let pointer = entity.params.get(count_at + 1 + i)?.int();
            let Some(property) = self.file.entity(pointer) else {
                continue;
            };
            if property.kind == 406 && property.form == 15 {
                self.visited.insert(pointer, ());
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
        let mut colours: Vec<(Shape, ogeom_doc::Colour)> = Vec::new();
        let bodies = solids
            .iter()
            .map(|(de, s)| (*de, s))
            .chain(sheets.iter().map(|s| (0, s)));
        let face_colours = self.face_colours();
        for (de, body) in bodies {
            let own = if de == 0 { None } else { self.colour_of(de) };
            let faces = ogeom_topo::explore(
                &self.model,
                body,
                ogeom_topo::Filter::OfType(ogeom_topo::ShapeType::Face),
            )
            .unwrap_or_default();
            let shown: Vec<Option<ogeom_doc::Colour>> = faces
                .iter()
                .map(|f| face_colours.get(&f.node()).copied())
                .collect();
            // A body of no colour of its own whose faces all show one
            // shows that one.
            let own = own.or_else(|| match shown.split_first() {
                Some((Some(first), rest)) if rest.iter().all(|c| *c == Some(*first)) => {
                    Some(*first)
                }
                _ => None,
            });
            if let Some(colour) = own {
                colours.push((body.clone(), colour));
            }
            for (face, colour) in faces.iter().zip(shown) {
                if let Some(colour) = colour.filter(|c| Some(*c) != own) {
                    colours.push((face.clone(), colour));
                }
            }
        }
        let mut document = ogeom_doc::Document::over(std::mem::take(&mut self.model));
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
        for (shape, colour) in colours {
            document.set_colour(&shape, colour);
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

    /// The colour each face built from an entity shows, by the face's node:
    /// the entity's own; else, for a face of a solid (510), the solid's;
    /// else the colour of the surface it lies on.
    fn face_colours(&mut self) -> FastMap<ogeom_topo::TShapeId, ogeom_doc::Colour> {
        let mut out = FastMap::default();
        for (de, face, owner) in std::mem::take(&mut self.face_sources) {
            let surface = self.file.entity(de).and_then(|e| match e.kind {
                510 | 144 => Some(e.at(0).int()),
                143 => Some(e.at(1).int()),
                _ => None,
            });
            let colour = self
                .colour_of(de)
                .or_else(|| owner.and_then(|o| self.colour_of(o)))
                .or_else(|| surface.and_then(|s| self.colour_of(s)));
            if let Some(colour) = colour {
                out.insert(face.node(), colour);
            }
        }
        out
    }

    /// The colour a directory entry states: a negated field points at a 314
    /// entity's RGB percentages; a positive one names the specification's
    /// palette, 1 to 8. A pointer to anything but a colour definition, a
    /// definition without three finite components from 0 to 100, and a
    /// number past the palette give no colour, and a warning naming the
    /// entity at fault, once.
    fn colour_of(&mut self, de: i64) -> Option<ogeom_doc::Colour> {
        let entity = self.file.entity(de)?;
        let c = entity.colour;
        if c == 0 {
            return None;
        }
        if c < 0 {
            let Some(definition) = self.file.entity(-c).filter(|e| e.kind == 314) else {
                self.colour_warning(
                    de,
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
            let Some([r, g, b]) = [component(0), component(1), component(2)]
                .into_iter()
                .collect::<Option<Vec<f64>>>()
                .and_then(|v| <[f64; 3]>::try_from(v).ok())
            else {
                self.colour_warning(
                    -c,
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
                format!("D{de}: its colour number {c} is not in the palette (1 to 8); its colour is ignored"),
            );
        }
        found
    }

    /// Push a warning about the colour `de` states, once per entity.
    fn colour_warning(&mut self, de: i64, warning: String) {
        if self.colour_warned.insert(de) {
            self.report.warnings.push(warning);
        }
    }
}

/// How many parameters an entity's type defines before its back-pointer
/// and property lists, for the types the reader takes a Name property
/// (406, form 15) from: a manifold solid, a point, a line, a circular or
/// conic arc, a transformation matrix, a B-spline curve or surface, and a
/// trimmed surface. `None` for any other type.
fn defined_parameters(entity: &Entity) -> Option<usize> {
    Some(match entity.kind {
        116 => 4,
        110 => 6,
        100 => 7,
        104 => 11,
        124 => 12,
        186 => 3 + 2 * entity.count(2),
        144 => 4 + entity.count(2),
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
