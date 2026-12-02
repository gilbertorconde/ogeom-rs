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
        let colours: Vec<(Shape, ogeom_doc::Colour)> = solids
            .iter()
            .filter_map(|(de, s)| self.colour_of(*de).map(|c| (s.clone(), c)))
            .collect();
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

    /// The colour a directory entry states: a negated field points at a 314
    /// entity's RGB percentages; a small positive names the fixed palette.
    fn colour_of(&mut self, de: i64) -> Option<ogeom_doc::Colour> {
        let entity = self.file.entity(de)?;
        let c = entity.colour;
        if c < 0 {
            let e = self.file.entity(-c)?;
            self.visited.insert(-c, ());
            if e.kind != 314 {
                return None;
            }
            return Some(ogeom_doc::Colour::rgb(
                (e.at(0).real() / 100.0).clamp(0.0, 1.0),
                (e.at(1).real() / 100.0).clamp(0.0, 1.0),
                (e.at(2).real() / 100.0).clamp(0.0, 1.0),
            ));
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
        let index = usize::try_from(c).ok()?.checked_sub(1)?;
        palette
            .get(index)
            .map(|&(r, g, b)| ogeom_doc::Colour::rgb(r, g, b))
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
