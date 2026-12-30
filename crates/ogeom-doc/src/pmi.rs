//! PMI: dimensions, geometric tolerances, datums, their targets, and the
//! drawing of them.
//!
//! The machine-readable annotations AP242 calls *semantic* PMI: the values,
//! not the leader lines. A dimension carries what it measures and its
//! plus/minus bounds; a geometric tolerance carries its kind, magnitude and
//! the datums it references; a datum is a letter on a feature, and its
//! *targets* are the pads a fixture actually contacts it at. Everything
//! anchors to topology nodes, the same way colours and names do, so an
//! annotation survives every placement of the shape it describes.
//!
//! And the *presentation* kind, which is the leader lines: where each
//! annotation is drawn, in which plane, as which polylines. It is kept
//! separate because it is separate: a drawing places its callouts where a
//! draughtsman put them, and neither half derives from the other. What ties
//! them is [`Callout::annotates`], and a document may carry either alone.

use ogeom_topo::TShapeId;

/// What a dimension's value measures.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeasureKind {
    /// A length, in the document's length unit.
    Length,
    /// An angle, in radians.
    Angle,
    /// A ratio, as stated: no unit scales it.
    Ratio,
    /// A count, as stated: no unit scales it.
    Count,
}

/// A dimensional characteristic: a size or a location, with its values.
#[derive(Debug, Clone)]
pub struct Dimension {
    /// What the file calls it: `diameter`, `linear distance`, …
    pub name: String,
    /// The stated values: one for a plain dimension, several when the file
    /// states a value with explicit bounds.
    pub values: Vec<f64>,
    /// What the values and the bounds measure: a length, an angle, a
    /// ratio or a count.
    pub kind: MeasureKind,
    /// The upper allowance, when a plus/minus tolerance applies.
    pub plus: Option<f64>,
    /// The lower allowance (typically negative) when one applies.
    pub minus: Option<f64>,
    /// The topology the dimension measures, one group per feature: a size
    /// has one group, a location has one per end.
    pub features: Vec<Vec<TShapeId>>,
    /// Whether the dimension runs *between* two features (a location)
    /// rather than sizing one.
    pub location: bool,
}

impl Dimension {
    /// Every measured node, features flattened.
    pub fn items(&self) -> impl Iterator<Item = TShapeId> + '_ {
        self.features.iter().flatten().copied()
    }
}

/// The modifier word for the maximum material condition, Ⓜ: on a
/// tolerance's [`GeometricTolerance::modifiers`] or as a
/// [`DatumModifier::Simple`] on a datum reference.
pub const MAXIMUM_MATERIAL: &str = "maximum_material_requirement";

/// The modifier word for the least material condition, Ⓛ.
pub const LEAST_MATERIAL: &str = "least_material_requirement";

/// A geometric tolerance: flatness, position, profile, and their kin.
#[derive(Debug, Clone, Default)]
pub struct GeometricTolerance {
    /// The kind, as a lower-case word: `flatness`, `position`,
    /// `surface_profile`, `line_profile`, `circular_runout`,
    /// `total_runout`, `perpendicularity`, …: the AP242 entity name without
    /// its `_tolerance`.
    pub kind: String,
    /// The annotation's own name.
    pub name: String,
    /// The tolerance zone's magnitude.
    pub magnitude: f64,
    /// Zone and material-condition modifiers, as lower-case words:
    /// `maximum_material_requirement`, `unequally_disposed`, …: the
    /// exchange vocabulary for Ⓜ, Ⓤ and their kin. A set: written once
    /// each, and read each once, in word order.
    pub modifiers: Vec<String>,
    /// The datums the tolerance references, in precedence order: the
    /// datum reference frame, primary first. A composite reference (two
    /// datums acting as one, ISO's `A-B`) is a single entry with its labels
    /// hyphen-joined.
    pub datums: Vec<DatumReference>,
    /// Whether the datums are stated as an AP242 datum system: one
    /// compartment per reference, at most three, each carrying its own
    /// modifiers. A reference with modifiers is written that way whether
    /// or not this is set, the bare datum list having nowhere to put them;
    /// the reader sets it when the file stated a datum system.
    pub datum_system: bool,
    /// The topology the tolerance controls.
    pub items: Vec<TShapeId>,
}

/// One entry of a datum reference frame: a datum, or a common datum, and
/// the modifiers that apply to it there.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct DatumReference {
    /// The datum's letter, or a common datum's letters hyphen-joined: `A`,
    /// `A-B`. Each letter means the datum of it on exactly one of the
    /// tolerance's parts, else the document's only datum of it (see
    /// [`Datum`]).
    pub label: String,
    /// How the datum is simulated in this frame: at its maximum or least
    /// material boundary, free state, projected, … A set: written once
    /// each, and read each once, in the order of their words, a sized
    /// one's word being its kind's.
    pub modifiers: Vec<DatumModifier>,
}

impl DatumReference {
    /// A reference to `label` with no modifiers.
    #[must_use]
    pub fn new(label: impl Into<String>) -> Self {
        Self {
            label: label.into(),
            modifiers: Vec::new(),
        }
    }

    /// The same reference with one more modifier.
    #[must_use]
    pub fn with(mut self, modifier: DatumModifier) -> Self {
        self.modifiers.push(modifier);
        self
    }
}

impl From<&str> for DatumReference {
    fn from(label: &str) -> Self {
        Self::new(label)
    }
}

impl From<String> for DatumReference {
    fn from(label: String) -> Self {
        Self::new(label)
    }
}

impl PartialEq<str> for DatumReference {
    /// Equal to a bare label: the same label and no modifiers.
    fn eq(&self, label: &str) -> bool {
        self.modifiers.is_empty() && self.label == label
    }
}

impl PartialEq<&str> for DatumReference {
    fn eq(&self, label: &&str) -> bool {
        *self == **label
    }
}

/// A modifier on one datum reference of a frame.
#[derive(Debug, Clone, PartialEq)]
pub enum DatumModifier {
    /// A modifier word, lower-case, from AP242's
    /// `simple_datum_reference_modifier`: [`MAXIMUM_MATERIAL`],
    /// [`LEAST_MATERIAL`], `free_state`, `basic`, `translation`, …
    Simple(String),
    /// A modifier that states a size: AP242's
    /// `datum_reference_modifier_with_value`.
    WithValue {
        /// What the value sizes.
        kind: DatumModifierKind,
        /// The size, in the document's length unit.
        value: f64,
    },
}

impl DatumModifier {
    /// The maximum material condition, Ⓜ.
    #[must_use]
    pub fn maximum_material() -> Self {
        Self::Simple(MAXIMUM_MATERIAL.to_owned())
    }

    /// The least material condition, Ⓛ.
    #[must_use]
    pub fn least_material() -> Self {
        Self::Simple(LEAST_MATERIAL.to_owned())
    }
}

/// What a [`DatumModifier::WithValue`] sizes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DatumModifierKind {
    /// The diameter of a circular or cylindrical datum simulator.
    CircularOrCylindrical,
    /// A distance the modifier states.
    Distance,
    /// The length the datum is projected over.
    Projected,
    /// The diameter of a spherical datum simulator.
    Spherical,
}

impl DatumModifierKind {
    /// The kind as its lower-case exchange word: `circular_or_cylindrical`,
    /// `distance`, `projected`, `spherical`.
    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            Self::CircularOrCylindrical => "circular_or_cylindrical",
            Self::Distance => "distance",
            Self::Projected => "projected",
            Self::Spherical => "spherical",
        }
    }

    /// The kind its exchange word names, in either case.
    #[must_use]
    pub fn from_word(word: &str) -> Option<Self> {
        [
            Self::CircularOrCylindrical,
            Self::Distance,
            Self::Projected,
            Self::Spherical,
        ]
        .into_iter()
        .find(|k| k.word().eq_ignore_ascii_case(word))
    }
}

/// A datum: a letter naming a feature other annotations reference.
///
/// A datum is identified by its letter and the part it is on, so several
/// parts may each state the letter `A`; one part states a letter once.
/// An annotation's parts are all the parts holding any of its faces, a
/// face several parts hold counting for each. A reference to a letter,
/// from a tolerance or a datum target, means the datum of that letter on
/// exactly one of the annotation's parts; where none of them holds one,
/// the document's only datum of the letter; where two or more do, none,
/// and writing the document is refused.
///
/// A datum is on a part its faces lie on, and a part holds one datum of a
/// letter. The datums of one letter are placed together, from the parts
/// their faces lie on and the products' names alone:
///
/// 1. A datum whose faces lie on one part alone is on it.
/// 2. Where the parts left are too few for the datums on them, each datum
///    that some placement of as many as can be placed leaves out is on
///    none, and the parts those datums could be on hold none of the
///    others.
/// 3. Each other datum can be on the parts some placement of all of them
///    puts it on. One left a single such part is on it.
/// 4. Two or more datums that can each be on only the same parts are on
///    none: nothing tells which is on which.
/// 5. The others are placed one at a time, first the datum whose parts,
///    compared by product name in name order, come first. Each takes the
///    first part by name that still leaves every datum not yet placed a
///    part, those step 4 left out included. Where two such parts share
///    that name, or two datums' parts have the same names, it is on none.
///
/// So where every datum can be placed, only steps 4 and 5 leave any out.
/// A datum on no part is refused by the writer and left out by the
/// reader, naming why. Two datums of one letter on the same faces, or on
/// one part alone, are one datum: writing them is refused, and reading
/// merges them. A datum with no faces is on the first part by name of
/// what it goes with: its common datum partners, its targets, or the
/// tolerances referencing it. Where two of those parts share the first
/// name, or another datum states its letter, it is on none.
#[derive(Debug, Clone)]
pub struct Datum {
    /// The letter: `A`, `B`, …
    pub label: String,
    /// The feature's topology.
    pub items: Vec<TShapeId>,
}

/// A document's PMI, in file order: the semantic annotations, the targets a
/// datum is actually contacted at, and the drawn presentation.
#[derive(Debug, Clone, Default)]
pub struct Pmi {
    /// Dimensional characteristics.
    pub dimensions: Vec<Dimension>,
    /// Geometric tolerances.
    pub tolerances: Vec<GeometricTolerance>,
    /// Datums.
    pub datums: Vec<Datum>,
    /// The targets datums are established at.
    pub targets: Vec<DatumTarget>,
    /// The drawn annotations.
    pub callouts: Vec<Callout>,
}

impl Pmi {
    /// No annotations.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Whether anything is annotated.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.dimensions.is_empty()
            && self.tolerances.is_empty()
            && self.datums.is_empty()
            && self.targets.is_empty()
            && self.callouts.is_empty()
    }

    /// The targets belonging to one datum letter, in the order the file gave.
    pub fn targets_of<'a>(&'a self, datum: &'a str) -> impl Iterator<Item = &'a DatumTarget> + 'a {
        self.targets.iter().filter(move |t| t.datum == datum)
    }
}

/// Where a datum is actually contacted: the target a fixture touches it at.
///
/// A datum plane on a casting is not contacted over its whole face (it rests
/// on three pads), and the drawing says so with targets: `A1`, `A2`, `A3`,
/// each a point, a line or an area of stated size. The distinction matters to
/// anything that inspects the part, because the datum it should establish is
/// the one the targets define and not the nominal surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DatumTargetKind {
    /// A point contact.
    Point,
    /// A line contact, of the stated length.
    Line {
        /// How long the contact runs.
        length: f64,
    },
    /// A rectangular area.
    Rectangle {
        /// Along the target's own reference direction.
        length: f64,
        /// Across it.
        width: f64,
    },
    /// A circular area.
    Circle {
        /// The contact patch's diameter.
        diameter: f64,
    },
}

/// One datum target: which datum, which target of it, and where.
#[derive(Debug, Clone)]
pub struct DatumTarget {
    /// The datum's letter: `A` for `A1`, meaning the datum of it on
    /// exactly one of the target's parts, else the document's only datum
    /// of it (see [`Datum`]).
    pub datum: String,
    /// The target's own number: `1` for `A1`.
    pub index: u32,
    /// Point, line, or area, with its size.
    pub kind: DatumTargetKind,
    /// Where the target sits, in the part's own coordinates.
    pub at: ogeom_math::Point,
    /// The target's own frame: its normal, and the direction its length runs
    /// in. Absent where the file placed the target by point alone, which a
    /// point target does not need.
    pub frame: Option<ogeom_math::Frame>,
    /// The topology the target is placed on.
    pub items: Vec<TShapeId>,
}

impl DatumTarget {
    /// The identifier a drawing shows: the letter and the number, `A1`.
    #[must_use]
    pub fn identifier(&self) -> String {
        format!("{}{}", self.datum, self.index)
    }
}

/// One drawn annotation: the geometry a viewer puts on the screen.
///
/// *Presentation* PMI, as against the semantic kind above. The two are
/// separate on purpose and in the file: the semantic annotation says a
/// tolerance is `0.1` and controls this face, and the presentation says where
/// its frame and leader are drawn. Neither derives from the other (a drawing
/// places its callouts where a draughtsman put them), so a document that
/// wants both carries both, and [`Callout::annotates`] is the link between.
#[derive(Debug, Clone)]
pub struct Callout {
    /// The name the file gave it, which is how a drawing names its own
    /// annotations: `Flatness.1`, `Linear Size.3`.
    pub name: String,
    /// The plane the annotation is drawn in, where the file stated one.
    pub plane: Option<ogeom_math::Frame>,
    /// The drawn geometry: polylines, in the part's own coordinates.
    pub polylines: Vec<Vec<ogeom_math::Point>>,
    /// Which semantic annotation this draws, where the file said.
    pub annotates: Option<Annotated>,
    /// The topology a note describes (a bore its thread callout names),
    /// where it draws no semantic annotation to say so through.
    pub items: Vec<ogeom_topo::TShapeId>,
    /// The words the callout carries as text, beside the strokes it draws.
    pub text: Option<String>,
}

/// Which semantic annotation a callout draws.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Annotated {
    /// The dimension at this index of [`Pmi::dimensions`].
    Dimension(usize),
    /// The tolerance at this index of [`Pmi::tolerances`].
    Tolerance(usize),
    /// The datum at this index of [`Pmi::datums`].
    Datum(usize),
}
