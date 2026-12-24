- **Fixed: STEP measures read in every form the schema allows, in the unit they name (#1969).**
  A tolerance magnitude, dimension value, plus-minus bound, datum
  modifier value or datum target size reads from a plain
  `LENGTH_MEASURE_WITH_UNIT`, `PLANE_ANGLE_MEASURE_WITH_UNIT`,
  `RATIO_MEASURE_WITH_UNIT` or `MEASURE_WITH_UNIT`, from a measure
  representation item, simple or complex, typed or bare, and from a
  `VALUE_REPRESENTATION_ITEM`, in the units of the representation it is an
  item of. A value that does not read leaves its annotation out with a
  warning naming the value and why, and so does a dimension that ends with
  no value, which STEP cannot write.
  - Before, a magnitude, a dimension value or a bound read only from an
    instance with a `MEASURE_WITH_UNIT` part, the complex measure item or
    the plain `MEASURE_WITH_UNIT`, and only with a typed value, any type
    being taken for an angle where its name holds `ANGLE` and for a length
    otherwise. In any other form a magnitude read as 0, a dimension value
    was dropped and the dimension kept with none, and a bound was dropped
    and the dimension kept with the other, all with no warning. A datum
    target size or a datum modifier value read also from a plain
    `LENGTH_MEASURE_WITH_UNIT` or a simple measure item, typed as a
    length; in another form the size was not counted and the modifier
    was dropped.
  - A value whose type and unit agree on an angle in a measure written as
    a length reads as that angle, with a warning.
  - A unit converted from another unit is resolved through that unit, for
    lengths and angles: a foot stated as 12 inches is 304.8 mm, and a
    degree stated through another angle unit is pi/180. A chain of more
    than 16 units, one that comes back to itself, or one whose product is
    no positive finite number does not resolve, and neither does a unit
    whose part and SI name state different quantities. Every SI prefix the
    standard defines scales lengths and angles. A measure naming a unit
    that does not exist, or whose scaled value is no finite number, is
    left out by name.
  - Lengths and angles resolve apart. A shape context whose length unit
    does not resolve refuses the file by name; one whose angle unit
    does not refuses the file, naming the unit, only where one of its
    bodies states an angle, and a file whose bodies state none reads as
    before. Elsewhere, a unit that does not
    resolve leaves out only what is read in it.
  - A ratio or a count is read as written, unscaled, also where the
    file's contexts disagree; one stated in a length, angle or other
    quantity's unit is left out by name. `MeasureKind` gains `Ratio` and
    `Count`, so a `match` on it needs arms for them. STEP writes and reads
    them back; the native format writes a document holding one at version
    6, which an older reader refuses by its version, refuses one in a file
    of a lower version and a kind it does not know, and writes every other
    document as before.
  - A dimension is left out with a warning where its values, bounds or
    angle kind disagree, its plus-minus range is no `TOLERANCE_VALUE`, two
    plus-minus tolerances bound it, its characteristic is no dimensional
    size or location or is measured along a path, or a value is qualified as a maximum, minimum or average without
    a minimum and a maximum together stating its limits. A size or
    location with a datum feature reads written simple or complex.
  - A tolerance is left out with a warning where its magnitude, a
    modifier, a datum modifier or a datum reference does not read, where
    it is two kinds at once, or where it states what the document holds no
    form of: a unit size or area, a maximum tolerance, an unequal zone, or
    a zone defined by a `*_ZONE_DEFINITION` other than the plain
    `TOLERANCE_ZONE_DEFINITION` (a projected, runout or non-uniform zone),
    or by a plain one that names a boundary. A plain definition naming no
    boundary, and a zone stating only its form, keep the tolerance, the
    form unread.
  - A datum target is a point, line, rectangle or circle by its
    description, and must have the sizes that form has; a size named
    `target diameter`, `target length` or `target width` goes where its
    name says. A curve target, a circular one included, is left out. A
    datum with no letter is left out with a warning, and a datum target
    whose datum does not read goes with it.
  - A callout whose strokes name points their list does not hold, or whose
    points are not three numbers, is left out with a warning, and so are
    the callouts an annotation plane holds where the plane is left out for
    its units, the warning naming each. An annotation plane that does not
    read otherwise leaves its callouts read without it, with a warning.
  - A saved view's camera is held by the representation it is mapped into
    as well as those listing it, so a camera listed and mapped in
    different units is left out with a warning; one mapped through an
    operator into a representation in other units reads (#1970).
  - `StepReport::scale_mm` counts a `SHAPE_REPRESENTATION_WITH_PARAMETERS`,
    simple or complex, that holds the part's shape (#1970).
