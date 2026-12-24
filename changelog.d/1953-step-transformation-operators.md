- **Fixed: STEP transformation operators read in the schema's order (#1953).**
  A `CARTESIAN_TRANSFORMATION_OPERATOR_3D` reads its eight attributes as
  the schema lists them (two names, a description, axis1, axis2, the
  origin, the scale, axis3), simple or as a complex instance of its parts.
  The six-attribute form, which no writer was found to use and which
  cannot be told apart from a malformed one, is refused by name. The axes
  are derived as the schema's `base_axis` does: axis1 less its part along
  axis3, and axis2 standing for the side of the plane square to both, so
  an operator that mirrors reads as a mirror and a scale as a scale. An
  operator whose axes leave an axis undefined, whose scale is not
  positive, or with a part this reader does not know is refused by name.
  An assembly relationship and a mapped item may place a part by an
  operator, either way round; one between representations whose length
  units differ is refused by name. A saved view's camera mapped through
  an operator reads where the operator is a motion, and is left out with
  a warning where it mirrors or scales.
