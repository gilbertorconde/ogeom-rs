- **Fixed: IGES colours and boolean face history (#1927).** Colours follow
  the hierarchy flag down every physical dependency, independently per
  placement: at 00 a coloured subfigure instance, definition, boolean
  tree, solid assembly, solid instance or manifold solid paints
  everything that depends on it physically, whatever hierarchy flags lie
  below; at 01 its colour reaches nothing, and a manifold solid's colour
  shows on the body and only on faces with no colour of their own or of
  their surface;
  at 02 its hierarchy property (406 form 10) chooses, and without one the
  colour reaches nothing with a warning naming the entity. Logical
  members keep their own colours. External files use their own colour
  definitions. Free
  curves and points keep their colours, logically dependent solids import,
  and blanked entities are named in warnings. Fully coloured faces take no
  unrelated body default. Boolean history traces scaled and reflected
  operands and no longer attributes a face a tool only touches from
  outside to it, even where the same tool face cuts elsewhere; a contact
  patch that continues the tool face's cut, directly or across other
  such patches, still traces to it. IGES trees
  keep the corresponding leaf colours and report colour conflicts
  separately from invalid colour fields. The IGES writer sets a coloured
  manifold solid whose faces differ in colour to global defer (01) and
  states every face's colour, as the specification reads it.
