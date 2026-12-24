- **Fixed: STEP assemblies leave out only what does not read, and read each part and annotation in its units (#1959).**
  A placement entity that does not read leaves out only the usages it
  could place. A usage with no placement of its own is refused only where
  a placement that names no usage relates, on either side, the parent's
  or the child's shape representation or one a plain shape relationship
  links to either, or relates nothing that reads, or where the parent or
  the child has no shape representation to tell by. The warning names the
  usage, the part it places and the products left out with it. PMI on a
  part left out is dropped with a warning naming it. Each
  representation's shapes are read in its own context's units, and each
  placement in the units of the representation it is stated in, so an
  assembly whose parts use different units reads each at its true size; a
  vertex, edge or face shared by shapes in different units is refused by
  name. A saved view's camera, a callout, an annotation plane and a datum
  target's placement are read in the units of the representations holding
  them, and each tolerance, dimension and datum target size in the unit
  its measure names, whatever units the shapes are in. One held by
  representations in different units, or that nothing ties to a unit
  while the file's contexts disagree, is left out with a warning naming
  it. `StepReport::scale_mm` is the length unit of the first context of a
  shape representation holding geometry; a representation holding no
  geometry no longer sets it.
