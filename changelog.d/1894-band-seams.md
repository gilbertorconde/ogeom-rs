- **Added: `fix_shape` restores missing seams between circular rims (#1894).**
  - After sewing loose faces, cylinders and cones with oppositely wound
    circular rims use a common column within linear resolution or split
    whole circles on the columns of other rims. A rim's column is where its
    curve starts, so a vertex standing off along the circle within its
    tolerance leaves no gap in the band's chart.
  - The cuts of every band chain are planned together, each circle cut at
    most once, so the result does not depend on face order; a chain no plan
    satisfies is refused by name.
  - A cut keeps pieces only where their chord passes `shortest_kept_piece`,
    the tolerance of the rim, its vertex and every face holding it; a
    stagger that would need a shorter one is refused. Small edges collapse
    against the same reach, so a second pass keeps every cut. A planar cap
    takes the pieces only when the whole circle lies on it within that
    reach.
  - `fix_shape` is atomic: any refusal leaves the model exactly as given.
    The model is copied only once a repair first writes to it, so a repair
    with nothing to mend copies nothing. New: `Model::atomically` runs an
    edit that way. The copy is held by the call, so an edit that replaces
    the model whole (`*model = scratch`), or unwinds, is put back too. Ids
    a failed edit handed out are not held back and may be reused.
    `Model::geometry_mut` is no longer `const`.
  - Seamless bands take provisional trims for tail, notch and sewing
    repairs; their exact trims belong to the new surface, and the
    provisional ones, a stripped tail's included, are neither kept nor
    counted as fitted edges. `FixReport::band_seams_made` counts repairs,
    `band_seams_skipped` only seamless two-wire cylinder and cone faces
    whose wires each go once round but are not both circular or are
    independently placed.
  - New: `ring_column_cut` says whether a closed circle rim is on a column,
    too near it to cut, or where to cut it (`ColumnCut`), and
    `split_ring_at` cuts it there; `ring_start_point` gives the column a
    ring starts on.
  - New: `sew_measured` sews as `sew` does but refuses a closed shell whose
    faces it turned where the shell cannot be meshed to tell which way it
    faces, and a face placed as a whole whose edges it would change, whose
    placement the rebuild would lose. A face it bakes out of mixed
    placements comes back as given where the sewing changes none of its
    edges or vertices, and is refused where it changes one; `sew` keeps
    such shells as before. `fix_shape` sews loose faces with it, so it
    refuses a loose shell placed by a move, turn or mirror by name.
  - New: `Location::moves_nothing` says whether a placement composes to
    exactly the identity. `fix_shape` drops such placements first, a datum
    holding the identity as readers make for every instance included,
    where every occurrence then stands placed exactly as before and no two
    copies of a face become one, so a loose shell under one heals as
    unplaced. Sewing counts them as none
    too, and tells shells and free edges apart by edge and placement, so
    `Sewn::free_edges` holds each edge where it stands.
  - New: the seam of a band whose rims share several columns goes on the
    pair least far round from the carrier's x axis, both rims' angles in
    (-π, π] taken together, the counterclockwise one on a tie, wherever
    its wires start.
