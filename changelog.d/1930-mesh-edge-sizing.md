- **Added: optional edge sizing for surface triangulation (#1930).**
  `Deflection::max_edge` bounds world-space triangle edges after placement
  and welding, or returns `NotDone` if refinement cannot certify the limit
  within the curve and per-face (1,000,000 triangulation vertices) budgets.
  `min_edge` stops small splits, not short trim edges. A split the chord or
  angle asked for and the floor stopped sets `deflection_met` false. A
  face the floor empties is refused; one that comes out empty without the
  floor as well is drawn finer as it would be unsized. A ceiling keeps
  a cylinder's or cone's angular columns as they are unsized, though the
  mesh around them may differ; a column link longer than it sets `deflection_met` false. A
  sized shape welds and stitches only between its faces, and no weld,
  stitch or crack seal draws a side past `max_edge`: a gap that cannot be
  closed within it stays open (`is_closed` is false).
  `tessellate` stores nothing when it refuses. Both controls default to
  `None`. Exhaustive literals need the new fields or
  `..Deflection::default()`. Sized, a shape's vertices are first joined
  only where they stand at one point; nearer vertices of different faces
  are left to the border weld, which keeps to `max_edge`, so a face under
  the confusion distance is not folded away.
  - `Triangulation::border_welded_between_with_sources` and
    `border_stitched_between_with_sources` join only vertices of different
    pieces of an assembled mesh, every piece on a shared side counted, and
    keep to an optional `max_edge`. `Triangulation::sealed_within_with_sources`
    seals cracks as `sealed_with_sources` does, fanning none past `max_edge`.
    Welds, stitches and seals compare lengths with `ogeom_math::length`.
  - `Triangulation::welded_coincident_with_sources` merges only vertices
    at the same position, so no side changes length.
  - `ogeom_math::length` (`within_length`, `at_least_length`,
    `compare_length`) decides whether a distance is certainly within or
    beyond a limit, from enclosures rather than a rounded distance, at any
    scale `f64` holds.
  - Sized, `face_boundary`, `face_boundary_in_chart`,
    `face_boundary_in_chart_met` and `open_chart_ring` keep to the chord and
    lengths where the face stands, at the points `triangulate_face` draws
    its border. Unsized, they keep to the chord in the face's own frame, as
    before. `classify_on_face`, `FaceTrim::of` and `SolidMesh::of` do not
    read `min_edge` or `max_edge`.
  - A face edge with no 3D curve now ends on its vertex only within the
    vertex's tolerance, read where the vertex's own placement puts it.
