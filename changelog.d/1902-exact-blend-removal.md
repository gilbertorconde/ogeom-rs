- **Added: exact removal of round and chamfer chains (#1902).**
  `boolean::remove_blends` restores straight and circular edges from the
  neighbours of picked or recognised bands, including tangent joins and
  three-round corner balls. It refuses ambiguous intersections and uncertain
  clearance rather than guessing a closure. `remove_faces` is unchanged.
