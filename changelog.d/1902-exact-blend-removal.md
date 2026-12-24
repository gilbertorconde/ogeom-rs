- **Added: exact removal of round and chamfer chains (#1902).**
  `boolean::remove_blends` restores straight and circular edges from the
  neighbours of picked or recognised bands, including tangent joins,
  slanted planar stops and three-round corner balls. It preserves placed
  geometry and widened tolerances, and refuses ambiguous intersections,
  inconsistent corners, sides or end faces that meet too near tangent to
  place a corner within the confusion distance, and uncertain clearance.
  `remove_faces` is unchanged.
