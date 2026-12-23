- **Added: exact two-rail sweeps of closed sections (#1893).**
  `make_sweep_two_rails_solid` turns and scales a planar loop in parallel
  planes between two rails, pairing their spline parameters. It bounds
  the loop's signed area, caps both ends and checks the solid. Every wall
  pole carries a certified bound on its distance from the exact sweep,
  covering the inputs' coordinate rounding, the rounding of reading each
  curve (trimming to its edge, placing, reversing, rescaling its weights
  and restating its knots over [0, 1]), the profile normal's freedom and
  every operation, and the sweep is refused when any bound passes
  confusion. A non-spline edge enters as its computed B-spline form and a
  placement as its composed transform. It also refuses unresolved profile chords, gaps between
  walls, rails that do not start in the profile's own plane, rails too far
  for its poles to fix that plane or any section's height, poles past the
  modelling range, and rails that cannot be shown to advance together and
  stay apart. Lofts and rails whose knots differ only by rounding are still
  matched, but a match that would move a curve past confusion, as beside a
  very short span, is now refused by name.
