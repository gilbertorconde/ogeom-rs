- **Fixed: a spline surface's derivatives stay true far from the origin (#1940).**
  `surface_derivatives` and `rational_surface_derivatives`, and so every
  `BSplineSurface`'s `d1_at`, `d2_at`, jet and normal, summed each
  derivative over the controls themselves. Far from the origin a
  derivative was the small difference of large terms, and beside a pole,
  where it shrinks to nothing, it was rounding alone: a setback corner's
  patch a million away meshed to a million triangles there, and checking
  the rounded solid took minutes. Where a span's first control stands
  farther from the origin than 2^16 times its distance from each of the
  span's controls (for weighted controls, their points'),
  derivatives are now summed over the controls with that point taken
  off, as of the surface moved by it, which leaves them the same. For a
  rational surface the points are moved and the weights kept, each
  weighted control in one rounding, so the quotient rule carries no
  multiple of the point, whatever the weights.
  Nearer, the sums are as before, bit for bit, however small the patch;
  the point is summed as before everywhere.
