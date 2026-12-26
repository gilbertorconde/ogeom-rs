- **Added: `Blend::reach`, `Blend::beside`, `Blend::less_scaled` and `Blend::relative_to`, which `surface_derivatives` sums far spans with (#1940).**
  `reach` is the largest magnitude among a value's coordinates, a weighted
  value's weight left out; `beside` says whether one value stands farther
  from the origin than a factor times its distance from another, for
  weighted values their points', without a division; `less_scaled`
  takes a multiple of another value off, each coordinate rounded once; and
  `relative_to` takes a value relative to another, a weighted control's
  point moved and its weight kept. The defaults (nought, the test on them, the differences)
  keep a type's surfaces on the plain sums.
