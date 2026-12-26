- **Fixed: a point projected onto a surface whose parameter directions stand aslant lands on it (#1940).**
  `project_on_surface_from`, and the projections that refine through it,
  stopped once the gap's part along each parameter direction, read alone,
  was under the confusion distance. Where the two directions stand an
  angle apart that reads the gap short, by up to the root of one less its
  cosine, so a point on the surface could land past the confusion off it
  (up to 1.41 times it beside the pole of a setback corner's sector, a
  sixth of a turn; 1.14 times was seen there). A later
  round that rebuilt such a face found an edge farther off it than the
  edge's tolerance and was refused: on a 20 cube with a corner set back
  1.01 past radius 1, the round of the arc at the foot of its upright band
  and the two lines either side. The gap's whole part in the tangent plane
  is now held under the confusion as well.
