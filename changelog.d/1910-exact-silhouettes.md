- **Changed: faster exact hidden-line drawing on curved faces (#1910).**
  Silhouette tracing skips groups of segments too far from a seed to cover
  it, without changing the drawing tolerance.
