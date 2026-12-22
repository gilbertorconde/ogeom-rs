- **Changed: faster solid reconstruction from triangle meshes (#1917).**
  Primitive fits reuse sample coordinates while varying radii and cone angles.
  The final edge check repeats gap measurements only where the first check
  widened the edge.
