- **Changed: Faster nearest-point queries on triangle meshes.** `Bvh` uses
  ordered comparisons on finite coordinates to bound the distance to each
  box, preserving the selected triangle, point, distance and barycentric weights.
