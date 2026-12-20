- **Changed: Mesh wall thickness searches stop at the nearest eligible ray hit.**
  `Bvh::ray_where` filters hits during traversal, and `Bvh::triangle_within_ball`
  checks a single triangle without collecting all neighbours of the sample.
