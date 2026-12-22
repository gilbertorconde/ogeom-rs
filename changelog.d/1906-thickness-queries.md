- **Changed: faster mesh wall thickness and nearest-point queries (#1906).**
  Rays and medial balls reuse traversal storage across measurements. Balls
  visit triangles without collecting and sorting them, and a point cloud's
  nearest neighbour needs no list of candidates.
