- **Changed: faster mesh decimation to a triangle count or error budget (#1912).**
  `mesh::simplify` reuses the neighbourhoods checked for each collapse and
  records edge order while visiting triangles, preserving the same vertices
  and triangles in the same order.
