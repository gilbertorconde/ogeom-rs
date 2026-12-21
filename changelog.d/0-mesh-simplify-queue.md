- **Changed: faster mesh simplification by triangle count or error budget.**
  On meshes with distinct corners per triangle, `simplify` checks for folds
  and manifold violations when an edge reaches the front of the queue,
  without changing collapse order or the reported error.
