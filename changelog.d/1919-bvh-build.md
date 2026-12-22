- **Changed: faster triangle BVH builds and batched nearest and ray queries (#1919).**
  Construction bins all axes in one pass and reuses partition storage.
  Queries gather nearby work in short runs and stack only deferred siblings.
