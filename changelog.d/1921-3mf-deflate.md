- **Changed: smaller 3MF exports (#1921).** Mesh and document writers
  compress each ZIP entry with deterministic DEFLATE. Packages requiring
  ZIP64 are refused by name. The reader accepts stored and deflated entries.
