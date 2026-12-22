- **Changed: faster nearest-segment searches in 3D curve intersections (#1895).**
  A single bounding box can rule out a run of sampled segments while keeping
  the first nearest segment when distances tie. A box cannot hide a closer
  segment or an earlier tie when squared distances underflow or overflow.
