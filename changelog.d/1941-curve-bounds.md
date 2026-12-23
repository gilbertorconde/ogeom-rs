- **Fixed: curve bounds over a range hold reversed trims and conic vertices (#1941).**
  `curve_bounds_over` carries the range through every trim, mirrored where a
  trim is reversed, and bounds each kind in closed form: a stretch of a conic
  holds every point inside it where a world coordinate stands still, a
  B-spline the control hull of its piece over the range, a helix its rise
  over the range. `curve_bounds` holds a parabola's or a hyperbola's vertex
  instead of reading three sampled points, and a branch whose far ends
  overflow is bounded to infinity there, never `NaN`, as is a surface
  turned from it.
  Every bound carries the rounding of the points it holds, a spline's whole
  hull and a helix far from its origin included, and a box unbounded along
  an axis stays so when it is turned.
