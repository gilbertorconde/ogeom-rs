- **Fixed: a concave round running off a face beyond a signed corner (#1796).**
  Where the seam meets a convex round beside a sharp concave edge and
  loses contact near its other end, the rounds share a tangent corner
  patch and the fill ends square at the seam's original endpoint.
  The fitted sectors keep their normals facing out near the sharp vertex.
