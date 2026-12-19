- **Added: trim through at both ends of a re-entrant round (#1796).**
  With trim through on and both hold switches off, a straight round can
  meet two square-ended convex rounds of the same radius on opposite
  supports. Where one contact runs off its face across the opposite end
  wall, a reversed triangle closes the underside of the fill. The default
  still refuses this overflow. Both corners use the supported transfinite
  construction, with a local constraint above the exposed underside.
