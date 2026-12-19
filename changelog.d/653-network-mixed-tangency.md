- **Fixed: tangent joins at mixed points of fitted patch networks (#653).**
  Where three- and four-sided patches alternate around a point and the
  smooth spokes run in single strips to the border, `fit_network` and
  `fit_network_chained` try an exactly tangent fit. They keep it only
  if it meets tolerance without increasing either the worst or the
  root mean square distance to the same scan points.
