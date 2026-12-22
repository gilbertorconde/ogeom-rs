- **Added: write a typed DXF drawing directly with `DxfEntities::to_dxf` (#1923).**
  R2000 output keeps the curves, labels, units and layer names, including
  dashed and continuous curves on the same layer. Both R2000 writers link
  layers to the Normal plot style and space records to their layouts, list
  the DIMSTYLE entry in its table and open the file on model space. ARC and
  TEXT angles round through degrees; ARC angles are written within one turn,
  and a sweep within roundoff of none or a full turn, or an angle beyond
  1e3 radians, is refused. The spline
  knot tolerance stays below the smallest knot span. The reader keeps LINE
  endpoints in world coordinates and rejects nonplanar curves, 3D polylines,
  nonzero polyline vertex heights off the header's elevation (a VERTEX 30 of
  0 is the 2D default and keeps the header's), periodic splines, fit spline
  end tangents and malformed plane coordinates instead of flattening or
  dropping data.
