# Blends and chamfers

Everything here is in `ogeom::fillet`. Edge blends go through one call,
`BlendRequest`: add the edges and what each sweeps, set any options, then
build.

## Rounding one edge

```rust
{{#include ../../../../crates/ogeom/tests/facade/book.rs:fillet_an_edge}}
```

What an edge sweeps is a `BlendSection`:

| Request | Result |
|---|---|
| `.round(edges, r)`, or `.edge(e, BlendSection::Round(r))` | Constant-radius round. |
| `.chain(c, BlendSection::RoundLaw(law))` | Round with a radius law along the edge or chain. |
| `.edge(e, BlendSection::RoundDistances { .. })` | Round meeting each face at its own distance. |
| `.chamfer(edges, d)`, or `.edge(e, Chamfer::Symmetric(d))` | Symmetric flat bevel. |
| `.edge(e, Chamfer::Distances { .. })` | Asymmetric bevel (two distances). |
| `.edge(e, Chamfer::Angle { .. })` | Bevel from a distance and an angle. |

Fillets are not limited to planes. Between cylinders, cones, spheres, tori
and fitted patches, the rolling ball is marched numerically instead of
solved in closed form. The blend surface is fitted through its cross-section
arcs and merged into the solid the same way.

## Several edges at once

Edges blended in separate requests each stop flush against whatever they
end on. Added to one request, they join:

```rust
{{#include ../../../../crates/ogeom/tests/facade/book.rs:edges_asked_together}}
```

- **Rounds** in one request trim neighbouring bands against each other, join
  tangent chains without a seam, and fill every vertex where three or more
  filleted edges meet with a rolling-ball corner patch
  (`.round_corner(..)` chooses the corner).
- **`round_vertex`** is that corner tool on its own:
  - where one ball can touch all the faces, it produces a sphere patch;
  - where no single ball can (for example the apex of a rectangular
    pyramid), it produces the exact envelope of the rolling ball: spheres
    joined by cylinders.
- **Bevels** in one request, from `.chamfer(edges, d)` or one
  `.edge(e, spec)` per edge, are built in one operation. Every wedge is
  built on the solid as it was before the request, so the bevels mitre
  where they meet (`.chamfer_corner(..)` chooses the corner).

The same request also reads, without building: `.limit`, `.largest` and
`.seat` give the largest size up to a bound at which it builds, varying
what `Vary` names (`Vary::Scale` scales every length). `.build_checked`
names every edge it refuses, and `.build_partial` builds the largest subset
that does build.

## Blends between faces without a shared edge

- **`blend_faces`** rolls a constant-radius ball between two faces of one
  solid that need not share an edge. Planes, and curved faces whose
  surfaces share a direction or an axis, get an exact cylinder or torus.
  Curved faces that meet along edges of the solid are blended along those
  edges, marched where the seat has no closed form. Curved faces that share
  no edge and no direction or axis (a B-spline face, a cylinder at a slant
  to a plane) are marched round where their surfaces cross. Where the ball
  leaves one face, the round ends in a flat cap in the ball's section.
  A gap off a face narrower than one step of the march counts too: where
  the face's boundary crosses the ball's line of contact between two
  steps, the ball is seated again inside the crossing, and if it is off
  the face there the round is capped at the gap. A gap is never bridged.
- **A ball that nearly fits an existing round.** Before anything else,
  `blend_faces` looks for an older round between the two faces: faces
  that share an edge with both, each touched at every sample by a ball
  that also touches both faces on them. Two balls of radii `r` and `ρ`
  touching the same faces leave a lune between their arcs at most
  `|r - ρ| (1 / cos(θ / 2) - 1)` deep, `θ` the arc's turn. When the old
  round's area needs more cells of that depth than the ball's own read of
  another face gives up at, the two rounds cannot be told apart. A larger
  ball then rebuilds the round: the old round's faces are removed, the
  corner is closed from its neighbours' surfaces, and it is rounded at
  `r`, as re-applying a round at a new radius does. Where the old round
  cannot be removed, or the bare corner does not round, the ball is
  refused by the same name, since the blend cannot tell the old round
  from its own arcs. A smaller
  ball is refused at once ("the ball nearly fits the round already on
  this crease; change that round's radius instead"), because it touches
  the two faces only where the old round took them away. The old round's
  radius is read along its lines of contact with the two faces, which
  scatter a little about the radius it was built at, so a ball counts as
  larger only when it beats the mean read by more than that scatter. A
  ball within it is refused the same way.
- **`march_blend`** is the underlying marcher. It traces the contact circle
  and reports why it stopped (`BlendStop`). Use it to blend up to an
  obstruction on purpose.

## Tangency checks

A blend must end tangent to the faces it joins. `analyse_blend` measures
the achieved contact and returns it as `BlendContact`. Fillets report their
own tangency deviation, and a blend that cannot reach tangency within
tolerance is refused.

Each `BlendContact` carries the gap (G0), the angle between the normals
(G1) and the step in normal curvature square to the edge (G2), all sampled
at stations along the shared edge. Pass the blend face at its placement in
the shape. Copies elsewhere in an assembly contribute no contacts. The
gap is in model units and the curvature step in inverse model units, so
doubling a fillet halves its curvature step against a plane.
`face_curvature_samples` gives the
principal curvatures on a grid over one face, for curvature maps and zebra
stripes.

## Moving from the removed calls

0.23.0 removed the option-named edge-blend calls, deprecated since 0.22.0.
Each one is a `BlendRequest`. Below, `r` is `BlendRequest::new()`, `e` an
edge or a list of edges, `c` a chain, and `..` the model, solid and
tolerance the old call took (`build(m, s, t)`, `largest(m, s, vary, up, t)`).

| Removed | On the request |
|---|---|
| `fillet_edge(m, s, e, rad, t)` | `r.round([e], rad).build(m, s, t)` |
| `fillet_edges(m, s, &e, rad, t)` | `r.round(e, rad).build(m, s, t)` |
| `fillet_edges_overflow(.., o, ..)` | `r.round(e, rad).overflow(o).build(..)` |
| `fillet_edges_corner(.., corner, ..)` | `r.round(e, rad).round_corner(corner).build(..)` |
| `fillet_edges_corner_overflow(.., corner, o, ..)` | `r.round(e, rad).round_corner(corner).overflow(o).build(..)` |
| `fillet_edges_cornered(.., &corners, ..)` | `r.round(e, rad)`, one `.setback(v, setbacks)` per corner, then `.build(..)` |
| `fillet_edges_with(.., &pairs, ..)` | one `.edge(e, BlendSection::Round(rad))` per pair, then `.build(..)` |
| `fillet_edges_checked(..)` | `r.round(e, rad).build_checked(..)` |
| `fillet_edges_corner_checked(..)` | `r.round(e, rad).round_corner(corner).build_checked(..)` |
| `fillet_edges_corner_overflow_checked(..)` | `r.round(e, rad).round_corner(corner).overflow(o).build_checked(..)` |
| `fillet_edges_partial(..)` | `r.round(e, rad).build_partial(..)` |
| `fillet_edge_variable(m, s, e, a, b, t)` | `r.edge(e, BlendSection::RoundLaw(RadiusLaw::Linear { start: a, end: b })).build(m, s, t)` |
| `fillet_edges_variable(.., &c, &law, ..)` | `r.chain(c, BlendSection::RoundLaw(law)).build(..)` |
| `fillet_edges_variable_overflow(..)` | the same, with `.overflow(o)` before `.build(..)` |
| `fillet_edge_distances(m, s, e, f, d1, d2, p, t)` | `r.edge(e, BlendSection::RoundDistances { face: f, on_face: d1, on_other: d2, profile: p }).build(m, s, t)` |
| `fillet_edge_distances_overflow(..)` | the same, with `.overflow(o)` before `.build(..)` |
| `fillet_edge_distances_variable(.., e, f, &l1, &l2, p, ..)` | `r.edge(e, BlendSection::DistanceLaws { face: f, on_face: l1, on_other: l2, profile: p }).build(..)` |
| `fillet_edges_distances_variable(.., &c, ..)` | the same on `.chain(c, ..)` |
| `chamfer_edge(m, s, e, d, t)` | `r.chamfer([e], d).build(m, s, t)` |
| `chamfer_edge_distances(.., e, f, d1, d2, ..)` | `r.edge(e, Chamfer::Distances { face: f, on_face: d1, on_other: d2 }).build(..)` |
| `chamfer_edge_angle(.., e, f, d, angle, ..)` | `r.edge(e, Chamfer::Angle { face: f, distance: d, angle }).build(..)` |
| `chamfer_edges(m, s, &e, d, t)` | `r.chamfer(e, d).build(m, s, t)` |
| `chamfer_edges_with(.., &specs, ..)` | one `.edge(e, spec)` per spec, then `.build(..)` |
| `chamfer_edges_cornered(.., corner, ..)` | the same, then `.chamfer_corner(corner).build(..)` |
| `chamfer_edges_overflow(.., corner, o, ..)` | the same, then `.chamfer_corner(corner).overflow(o).build(..)` |
| `chamfer_edges_checked(..)` | one `.edge(e, spec)` per spec, then `.build_checked(..)` |
| `chamfer_edges_overflow_checked(..)` | the same, then `.chamfer_corner(corner).overflow(o).build_checked(..)` |
| `chamfer_edges_partial(..)` | one `.edge(e, spec)` per spec, then `.build_partial(..)` |
| `blend_edges(.., &pairs, corner, ..)` | one `.edge(e, section)` per pair, then `.chamfer_corner(corner).build(..)` |
| `blend_edges_overflow(.., corner, o, ..)` | the same, then `.chamfer_corner(corner).overflow(o).build(..)` |
| `largest_fillet_radius(m, s, e, up, t)` | `r.round([e], 1.0).largest(m, s, Vary::Scale, up, t)` |
| `largest_fillet_radius_all(.., &e, ..)` | `r.round(e, 1.0).largest(.., Vary::Scale, ..)` |
| `largest_fillet_radius_overflow(.., o, ..)` | `r.round(e, 1.0).overflow(o).largest(.., Vary::Scale, ..)` |
| `largest_fillet_distances(.., e, f, d1, d2, ..)` | `r.edge(e, BlendSection::RoundDistances { .. }).largest(.., Vary::Scale, ..)` |
| `largest_chamfer_distance(.., e, spec, ..)` | `r.edge(e, spec).largest(.., Vary::Scale, ..)`, the spec at measure 1.0 |
| `largest_chamfer_distance_overflow(..)` | the same, with `.chamfer_corner(corner).overflow(o)` before `.largest(..)` |
| `largest_chamfer_distance_all(.., &specs, ..)` | one `.edge(e, spec)` per spec at measure 1.0, then `.largest(.., Vary::Scale, ..)` |
| `largest_chamfer_distance_all_overflow(..)` | the same, with `.chamfer_corner(corner).overflow(o)` before `.largest(..)` |
| `largest_law_radius(.., &c, &law, at, ..)` | `r.chain(c, BlendSection::RoundLaw(law)).largest(.., Vary::Law(at), ..)` |
| `largest_law_scale(.., &c, &law, ..)` | `r.chain(c, BlendSection::RoundLaw(law)).largest(.., Vary::Scale, ..)` |
| `largest_law_distances(.., size, ..)` | `r.edge(e, BlendSection::DistanceLaws { .. }).largest(.., vary, ..)` |
| `blend_limit(m, s, &sizing, up, t)` | the request the sizing named, then `.limit(m, s, vary, up, t)` |
| `blend_seat(m, s, &sizing, up, t)` | the request the sizing named, then `.seat(m, s, vary, up, t)` |
| `BlendSizing` | the request itself, read with `.limit`, `.largest` or `.seat` |
| `LawSize::At(at)`, `LawSize::Scale` | `Vary::Law(at)`, `Vary::Scale` |
| `DistanceLawSize::OnFace(at)`, `OnOther(at)`, `Scale` | `Vary::OnFace(at)`, `Vary::OnOther(at)`, `Vary::Scale` |
| `Blend::Round(rad)`, `Blend::Chamfer(spec)`, `Blend::RoundDistances { .. }` | `BlendSection::Round(rad)`, `BlendSection::Chamfer(spec)`, `BlendSection::RoundDistances { .. }` |

Under `Vary::Scale` the reading is the factor on every length as asked. A
spec "at measure 1.0" is `Symmetric(1.0)` or an `Angle` of distance 1.0,
so the factor is the distance the old call read; a `Distances` spec is
read as given, the factor scaling both of its distances.

- **The checked builds name edges two ways.** `BlendRefusal::edges` lists
  every edge the request refuses, in request order, so the request without
  them builds. `BlendRefusal::culprits` lists the edges the error describes,
  in request order: the two whose bands overlap, the edge whose ball does
  not sit on its faces, or the first edge the build refuses with the
  earlier edges it meets. The old `fillet_edges_checked`,
  `fillet_edges_corner_checked` and `chamfer_edges_checked` named these
  same edges in their `edges`, so read `culprits` where code read `edges`
  from those calls. On a thin plate whose top and bottom rounds overlap,
  `edges` names the uprights and `culprits` the overlapping pair.
  `BlendRefusal` is `#[non_exhaustive]`: read it, don't build it.
- **A single edge builds as many do.** `fillet_edge`, `chamfer_edge` and
  their one-edge kin had a construction of their own; the request builds
  one edge the way it builds several, so a one-edge result can differ in
  face split or last bits from what those calls gave.
- **`ogeom_algo` re-exports.** `ogeom_algo::{Spacing, interpolate,
  approximate, approximate_within}` are `ogeom_geom::fit::` and
  `ogeom_algo::single_precision_quantum` is `ogeom_mesh::`. The
  `ogeom::algo::` paths are unchanged.
- **Unchanged:** `FilletCorner`, `ChamferCorner`, `RadiusLaw`,
  `RoundProfile`, `Chamfer`, `fillet_faces`, `fillet_sheet_edges`,
  `blend_faces`, `analyse_blend` and `make_blend_surface`.
