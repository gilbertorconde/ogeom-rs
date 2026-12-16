# ADR 0002: Tangency and curvature to a face along a guide rail

- **Status:** accepted (#1741).
- **Scope:** `ogeom-offset` guided lofts, through
  `make_guided_loft_surface_with_rails`. Two-rail sweeps are out of scope (§5).

## 1. Context

A guided loft's skin can already meet a face across an end section,
tangent (#1818) or with its curvature (#1842, #1843). Modelers also let a
guide take a condition: the skin meets a face along the guide, tangent to
it, so a loft between two faces blends into both along its sides. The
usual choices per guide are none, normal to the profile, a direction, and
tangency to the face the guide lies on. Some add curvature.

## 2. Decision

A guided loft takes a condition per side rail: the first guide, through
every section's first point, or the last, through every section's last
point. Sections are open. The condition is tangency (G1) or curvature
(G2) to a face whose boundary holds the guide. Sections being open, the
loft closes no solid, so there is no solid form.

- **Side rails only.** Along an interior guide, or any guide of closed
  sections, the skin lies on both sides of the guide. A face meeting it
  there would overlap the skin, so a rail condition with no guide through
  the sections' first (last) points, or with closed sections, is refused
  by name.
- **Tangency to a face.** Along the rail, the skin's derivative across it
  (along the sections) lies in the face's tangent plane at every point,
  between the sections as on them. It points away from the face's material
  at the first guide and into it at the last, as an end condition does at
  the first and last sections.
- **Curvature to a face.** Tangency, and the skin's normal curvature across
  the rail is the face's, at every point. This is built where the face does
  not curve across the rail: a plane; a cylinder or cone whose sections
  cross the rail along the axis or the rulings.
- **Magnitude.** The sections set the skin's speed across the rail, as the
  guides set it across a conditioned end, so a rail takes no magnitude.
- **API.** A rail takes a `RailContact`: free, tangent to a face, or
  curvature to a face. The ends keep `LoftContact`, and must be free where
  a rail holds a condition (§5).
- **Other per-guide conditions.** Normal to the profile and a direction
  along a guide are not built in this step; `RailContact` has no such
  variants, so they cannot be asked for.

## 3. Construction

The Gordon sum is made Hermite across the guides at a conditioned rail,
as #1818 made it Hermite across the sections at a conditioned end. With
`P(u, v)` the sections blended across (`sum C_k(u) L_k(v)`), the skin is
`S = P + sum_j D_j(v) M_j(u) + D_T(v) N(u) (+ D_R(v) K(u))`. The guides'
functions `M_j` interpolate at the guides and leave a conditioned rail
level (to second order for curvature). `N` is naught at every guide,
with slope one at its rail, and level at the other side where that side
holds a condition too (where it is free, nothing is asked of it there); `K`
carries a
second derivative the same way. `D_j` is guide `j` less the sections'
interpolation of its crossings, as before, and `D_T = T - P_u(u_rail, .)`,
`T` the slope row below. Then at the rail `S_u = P_u + D_T = T` for every
`v`, and `S_uu = R` where a second row `R` is set. The guides stay
exact (`N` and `K` vanish on them). On section `k`, `D_T(v_k)` is `T(v_k)`
less the section's own slope at the rail: the part of it taken out below.

The slope row along rail j is built from fields that are linear in the
rail's homogeneous points (A, W) and tangent to the face at every point of
it:

| Face | Fields |
|---|---|
| plane | its frame's two axes |
| cylinder | a × (A − W·o), a |
| cone | a × (A − W·k), A − W·k |
| sphere | x̂ × (A − W·c), ŷ × (A − W·c), ẑ × (A − W·c) |

Here a is the unit axis, o a point on it, k the apex and c the centre. The
row is T = α(v)·(A, W) + Σ s_m(v)·e_m, where α and s_m are splines across
the sections interpolating each section's data at its crossing. At a point
x = A/W of the rail, A_u − x·W_u is then Σ s_m·e_m, which lies in the
tangent plane. So the skin's slope across the rail lies there exactly, at
every point.

The fields are read at the guide's own points, which the face's boundary
holds to within the face's tolerance. On a plane, a cylinder or a sphere
the tangent plane at such a point is the one at its foot on the face. On
a cone `A − W·k` tilts off it by about that tolerance over the distance
to the apex, so there tangency is exact to the face's tolerance.

At section k's crossing, its own homogeneous slope (c, γ) along the rail
and the rail's point (A, W) there give α_k = γ/W and r_k = c − α_k·A. On
a plane, cylinder or cone the fields are square to each other and
s_m = r·e_m / |e_m|². On a sphere, with q = A − W·c, s = q × r / |q|² is
the least vector whose s × q is r's part square to q. What no field
holds, r's part along the face's normal, is taken out: the section must
cross the rail within the face's tangent plane. It moves the skin off
the section by at most its size times N's largest coefficient over the
section's least weight. These moves are summed over both rails and both
rows; if the sum exceeds a confusion, the section is refused by name, a
closed-form bound as at the ends. The sections are held within that
bound, not exactly, and the finished net is still proved to hold every
section and guide within ten confusions.

A torus has no tangent fields linear in the point, and a free-form face
has no exact ones. Both are refused by name.

Curvature uses a second-derivative row of the same form,
α₂·(A, W) + Σ s_m·e_m, read from the sections' homogeneous second
derivatives at the rail. Then A_uu − x·W_uu lies in the tangent plane,
and with x_u there already the skin's second derivative across has no
normal part. On a plane every direction is flat. On a cylinder or cone
the face is flat only along the axis or the rulings, so the slope row
keeps the field along them alone: a section crossing with a part round
the axis is refused by the same bound. A sphere or torus curves across
the rail and is refused by name.

The direction away from the face's material is read at each section's
crossing, from the section's own direction in the tangent plane. Between
the sections it is proved: the determinant of the face's normal field
(a plane's normal, a sphere's A − W·c, the product of a cylinder's or
cone's two fields), the rail's homogeneous tangent W·A_v − A·W_v and the
slope across W·A_u − A·W_u is a polynomial on the skin's net along the
rail. Its Bernstein coefficients, rounding bounded and refined, all of
one sign show the slope across never turns over the rail, never
vanishes, and the rail never stands still. The fold proof the ends use
does not show this: it compares the skin's derivative with the free
skin's, not with the rail.

## 4. Oracles

These are closed forms:

- a skin hung between two planes, tangent to both along its side rails:
  its normal along each rail is that plane's normal;
- a skin rolling off a cylinder along a ruling: its normal along the rail
  is the cylinder's;
- curvature on a plane: the skin's second derivative across the rail has
  no normal part.

Each has a control built without the condition, whose normal leaves the
face's.

## 5. Not in this step

- **Two-rail sweeps.** A rail condition there would need a correction
  across the profile that this construction does not have.
- **Corners.** A rail condition and a section end condition at the same
  corner need a matching twist there. Every end section meets both side
  rails at corners of the skin, so a rail condition with any end
  condition is refused by name.
- **Normal to the profile, or a direction, along a guide.** Not in
  `RailContact`.
- **Fans off a curved rim of a plane.** A plane's fields are its two
  constant axes, so sections leaving a curved rim square to it are
  blended in fixed components and may cancel between the sections; the
  turn proof refuses that. A rotation field `n × (A − W·o)` would not help
  in general: it needs a centre the rail does not give, and the slope
  across still blends in fixed fields.
