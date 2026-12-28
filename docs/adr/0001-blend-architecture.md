# ADR 0001: One blend model for fillets and chamfers

- **Status:** proposed (#902). The behavioural questions are settled by survey (§13).
- **Scope:** `ogeom-fillet`: edge rounds, chamfers, asymmetric and variable
  sections, vertex blends. Face–face blends (`blend_faces`) and sheet rounds
  follow later and are out of this record's first steps.

## 1. Context

`ogeom-fillet` is 40 files and about 51,600 lines, with about 650 refusal
sites. It has had 187 commits since 2026-10-01, 77 of them `fix(fillet)`.

- **Wrong solids:** in the last two release cycles it has built wrong solids
  that `check` passed: #713/#839, #846, #868/#871, #843.
- **Order and radius dependence:** results depend on the order the edges are
  asked in, and on the radius (#838, #809, #878).
- **Speed:** it is slow (#870).
- **Refusals:** it refuses simple parts. The stepped bracket in #902 is one:
  chamfering every edge gives a concave bevel hanging past both side faces,
  unbevelled side profiles and inconsistent vertex facets, and filleting
  every edge doesn't build.

What the code does today. Each fact is checked against `main`; files are
under `crates/ogeom-fillet/src/`.

- **Edge by edge, against a changing solid.**
  - `fillet_edges_own` (`fillet.rs`) builds the bands of edges that share a
    vertex one after another, each against what the last one left. Its
    comment says so: the order the edges were asked in decides everything
    else.
  - Chamfers apply one boolean per wedge in request order
    (`chamfer_edges_with_own`, `chamfer.rs`).
  - The request is sorted into a canonical order only when a signed or cusp
    corner exists (`fillet_edges_meeting`).
- **Ends and corners as a catalogue.** Each configuration has its own
  construction, its own refusals and its own cell cut and re-sew:
  - corners: setback, mixed and signed (`setback.rs`), cusp (`cusp.rs`), one
    edge left sharp (`sharp.rs`), ball-and-block (`corner.rs`),
    chamfer-facet (`chamfer_corner.rs`);
  - junctions where creases turn (`junction.rs`);
  - a ball on a far edge (`rolled.rs`), a staircase (`stepped.rs`), a contact
    changing kind along the edge (`carried.rs`), a strip taken off whole
    (`consumed*.rs`), a section shrinking to a pole (`pinched.rs`);
  - cut-off-flush ends (`cut_off_bands`, `fillet.rs`).

  A configuration outside the catalogue is refused, or built wrong where a
  case is misapplied.
- **Many rebuilds per request.**
  - A request costs one corner boolean, at least two booleans per "round" of
    vertex-disjoint edges, about ten per junction corner, one cut and one
    full re-sew per special corner, and two booleans per cut-off.
  - Retry ladders multiply this by up to six: exact rims, then fitted rims;
    crossed junctions, then flush, then none.
- **Validation after the fact.** Corner patches are fitted by iterative net
  refinement, up to 135 controls, with hold passes and 202-control nets
  (`fill_n.rs`). Each is then measured against a region and refused if it
  strays. Soundness rests on those checks being complete, and they have not
  been.
- **Planar chamfers share the curved machinery.**
  - Planar chamfers use the shared wedge-and-boolean scaffolding.
  - Where a bevel meets a round, they go through a cell cut, an N-sided G1
    patch and a re-sew (`blend.rs`, `CornerEnd::Bevel`).
  - A chamfer of a polyhedral part is an exactly solvable plane problem, yet
    it can be slow, flaky or refused.

## 2. Decision

Replace the case catalogue with **one blend model**, built in fixed phases
from the **original solid and the whole request at once**:

```
request ─► P0 normalise & classify ─► P1 sections & contact curves (per edge, on the original solid)
        ─► P2 setbacks & ends (per face corner, by intersection) ─► P3 vertex blends (one method)
        ─► P4 one assembly (trimmed faces + strips + vertex patches, sewn by known adjacency)
        ─► P5 independent guards (check, region, overhang)
```

The model rests on one topological fact, the **face-setback structure**,
shared by every blend kind:

- Every original face shrinks to the region inside its **setback curves**:
  the contact curves of the blends on its edges, or the edge itself where
  the edge is not blended.
- Every blended edge becomes a **strip** between its contact curves on its
  two faces.
- Every vertex where blended edges meet becomes a **vertex blend** bounded
  by the strips' end sections and the faces' setback corners.

This is the polyhedral bevel and the setback vertex blend of Várady and
Rockwood [5, 6], made the backbone of the whole operation. The topology of
the result is known from the request alone, before any geometry is
computed. That pseudo-topology is the same idea as the SMLib fillet
executive's "fillet brep" built ahead of geometry [14].

**Exact polyhedral chamfers are the first phase delivered.** They prove the
backbone at no geometric risk (§5).

## 3. Semantics: what a request means

A request is a set of `(edge, section)` pairs. A section is one of:

- a circular round of radius `r`;
- a conic round with distances `d1`, `d2` and a shape parameter (#877);
- a chamfer with distances `d1`, `d2`, or a distance and an angle;
- any of these varying along the edge under a law.

The result is defined as a function of the set, not of a sequence, as
follows.

1. **Contact curves.**
   - A blend's contact curve on face `F` is where its section touches `F`:
     - for a round, the rolling ball's contact, so the spine is where the
       two faces' offsets meet [2, 4];
     - for a chamfer, the line or curve at the given distance from the edge,
       measured on `F`.
   - On a plane beside a straight edge it is a line parallel to the edge.
     On curved faces it is the marched contact the crate already computes.
2. **Setback corners.**
   - Where two edges of `F` meet at a vertex `v`, the face's setback corner
     `S(F, v)` is where their contact curves on `F` meet.
   - An unblended edge contributes the edge itself, at distance 0.
3. **Strips** run between `S(F1, v)` and `S(F1, w)` on one side and
   `S(F2, v)` and `S(F2, w)` on the other, for an edge `vw` between faces
   `F1` and `F2`. Their ends are where the section sweep meets the vertex
   blend.
4. **Vertex blends** fill the polygon of setback corners around `v`, by the
   rules settled in §13:
   - **Chamfers:** a planar facet wherever the setback corners are
     coplanar, always so where three bevels meet. Otherwise one patch
     through them, not a triangulation.
   - **Rounds:** a sphere where an equal-radius convex or concave trihedral
     corner allows one. Otherwise one n-sided G1 patch (§4.4).
   - **No setback** beyond the bands' own ends unless the request asks for
     one, with its distances.
5. **Admissibility.** A request fits when:
   - every face's setback curves leave it a simple region, so no setback
     curves cross and no shrunk face inverts;
   - every strip's contact curves stay on their faces;
   - every vertex polygon is non-degenerate.

   These predicates are the domain. `largest_fillet_radius` and
   `largest_chamfer_distance` become their exact boundary, not a separate
   search. Outside the domain the request is refused by name, naming the
   face or vertex that collapses.
6. **Chamfers and rounds in one request** compose as two features: the
   chamfers first, as one set, then the rounds, as one set, on that result
   (§13, question 3). Each kind is order-free within itself, and the order
   of the kinds is fixed, so the request's order never matters.

Rounds have a global reference semantics: rounding every convex edge is the
morphological opening by a ball of radius `r`, and filleting every concave
edge is the closing [3]. This is the **oracle** for tests on pure-convex and
pure-concave regions. It is not the construction. It has no meaning for
mixed vertices or partial requests, and building it is far costlier than the
local model.

## 4. Architecture

### 4.1 P0: normalise and classify

- **Chains.** Group tangent-continuous edges into chains, so a chain is one
  strip with one section law.
- **Vertex classes.** Classify every vertex as `N × M` (N edges, M blended),
  with the count of convex, concave and tangent edges. This is the
  classification commercial systems publish for vertex blends [7, 14]. It
  selects the vertex method in P3 and nothing else; no geometry is decided
  by class.
- **Stable keys.** Give every element a key derived from the geometry and
  topology of the input, not from request order. All iteration below runs in
  key order, which makes the result bit-identical under any permutation of
  the request.

### 4.2 P1: sections and contact curves, per chain, on the original solid

- Each chain's section is solved against the **original** faces. Nothing
  built in P1 changes the solid another chain sees, so order independence
  holds by construction, not by sorting.
- **Exact where a closed form exists.** Plane–plane is a cylinder (round) or
  a plane (chamfer); plane–cylinder and plane–cone coaxial are a torus; and
  the other closed forms in `support.rs` (`planar_seat`, `revolved_seat`),
  `fillet.rs` (`section_at`) and `asym.rs` (`seated_conic`, `conic_pieces`).
- **Marched otherwise.** `march.rs` (`march_blend`, `march_blend_law`,
  `seat_section`) and `pair_marched.rs` (`pair_seat`) already take two
  surfaces, a section law and a guide, and return the spine and contacts in
  each support's own parameters. They need no topology.
- **Strips are extended.** Each strip is computed past its edge's ends far
  enough to reach its vertex blends, as the SMLib sheets are made "way long"
  [14]. Its true ends come from P2, not from the section solver.

### 4.3 P2: setbacks and ends, by intersection

- On each face, intersect neighbouring contact curves to get the setback
  corners `S(F, v)`. On planes this is a 3×3 linear solve. On curved faces
  it is a curve–curve intersection in the face's parameter space.
- A blend ends where its contact curve meets:
  - another blend's contact curve on the same face (a setback corner);
  - the face's boundary (an unblended neighbour edge);
  - a face it was not seated on (roll-over: the contact leaves its face).

  This is one intersection query per end, not a case. The kind of end only
  labels the result.
- **Roll-over** is first refused by name, as today, then handled in a later
  phase. The strip continues on the new face with the contact re-seated
  there, the cliff-edge and roll-over geometry of [14, 15].
- **Admissibility predicates (§3.5)** are evaluated here, on curves and
  corners, before any surface is built. A request that fails them is refused
  with the colliding pair named. Nothing is built and then measured.

### 4.4 P3: vertex blends, one method with stated exact cases

Every vertex blend is a hole bounded by the strips' end sections and the
faces' setback curves near `v`. Its boundary is closed and its corner data
consistent by construction, because each corner is a setback corner shared
by exactly the two curves that meet there.

1. **Exact cases, chosen by geometry, not by catalogue:**
   - **Planar facet:** chamfers whose setback corners are coplanar, always
     so where three bevels meet.
   - **Sphere:** equal-radius rounds at a trihedral vertex where one ball
     touches all three faces. That is today's ball-and-block corner, kept as
     a special value of the general method.
   - **Torus or plane continuation:** a tangent `2 × 2` vertex, where one
     strip continues the other.
2. **General case:** one n-sided G1 patch interpolating the strips' end
   sections and the faces along the setback curves.
   - The method is a ribbon-based transfinite patch [8, 9], or Gregory's
     n-sided patch [10, 11] for n ≤ 6.
   - It is evaluated, or fitted once at a fixed resolution with the residual
     reported. It is not refined until a check passes.
   - Its hole is the strips' natural ends: each strip ends on its surface
     through its two faces' setback corners (skew where those stand at
     different stations), so the hole's corners are the setback corners.
   - The patch is Kato's blend of the sides' ribbons over the triangle.
     Each ribbon leaves its side along a cross tangent in the strip's
     tangent plane, its ends fixed by the corners and its slopes there
     making the two ribbons' twists agree in the face both strips touch,
     and bends as the strip does, so that near its side it keeps to the
     strip's own continuation. It takes each side's tangent plane exactly,
     however the strips' curvatures at a corner disagree (see the amendment
     below).
   - The face carries it as a clamped bicubic B-spline taking the exact
     patch at a fixed net of points and its cross-boundary derivatives
     along the sides, closest at the corners. Its gap and tangency to every
     strip, and its region, are measured on that B-spline, never assumed
     from the exact patch.

   Setbacks are the knob Várady and Rockwood give for patch quality: larger
   setbacks give rounder patches and fewer bad corner angles [5, 6]. They
   are applied only where the request asks for them, with its distances
   (§13, question 2).
3. **Chamfers at vertices of more than three bevels:**
   - The facet is planar where the setback corners are coplanar.
   - Otherwise the corner is one patch through them, never a
     triangulation (§13, question 1). It is G0, not the general case's G1
     patch (see the amendment below): the bilinear patch at four corners,
     the corners' Wachspress blend at five or more.

### 4.5 P4: one assembly

- Every original face is trimmed once, along its setback curves.
- The strips and vertex blends are built as faces whose boundary edges are
  the setback curves and section curves computed in P2.
- The shell is assembled by **known adjacency** from the P0 pseudo-topology:
  each new edge is created once and shared by its two faces. No tolerance
  sewing searches for matches, and no boolean runs on the local path.
- The one boolean that remains is for **non-local** blends [12]: a strip
  that, extended, crosses a face that is not its neighbour (a fillet
  reaching a boss). The strip set is closed into a blend solid and one
  boolean is applied (the "sheets then one boolean" design, §9 B). The
  first steps refuse it by name, as non-local; it is a later phase.

### 4.6 P5: independent guards

These are kept, and kept independent of the construction:

- `check`, and orientation consistency of every new face.
- **Region:**
  - every convex strip and vertex blend lies inside the original solid;
  - every concave one lies inside the solid's closing at the largest radius
    asked, within the fill tolerance;
  - every vertex blend lies inside the convex hull of its boundary
    ribbons' region.

  These bounds come from the semantics in §3, not from per-case cells.
- **No overhang:** no new face looks down past its strips' contact normals
  by more than the fill wobble.
- `analyse_blend` on every strip and vertex blend: gap, tangency within
  2e-4 rad, curvature where G2 is asked.

A guard that fails is an engine bug and refuses the request. It is never the
way the engine searches for a working construction.

The region guard proves faces, not samples:
`ogeom_algo::certify_face_within` bounds every face over rectangles of its
parameters by the convex hull of its exact B-spline form there, splitting
what it cannot clear, against the region as half-spaces under maxima and
minima. Its one input from the mesher is the trim, read from the face's
chart rings drawn within a chord.

## 5. Polyhedral fast path: exact chamfers (prototype result)

A throwaway prototype (Python, not committed) built the §3 structure for
planar solids. Per face and vertex it solves for `S(F, v)` (three planes),
then builds:

- shrunk faces;
- edge quads, which are planar because the two setback lines are parallel to
  the edge;
- vertex polygons.

It checked the result: closed (volume independent of the origin), no two
triangles crossing, and exact volumes. On a stepped bracket like #902's
(profile 60 deep, plate 6 thick, step to 16, block to 30, 80 long; 16
vertices, 24 edges, all 3-valent):

| request | result | time (Python) |
|---|---|---|
| every edge, d = 1, 2, 3 | valid, closed, 0 crossings; every edge bevelled, side profiles included; a triangular facet at every vertex, the mixed ones included | ≈ 4 ms |
| every edge, d = 4.9 | 13 crossings: past the domain, since the 6-thick plate admits d ≤ 3, and detected | ≈ 4 ms |
| the concave step edge alone, d = 2 | ends flush with both side faces; volume 69,760 = 69,600 + d²/2 × 80, exactly | ≈ 3 ms |
| asymmetric distances 1 / 2.5 | valid, closed | ≈ 4 ms |
| five random halves of the edges | all valid and closed | ≈ 3.5 ms each |

- **Order independence.** The construction reads a function of
  `(edge, face)`, never a sequence, so every permutation of the request
  gives the same solid.
- **No booleans and no fitting.** Every coordinate is a 3×3 solve.
- **The domain** is the face-polygon offset staying simple plus the facets
  staying non-degenerate. Both are exact predicates, and the largest distance
  is computable in closed form per face.

Planar-faced requests whose sections are all chamfers take this path
outright. That covers the #902 bracket's chamfer-all-edges case and every
chamfer of a prismatic part.

**Rounds on polyhedral parts** use the same backbone with exact geometry:

- **Strips:** cylinders, between tangent lines at `r · cot(α/2)` from the
  edge for an interior dihedral angle `α`.
- **Vertices:** spheres where one ball fits; otherwise the §4.4 patch.

Their oracle is the closed-form section area along each strip, plus the
opening and closing reference [3] on pure-convex or pure-concave parts.

## 6. Soundness by construction

| Failure seen | How the design rules it out |
|---|---|
| Order and radius dependence (#838, #809, #878) | P1 reads only the original solid. Every phase iterates in stable-key order. No phase depends on another chain's output except through P2's symmetric intersections. |
| Blend past a face's side over air (#868, #871) | A contact curve that leaves its face is an end found in P2. The strip is trimmed there, or roll-over is refused, before any surface exists. There is no "run off and cut later". |
| Corner patch outside the solid (#713, #839, #846) | The vertex hole's boundary and region are fixed before the patch. Exact cases need no fit. The general patch is evaluated or fitted once against known corner data, and P5 measures it independently. |
| Feature lost inside a corner cell (#843) | No cells are cut: faces are trimmed along curves, so nothing inside a box is discarded. |
| Concave bevel past both side faces, unbevelled profile edges, inconsistent facets (#902) | §5: the face-setback structure gives every edge its quad and every vertex its facet by one rule. |
| Fill nets refined to 202 controls, then checked (#870) | Exact cases need no fitting. The general patch has one fixed resolution with its residual reported. |

## 7. Complexity targets

- **P0–P2:** `O(E + V)` local work, plus one march per curved chain. The
  march's cost is the solver's, unchanged.
- **P3:** constant work per exact vertex. One patch per general vertex, at a
  fixed resolution.
- **P4:** one trim per face and one assembly: `O(F + E + V)`.

Targets, release build:

| Case | Target |
|---|---|
| Chamfer every edge of a 50-edge prismatic part | under 10 ms |
| Round every edge of a 50-edge prismatic part | under 1 s, as #902 asks; analytic strips and sphere or single-patch corners make well under 100 ms reachable |
| Curved chains | bounded by the march; no retry ladders and no whole-request reruns |

## 8. How #877 and variable radii fit

- **The section is the only per-edge law.**
  - #877's asymmetric distances and conic profiles (`asym.rs`,
    `asym_law.rs`, merged through #898) become section laws in P1. A conic
    section's contact curves sit at `d1` and `d2` on the two faces.
  - Asymmetric chamfers are a chamfer section with two distances. The
    prototype already builds them on the polyhedral path.
  - Variable radius is a section whose parameters follow `RadiusLaw`
    (`law.rs`) along the chain.
- **P2–P5 never look inside a section.** Setback corners are where contact
  curves meet, whatever made the curves. The vertex patch interpolates
  whatever ribbons the strips present.
- **One open semantic question:** what a chamfer meeting a round at one
  vertex should look like (§13).
- **Coordination:** the #729 agent's #877 work keeps landing on the current
  path. Its section math (`seated_conic`, `conic_pieces`, the law) moves
  into P1 unchanged. Its end and corner handling (`after_symmetric`, corner
  routing in `blend.rs`) is what retires.

## 9. Alternatives weighed

- **A. Keep extending the catalogue.**
  - Rejected. Each case adds constructions, refusals and checks. The wrong
    solids came from cases misapplied or checks incomplete, and order
    dependence is inherent to sequential application.
- **B. Blend sheets, then one boolean or merge** (the SMLib executive's
  global merge [14]).
  - Strong on generality: non-local blends fall out.
  - Booleans on blend sheets meet near-tangent faces at every contact curve,
    which is the hardest input a boolean has. The result's topology is
    discovered, not known.
  - Kept as the P4 fallback for non-local blends only.
- **C. Morphological offsets** (opening and closing [3]).
  - Exact rolling-ball semantics for whole regions.
  - Undefined for mixed vertices, partial requests, chamfers and asymmetric
    sections. Needs exact solid offsetting, which is costlier than the
    blends themselves.
  - Kept as the test oracle.
- **D. Implicit or potential blends** [16].
  - Smooth vertex blends for free, but they don't produce the trimmed
    parametric faces a b-rep needs. Rejected.
- **E. Direct topology surgery per edge** (Euler operators, edge by edge).
  - Same fragility as A: each step changes what the next sees.
  - The adopted design is surgery done once, from the precomputed
    pseudo-topology.

## 10. What is reused and what retires

Classes from a survey of `main`.

**Reused unchanged or nearly:**

| File or function | Role |
|---|---|
| `march.rs` (`march_blend`, `march_blend_law`, `seat_section`) | Marched sections; topology-free |
| `pair_marched.rs` (`pair_seat`) | Guide where the surfaces or their offsets cross |
| `support.rs` (`planar_seat`, `revolved_seat`), `fillet.rs` (`section_at`), `ruled.rs`, `asym.rs` (`seated_conic`, `conic_pieces`), `law.rs` | Closed-form sections and section laws |
| `marched/ball.rs` (`conic_section`), `marched/band_fit.rs` (`fit_open_band`), `marched/closed_band.rs` (`fit_closed_band`) | Band fitting. Not the wedge or run-out builders. |
| `fill_n.rs` (`make_filling_n_region`) | Fitter for general vertex patches, fed consistent corner data |
| `fill_patch.rs`, `bridge.rs` | Hermite blend surfaces |
| `between.rs`, `support.rs` (`ball_fits_by`, `bands_clear`) | Admissibility predicates, read on the original solid |
| `fits.rs` | Domain boundary, reworked onto the §3.5 predicates |
| `analyse.rs` | P5 measurement |
| `setback.rs` (`certify_within`, `least_setbacks`) | Closed-form corner maths |
| `corner_curved.rs`, `turned_pole.rs`, `chamfer_marched.rs` | Section and chart utilities |

**Retired in steps:**

| File | Case |
|---|---|
| `setback.rs` (corner constructions), `cusp.rs`, `sharp.rs`, `corner.rs` (the corner booleans, not its frame helpers), `chamfer_corner.rs` | Corner catalogue |
| `junction.rs`, `carried.rs`, `rolled.rs`, `stepped.rs`, `consumed*.rs`, `pinched.rs` | End and junction catalogue |
| `fillet.rs` (`cut_off_bands`, the round/retry orchestration), `chamfer.rs` (sequential wedges), `blend.rs` | Sequential orchestration |

What these do correctly today becomes corpus cases for the new path.

## 11. Migration plan

Every step keeps the current public API. A step routes a class of request
to the new engine only when that class's corpus passes there. Everything
else stays on the current path.

- **M1: polyhedral chamfers.**
  - New engine for requests whose faces are all planar and whose sections
    are all chamfers, symmetric or asymmetric.
  - Oracles: exact volume (divergence over the built faces, against an
    independent plane-arrangement volume), closedness and no crossing, and
    every permutation of the request bit-identical.
  - Ships with the #902 bracket chamfer case.
  - The old chamfer path stays for curved faces.
- **M2: request model and P0–P2 for planar faces with rounds.** Exact
  cylinder strips. Sphere and planar exact vertices. The general vertex
  patch of M4, brought forward (see the amendment below).
  - Corpus: box, L, T, U, stepped block, the #902 bracket fillet-all-edges,
    mixed rounds and chamfers.
- **M3: curved faces.** P1 on `march.rs` and `pair_marched.rs`. P2
  intersections in face parameter space. The plate with a boss, tangent and
  not (the #868 and #878 families).
- **M4: the general vertex patch** (ribbon-based transfinite or Gregory),
  replacing iterative fill refinement for vertex holes. Its three-sided
  case for rounds lands before the M2 switch; more sides and other
  sections follow here.
- **M5: roll-over and non-local blends.** Roll-over re-seats the contact on
  the new face. Non-local blends go through the one-boolean fallback.
- **M6: retire old paths,** file by file, once no routed class reaches them.
  The real-world check (Voron 2.4, DoomCube) runs at every routing change.

**"Keeps every currently correct result"** means that every case the current
tests accept passes on the new path within its oracle. Bit-identity to the
old path is not promised where the old construction was a fitted patch,
since the new one is exact or fitted differently. It is promised for
closed-form strips (cylinders, tori), which both paths build exactly. A case
the old path refused may now build. A case the old path built and the new
one refuses is a migration blocker.

### Amendment: the general patch before the M2 switch (#902)

M2 first plugged the fixed-resolution `make_filling_n_region` patch into
unequal-radius and mixed convex and concave corners. On the corpus it missed
the bands' fit target (2e-4) at every such corner, with either hole: skew
strip ends, or square ends with conic trims on the faces. The patch stood up
to 0.29 outside the box, or met its strips up to 9.5e-3 rad off tangent;
refining its net did not mend it.

The cause is twist incompatibility. At a hole corner two strips of
different radius or sign meet, both tangent to the same face. A G1 patch's
shape operator there must be symmetric, which asks
`k_A (t_A . c_A)(c_A . t_B) = k_B (t_B . c_B)(c_B . t_A)` of the two
cylinders' curvatures `k` and circumferential directions `c` along the hole's
sides `t`. Different radii or signs break it, and the normal part of the
mismatch cannot be mended by any choice of cross tangents. A least-squares
polynomial fill cannot take both supports' tangent planes there; a
Gregory-type patch exists to.

So the three-sided case of M4's patch moves ahead of the switch, with the
natural hole at every corner (§4.4). Mixed and unequal corners stay on the
old path until it meets 2e-4 at a fixed resolution, and the switch waits for
the whole corpus, as before. At corners of radii 1, 1.5 and 2 and of 1, 3
and 2 (#713's) and at an L-prism's mixed corner, the B-spline at a net of 33
meets its strips within 6.7e-5, 7.7e-5 and 5.5e-5 rad and 4.3e-6, 6.4e-6
and 2.2e-6 in position, and is proved inside its region. Straight ribbons
stood the 1, 3 and 2 corner 3.0e-4 past a face: off a strip tangent to a
face, a straight line crosses it, so each ribbon bends as its strip does. A Gregory patch converts exactly to rational Bézier form,
but with base points at its corners (weight zero there), which a
tensor-product B-spline kernel cannot evaluate. The interpolated form is
taken instead, its error measured on it.

### Amendment: chamfer corners are G0 (#902, M4)

§4.4 had the off-plane chamfer corner built as the general case with
straight sections, on the round side's transfinite patch. That patch meets
each side's support tangent along the side, which a round's hole allows:
at each hole corner the two strips are tangent to the face they both touch,
so their tangent planes agree there. A chamfer's hole does not. At each
corner two bevels meet on a face at an angle, and their planes share no
tangent plane at that point, so no surface is tangent to both. On a
rectangular pyramid's apex chamfered on its four slant edges the patch, its
supports the bevels, misses the bands' fit target in angle, as it must.

A chamfer is G0 everywhere, between its bevels and its faces alike, so its
corner patch is G0 too: it takes each bevel's end segment exactly and need
not meet the bevels tangent.

- **Four corners:** the bilinear patch through them. Its four sides are the
  segments between them, it lies in their hull, and it halves their
  tetrahedron, which gives an exact volume oracle (#952). SMLib builds the
  same corner [14].
- **Five or more:** the corners blended by the Wachspress coordinates of
  the regular polygon of as many corners, `S(x) = sum_k l_k(x) P_k`. On each
  side of the polygon the coordinates are its two corners' alone and linear
  between them, so the patch takes each straight side exactly; on a square
  they are bilinear, so four corners give the bilinear patch again; where
  the corners are coplanar the patch is their plane. The face carries it as
  the round side's five-or-more patch is carried, a clamped bicubic
  B-spline on each side's sector, its pole at the polygon's centre,
  neighbours sharing their line exactly; its miss from the exact blend is
  measured and held to the bands' fit target.
- **P5:** the patch is proved within the material every face at its vertex
  bounds.
- **A curved bevel there:** its end is where its surface meets the plane
  through its two corners and the hole's middle (a cone's conic), and the
  patch takes curved sides by adding each side's departure from its chord,
  weighted by its two corners' coordinates. On side `i` the sides beside it
  stand at an end of theirs, where a curve meets its chord, so every side is
  taken exactly; on a square this is the bilinearly blended Coons patch.

### Amendment: what M6 refuses by name (#902, M6)

When M6 deletes the old paths, the engine builds a request or refuses it
by name. The rule: refuse only what the mainstream applications refuse as
well (the survey below, of their public documentation); build the rest.

**Pieces of one edge asked with different chamfers.** A boolean or an
import can leave one edge of the form as several edges that continue each
other: collinear, or pieces of one curve, meeting at a vertex of no other
edge. Asked alike, the pieces chamfer as the one edge (the seam layer on
planes, #915). Asked with different chamfers:

| Application | Different sizes on edges that continue each other |
|---|---|
| SOLIDWORKS | A tangent chain takes one value ("tangent propagation"). Different sizes in one feature only for symmetric offset-face chamfers ("Multi Distance Chamfer"); the multiple-radius fillet note says sizes cannot differ on faces or loops with common edges. [help.solidworks.com, Chamfer PropertyManager; Constant Size Fillets] |
| Fusion | "Tangent Chain" is on by default; cleared, each piece takes its own selection set with its own size and the feature builds. The junction's shape is not documented. [Fusion Chamfer reference: help.autodesk.com/cloudhelp/ENU/Fusion-Model/files/SLD-REF-CHAMFER.htm] |
| Onshape | One set of distances per feature; per-edge overrides change only the direction. [Onshape Chamfer help] |
| Creo | Separate chamfer sets are allowed, with documented "transitions" where sets meet (Stop Case, Stop at Reference, Blend, Continue, Corner Plane, Intersect, Patch); Blend and Continue are shown "between two collinear chamfer pieces". Which one applies between two sets of different sizes is not stated. [Creo 9.0 help, About Chamfer Transitions: support.ptc.com/help/creo/creo_pma/r9.0/usascii/part_modeling/part_modeling/About_Chamfer_Transitions.html] |
| NX | Not documented publicly (the help sits behind a login). |
| Solid Edge | Refused within one feature: "multiple edges in one operation if they have the same setback value… you must construct separate chamfer features for each chamfer size". [Solid Edge ST6 help] |

Practice treats a chain of edges that continue each other as one edge with
one value by default. Onshape and Solid Edge refuse different sizes inside
one feature, but Fusion (separate selection sets) and Creo (separate sets,
with transitions between collinear pieces) build them, and every
application builds two chamfer features on the two pieces. No application
documents a taper between two sizes there; a size that varies along an
edge is what a variable chamfer is for. So (revised in M6: the step
replaced #1003's refusal):

- **Rule:** pieces of one edge asked with different chamfers are built, not
  refused: each piece is an edge of its own, chamfered as asked, and the
  bevels step at the vertex between two pieces, each ending on the plane
  through it square to the edge, as two features on the pieces would build.
  The step's face is the deeper bevel's end section less the shallower's;
  where two distances swapped between the pieces make the sections cross,
  it is a triangle on each face's side of the crossing, each facing the
  side whose bevel is deeper. A piece asked alone still stands for the
  whole edge (one value per tangent chain, the default above); once pieces
  are asked apart, an unasked piece stays sharp. On planes the rings build
  the step; pieces of a curved edge asked apart go to the one boolean
  (amendment "M5b"), each piece's tool ending on the plane square to the
  edge at the joint: rims on any coaxial surface of revolution (a cylinder,
  cone, sphere or torus) step on the plane through the axis, creases and
  straight edges on curved solids on their strips' closed tools. Only a
  pair no tool closes is refused by name.
- **Degenerate planar topology** (an edge bounded by other than two faces,
  as where two blocks touch along an edge; an edge closing on itself; two
  edges between one pair of vertices; a vertex whose faces close round it
  more than once, as where two blocks share only a corner in one shell)
  is refused by name. The mainstream
  applications do not model such a body, and a chamfer needs every edge
  between exactly two faces.
- **A compound holding anything but solids** (a shell, a face, a nested
  compound, or nothing) is refused by name: a chamfer cuts solids. A
  compound of solids is chamfered solid by solid (#960).
- **A rim's round as wide as its cap, or wider** (a drum's rim rounded at
  its own radius or more: the ball would touch the cap at or past the axis)
  is refused by name. SOLIDWORKS diagnoses a fillet whose radius is too
  large for the face it rounds onto [help.solidworks.com, Fillets
  diagnostics, "fillet radius too large"]; Onshape refuses a fillet larger
  than the face it lies on, reporting "radius of fillet on face too large"
  [forum.onshape.com]. No application documents a round that consumes its
  cap past the axis.
- **Rounds that no ball fits** (a ball set back past its face's far side
  along an edge that shares a face or a vertex with another of the
  request, two bands overlapping across a face they share, a plate rounded
  past half its thickness) are refused by name, as every mainstream
  application refuses a fillet whose faces cannot hold it. A request no
  engine route builds is checked before it is refused: a request of two
  edges or more as a whole (its corners read, each ball seated, no two
  bands overlapping, a concave band running past its face's side kept for
  the cut-off at that side), a request of one edge as its entry reads it
  (`request_fits` through `fillet_edges`, the ball on its two faces through
  `fillet_edge`). One failing is refused in that check's own words, or,
  where the ball rests on a narrow face's far edge, in the words the
  engine's reading of that run gives for why it does not hold. Where the
  check of a request of two edges or more blames an edge, that edge is
  built alone on a copy, at the overflow and corner the request is built
  with (#1237). If that build is refused by name, in words other than the
  request's and other than the generic refusal of a round no route
  builds, the request is refused in the edge's words: they say why its
  band does not hold, where the request's words name only its setback
  across a face. One passing is refused as a round the engine does not
  build. With M6 there is no
  other construction to hand it to. A request of two edges or more that
  passes and that no route builds is first read for why (#1237): where a
  convex and a concave round of it meet at a vertex of three edges, the
  third left sharp, and the planar engine's own reading of the setbacks
  takes a face at that vertex past one of its sides there, or the concave
  round's contact runs off one of its faces across a side (cut off), the
  refusal names that corner and that check. The corner needs the signed
  patch closing over a cut-off strip, with each edge's own end route, as
  tools of one boolean; until that layer, it is refused (#1796). Failing
  that, an edge of the request that fails, asked alone, the check of a
  request of one edge is named, in that check's words: the check alone,
  not a build of that edge, so the words say only that it fails it. Both
  readings run only on the refusal a caller is given, not on the builds a
  partial build, a blame or a largest-size reading probes, and a reading
  that fails other than by a refusal or a cancel leaves the generic
  refusal as it was.
- **Chamfers past what the part holds** (bevels whose setbacks on one face
  cross, taking it past one of its own sides: a plate 6 thick bevelled 4.9
  on every edge) are refused by name where no route builds them, the
  setbacks read as the engine reads them. A face only taken to a line or a
  point, or a bevel rolling over a narrow face that the notch builds, is not
  refused. SOLIDWORKS's chamfer diagnostics hold that chamfer faces cannot
  eliminate adjacent faces [help.solidworks.com, FeatureWorks diagnostics,
  "Chamfer"]; Fusion reports "Chamfer could not be created at the requested
  size" where a distance runs past the faces it bevels
  [forums.autodesk.com]. Before, the old facet path refused the request
  for an unrelated reason (a facet closing a concave corner).

### Amendment: M5a, the one-boolean fallback (#902, M5a)

§4.5 keeps one boolean for what the one assembly cannot place. M5a builds
it for planar chamfers first.

- **The blend solid, as convex pieces.** Each bevel takes the material
  past its plane between its edge and its two contact lines, as far as its
  setback corners: the convex hull of the edge's ends and the four corners
  (a step's corner on its own line where a face steps). Each vertex of two
  bevels or more takes the corner between the vertex and its facet: the
  hull of the vertex and its faces' corners there. These are the regions
  the assembly's rings bound, so where both build a request they agree.
- **Applied by booleans.** Concave pieces are fused into the solid, then
  convex ones cut from it, one boolean per piece, as the current path
  applies its wedges: pieces that share faces (two bevels' ends at a
  vertex) are not fused into one tool first, since the boolean refuses
  same-domain contact between its arguments but melts a tool's planes
  into the solid's own. At a vertex mixing convex and concave bevels the
  corner piece is cut where the facet faces the vertex (the vertex stands
  outside the result) and fused where it faces away.
- **Held to the rings' domain.** A bevel whose contact runs past its
  face's far side, a setback corner standing off its face, or a bevel the
  others leave nothing of is not built: these are past what the part
  holds, refused by name as before.
- **History** is traced through the booleans: each tool names the faces
  that carry a blend's face (a bevel's, a facet's) with the edge or vertex
  they come from, and what the booleans make of those faces is generated
  by it.
- **Shared with rounds.** `fallback::apply` takes closed tools (a solid, cut
  or fused, and its named faces) from any section law: the round side
  closes a round's strip, its two flaps and its end caps into its tool
  (M5c), and the ordering and history are this one.
- **Rounds (M5c).** A planar request of rounds alone that the non-local
  test labels goes there too. Each round's tool is the region between its
  edge and its strip: the strip is the engine's own round of the same edge
  on the wedge its two faces and its end faces bound alone (the hull of the
  edge and its setback corners, pushed twice as far out, which no other
  face reaches), closed by its two flaps (its faces' planes between the
  edge and its contact lines) and its two caps (its end faces' planes). At
  a concave edge that wedge is the room in front of the edge, whose edge is
  convex, and its round's spandrel is the concave round's fill, fused.
  Every contact must lie on its own face end to end for these tools; one
  running where its face does not reach (a wall cut away under a boss)
  goes to the general route below (amendment "M5c, non-local rounds keep
  their surfaces"). Rounds joined at vertices, or a round ending where other than three
  faces meet, close into one tool where the solid is convex round every
  vertex they end at: the convex polytope the faces round those vertices
  bound (within a box well past the setbacks), less that polytope rounded
  by the engine, one boolean between the two (which share every face but
  the rounds'). Their strips and corners are the engine's own, as where
  nothing else reaches them. Such rounds at a vertex not convex all round
  are not taken yet: the sheet builds them, as before.
- **Curved strips closed (M5c).** `trimmed::close_tool` closes any strip
  the trimmed assembly reads (`Strip`: contacts, surface, section) into
  its tool: the strip, each face's piece between the edge and its contact
  on the face's own surface, and a cap at each end on a plane, either the
  strip's own end (the one other face there, a plane square to the edge)
  or a joint where another strip runs on (`EndCap::Plane`, square to the
  edge); each cap's sides straight on the faces. The chamfer side's
  curved classes close their strips with it too. A rim's round reaching a
  face it does not end at (a face standing under the round within its
  contact ring, or one not proved outside the box it can take up) is
  closed so, arc by arc, read on the solid with its seams dissolved and
  applied on the solid as given, each tool's strip named for the edges
  asked. A straight round along a cylinder's ruling is labelled so too:
  every face but its two and those at its ends proved outside the box it
  can take up (between its ends, within the spine's cylinder through the
  edge, and at a convex edge on the edge's side of the spine and inside
  both faces' tangent planes there); its caps' sides on a wall square to
  the cap are the arcs about the wall's axis. A strip along one closed
  edge (no ends to cap) declines for now.
- **The general route (M5c).** Where no strip's tool closes a non-local
  request of rounds, its far feature comes off a copy of the solid
  (`ogeom_bool::remove_faces`): the faces the rounds reach without ending at
  them, grown across their outer rings, never into a face the rounds end at
  or a face the feature stands in through a hole of that face. The engine
  rounds the copy as the local request it is there; the copy less its
  rounding is cut from the solid as given and the rounding less the copy
  fused, each strip's faces named for its edge. The rounds keep their own
  surfaces and the feature they reach is changed, as with the strips' own
  tools. This takes a corner not convex all round, strips meeting at an
  angle on a curved solid, a strip along one closed edge, and one along a
  cone, and a corner of mixed convexity (concave and convex rounds at one
  vertex), whose signed corner's patch the boolean of the copy less its
  rounding closes along the patch's pole.
- **What takes it.** The non-local test (P2/P5) routes there, and so does a
  local request the assembly cannot place: chamfers set back differently
  in one line where a third face meets the step (the step's face is then
  that face, less and plus the two bevels' end sections, which the
  booleans resolve); a consumed face's hole not bevelled all round; a
  bevelled concave edge at a consumed face's hole or reflex corner; a
  straight bevel between planes on a solid with curved faces reaching a
  face it does not end at (each bevel's hull, the reach proved by
  `certify_face_within`); a bevel of a solid with voids reaching a void
  (the outer shell chamfered alone less each void's body, a boolean a
  void, exact since what the bevel takes there is already empty); a
  mitred request (`ChamferCorner::Point`) reaching a face it does not end
  at, each bevel its edge's whole prism, whose union at a convex vertex is
  the mitre to the bevels' shared point. This is a boolean on a local request, which §4.5
  rules out for the one assembly; it is kept to the cases the rings cannot
  place, each listed here as it is routed, so that M6 deletes the current
  path with every planar chamfer built through the engine.

### Amendment: M5b, a chamfer rolling over its face (#902, M5b)

A chamfer whose contact runs past its face's far side (a leg longer than
the face is wide) was refused by name ("runs past its face"). The rule is
to refuse only what the mainstream applications refuse (amendment "what
M6 refuses by name"); their public documentation:

| Source | A chamfer meeting an edge it was not seated on |
|---|---|
| T-FLEX CAD 17 (Parasolid) [P27] | Overflow processing applies to chamfers as to roundings, but for the cliff-edge options: "Notch option is applicable both to Roundings and Chamfers", "Process Smooth Overflow option is applicable both to Roundings and Chamfers", "Retain Cliff Edges option is not applicable to chamfers". Notch keeps the blend and trims or extends the element it overflows. |
| SOLIDWORKS [P32] | Its "cliff chamfer" ("the chamfer face replaces one of the support faces") is a FeatureWorks recognition diagnostic for imported bodies, not a modelling refusal. |
| Solid Edge, NX, Onshape, Fusion, Creo | Not found. |

So a chamfer rolls over as a notch: its bevel carries on past the face's
far side and trims the faces it meets there, the face it ran past gone
where the plane passes all of it. On planes the rings build it: a bevel
rolling over (its setback past its face's width) is marked so in P0, and
its plane may cut any ring of its cluster (`Cluster::rolling`), the faces
beyond included; a request rolling over is not labelled non-local (the
notch trims what it reaches, by definition). On a convex plate every edge
chamfered past the plate's thickness is the polytope of the plate's, the
bevels' and the facets' planes. A rim between a planar cap and a coaxial
cylinder, cone or sphere the curved path's rings do not place (rolling
over its wall, reaching a face it does not end at, or pieces of one rim
asked apart, each stepping at the joint on the plane through the axis)
goes to the one boolean: its tool is the bevel's meridian section turned
about the axis over the rim's own arc, or once round the whole turn where
the arcs of one circle asked alike close it (so the bevel is one face and
no two tools meet on a plane through the axis). A rim between any two
surfaces of revolution about its axis that no other route builds (a
torus's rim, its arcs asked apart) takes the same tool, its section the
faces' traces in the half-plane (a line on a plane, cylinder or cone, an
arc on a sphere or torus) and the bevel's line, turned by
`make_revolution`. Curved bevels that meet each other and roll over or
reach a face are built on a convex solid (every face a plane or a
cylinder, cone or sphere holding the material inside, every edge
convex): there the notch takes everything past each bevel's surface, so
the solid is taken in common with each bevel's material side, a
half-space or the inside of a cone or cylinder about the rim's axis, as
long as no vertex has three asked edges (those close with a facet).
Elsewhere such bevels take their local tools, below. Any other curved bevel the rings do not
place (a crease rolling over or reaching a face, or pieces of one crease
asked apart) goes to the one boolean too where it stands alone: its strip
closed into its tool (`close_tool`, shared with rounds, a chamfer's caps
cut along the segment between its contacts), capped on its own end faces
or, at a joint between pieces of one curve, on the plane square to it. A
bevel the others leave nothing of
stays refused by name where the one-boolean fallback builds (amendment
"M5a"), as before.

**What a rolling chamfer takes.** Fusion defines a chamfer as material
removed from an exterior edge, or added to an interior one [P34]; T-FLEX's
notch keeps the blend and trims the element it overflows [P27]; SOLIDWORKS
documents its overflow types for fillets (the blend trimmed against the
adjacent surface, or the adjacent edge kept) [P30], and none for chamfers.
So a chamfer rolling over takes the material between its edge and its
bevel, and nothing else: its **local tool** is bounded by the bevel, the
two seat faces' surfaces carried on past the faces, and at each end of the
edge either the neighbouring bevel's tool, where two bevels meet at the
vertex, or the plane square to the edge there. The tools at a vertex are
taken together and the union applied in the one boolean (cut at a convex
edge, fused at a concave one). A wall rising at an edge's end is cut only
where the tool reaches it (the wall square to the edge there is the cap's
own plane, so not at all), and a far wall only where a tool reaches it.

- **Planes.** #1028's rings build the notch where they place it: a rolling
  bevel's plane cuts the rings of its cluster, which is the same material
  as its tool where the rings build (a plate's edge rolling over, a plate's
  edge ending at a rising wall, a reflex corner mitred without a notch).
  Where the rings decline, the union of the tools is applied. A bevel
  rolling down a front whose foot meets a floor at a concave edge is
  refused instead (amendment "a bevel stops at a concave floor").
- **Curved solids.** Where the rim and crease tools decline because the
  asked edges meet, and the solid is not convex, the union of the tools:
  a rim's tool is its section turned over its own arc, any other strip's
  is closed by `close_tool` with its caps square to the edge at its ends.
- **Corners.** Mainstream applications close every such corner: Creo's
  chamfer transitions name the corner closings ("Corner Plane", "Patch")
  where chamfer sets meet, and the planar engine closes a vertex of three
  bevels or more with the facet through their setback corners by default.
  So the rolling tools close them too:
  - At a convex corner of two bevels the tools capped square at the vertex
    cover it between them.
  - At a reflex corner each tool runs on past the vertex until it meets the
    other's. The piece they meet in is beyond both caps, on the edge's side
    of both bevels and on each seat face's side that holds the strip's other
    contact. Between plane bevels on planar faces it is the polytope of
    those planes; otherwise the box round the vertex is taken in common
    with each side kept (a half-space, or the inside of a cylinder, cone or
    sphere) and less each side dropped, the box grown until the piece
    stands clear of it. A kept cone stops short of its apex, and the piece
    must too. Concave edges' pieces are fused like their tools. The piece
    is bounded by the bevels carried on and the face both edges share, not
    by each edge's other face: its lump reaching the vertex is kept, so each
    bevel runs on until it meets the other, flush, as the planar case
    closes (on a tab whose arc meets a straight edge at a reflex foot, no
    sliver of the square stays outside the tab's cylinder).
  - At a vertex of three rolling bevels or more the facet closes the corner:
    the plane through the setback corners (where the curves bounding each
    face at the vertex meet, an asked edge's contact or the edge itself),
    or, where four or more corners leave one plane, a fan of triangles about
    their centroid (G0, amendment "chamfer corners are G0"). Its piece is
    what lies inside every bevel on the vertex's side of the facet: between
    plane bevels the tetrahedron of the three setback corners and the point
    the bevels share. The planar rings build the same corner where they
    place it.
  - **Refused by name:** two rolling bevels meeting at a reflex corner, one
    convex and one concave, and a corner of three or more mixing convex and
    concave bevels (a cut and a fill meet there, which no one tool closes);
    a corner piece that does not stand clear of a box of 64 times the
    strips' reach. A bevel the others leave nothing of stays refused, as in
    amendment "M5a".

- [P32] SOLIDWORKS 2018 Help, Chamfer - Cliff Chamfer:
  https://help.solidworks.com/2018/english/SolidWorks/fworks/IDS_FW_DIAGMSG_CHAMFER_CLIFF.htm
- [P34] Autodesk Fusion, Chamfer reference:
  https://help.autodesk.com/cloudhelp/ENU/Fusion-Model/files/SLD-REF-CHAMFER.htm

### Amendment: M5c, non-local rounds keep their surfaces (#902)

Three behaviours of the non-local rounds were chosen in M5c and are
settled here by survey of the mainstream systems' public documentation.

**The question.** A round whose ball, rolled on its two faces, meets
another feature of the part: its fill reaching over a pocket's mouth, its
spandrel holding a hole, or its contact running where its face does not
reach (a wall cut away under a boss, the ball touching the wall's plane
inside the boss).

**What the systems do.**

| System | Behaviour |
|---|---|
| Creo [P33] | "When you create a convex round and attach it as a solid or as a same quilt, the radius of the round is maintained and the adjacent geometry is trimmed." For a concave round, "If you attach the round as a solid, the neighboring surfaces are extended." (Extended surface rounds: a radius larger than the adjacent surface.) |
| SOLIDWORKS [P30] | Overflow type **Keep surface**: the fillet stays smooth and the adjacent edge is changed; **Default** picks it or keep edge from the convexity met. |
| Parasolid family [P27, P28, P29] | After smooth overflow and retain cliff edge, **notch**: the round is kept and the element it overflows is trimmed or extended to meet it. |
| Onshape [P7] | **Allow edge overflow**, on by default: the fillet may change the edges it meets to stay one smooth surface. |
| Fusion | Its fillet documentation describes no overflow option; not found. |

**Rule.** A non-local round keeps its own surface, the one its ball rolled
on its two faces sweeps, and the feature it reaches is trimmed or
extended to meet it. Hence:

- a convex round's spandrel is taken whole, a hole within it going with
  it, and the part beyond its contact trimmed by its surface (the boss
  over a cut-away wall keeps the spandrel cut under it);
- a concave round's fill is added whole, roofing a pocket's mouth where it
  reaches over it (the neighbouring surfaces extended), the pocket below
  kept.
- a contact crossing a hole in its face (a cross drill coming up into a
  rim's band) runs on across it: the hole's faces are the far feature,
  taken off the copy and put back, so the hole cuts the round's surface.
  A contact leaving its face across the face's outer boundary is the
  roll-over of §13, question 8, and is handed back as before.

Retaining the cliff edge instead (the ball resting on the boss's
underside edge) needs the ball to pass the vertex where that edge meets
the wall's cut, a vertex seat this milestone refuses (§13, question 8;
amendment "overflow handling" holds an edge only where no vertex seat is
needed);
the notch, which every surveyed system with an overflow option builds, is
built instead. The engine builds all three by the general route of
amendment "M5a" (the far feature off a copy, the rounds built there, the
differences applied by booleans).

- [P33] Creo Parametric 10.0 Help, About Extended Surface Rounds:
  https://support.ptc.com/help/creo/creo_pma/r10.0/usascii/part_modeling/part_modeling/About_Extended_Surface_Rounds.html

### Amendment: marched seats through the engine (#902)

A round whose crease no closed-form section reads (a spline edge, the
seam of two cylinders crossing, a converted solid's every edge, the
rims of a pinched pair of drums) has its strip from the march: the
ball's arcs marched along the crease and fitted into the band, closed
into its wedge by its legs on the two faces and its caps. That
construction exists (`marched/` and the constructions it calls) and is
not rewritten; the engine takes it as the strip builder for these seats.

- **Scope.** A request one edge of which at least is a marched seat,
  where every ball fits beside its edge (no strip taken off whole, no ball
  on a far edge). Each edge's wedge is built on the solid as given, with
  the request's other edges as its mates, and set aside unapplied.
- **Junctions.** Where two of the edges' creases turn at a shared vertex
  (a rib's spline crease into a boss's rim), the bands meet as the
  current path's junctions meet them: each fitted to the plane the two
  meet in (carried on past its cap across a re-entrant turn, trimmed back
  across a convex one), a flush pair joined across it into one wedge, a
  crossed re-entrant pair's corner built from the two. A marched edge
  meeting one of another kind anywhere but at such a junction, or with a
  third at a vertex, is still built after it on the current path.
- **Application.** The wedges are the one-boolean fallback's tools
  (amendment "M5a"): cut where the crease is convex, fused where it is
  concave, one boolean each, every face of a wedge named for its edge
  (or the edge its builder credits it to). A result that does not check
  valid is handed back.
- **A strip taken off whole.** One marched edge whose ball does not fit
  beside it, or whose band the boolean refuses, takes the strip beside it
  (a bevel) off whole as the current path reads that round: the corner of
  the faces either side of the strip, marched, its wedge set aside and
  applied as the engine's tool; a ring beside a rim likewise. Where the
  ball does not fit and no such round is read, the current path's refusal
  is the engine's, by name.
- **A ring beside a rim.** One rim (a revolved seat) beside a ring a
  round takes off whole (a chamfer or a smaller round on the rim, as
  `consumed_rim` reads one): the round of the cap and wall either side of
  the ring, its wedge set aside and applied by the seated booleans, which
  trim the faces a rim's band sits on.
- **Still the current path's:** a band the boolean refuses where no strip
  is taken off whole (its refusal follows the current path's retries).
- **A leg on a fitted band.** A face beside the crease may be an earlier
  marched blend, such as a bevel round a bore's rim. Its surface closes
  round `v` alone and is not periodic. The leg on it is built the way every
  leg is built: its chart is transposed so its loops wind in `u`, and the
  face is then rebuilt on the patch's own chart. The loop's first station
  stands on that patch's seam, so the leg's chart stays within the
  patch's domain, where the boolean finds the solid's face it lies on.
  Where the ball fits beside such a bevel, the round rolls between the
  bevel and the face beyond it, and the bevel stays narrowed. This is what
  mainstream applications build. The bevel comes off whole only where the
  ball does not fit beside it (`consumed_marched.rs`).

### Amendment: the marched seats' tools are the engine's own (#902)

The amendment above took the marched seats' wedges from the current
path's edge-by-edge dispatch, which built each wedge and applied it unless
a caller was collecting. M6 deletes that dispatch, so the engine builds
these tools itself. What is accepted, refused and built does not change;
only who builds it does.

- **Seats.** The engine reads each edge's seat: a straight crease between
  planes or a ruled pair, a rim on a planar cap and its coaxial wall, or
  the march's. The fit and overlap guards (`request_fits`) are the
  engine's, and blame and the largest-fit searches ask them there.
- **Strip builders.** The march's band (`marched/`, `pinched.rs`) and a
  rim arc's exact torus band (`rim_arc.rs`) hand their wedge to a sink the
  engine passes them; nothing is intercepted. Junctions are fitted and
  joined by the engine (`engine/marched_junctions.rs`) with the junction
  geometry (`junction.rs`).
- **A strip or ring taken off whole** is built as its rule says: the plain
  crease's round. The strip comes off a copy of the solid
  (`remove_faces`, its two neighbours grown back to meet along the crease
  the strip cut), the engine rounds that crease at the asked radius, and
  the copy rounded is the result where every point of the strip lies on or
  past it on the round's side (the strip wholly in what the round takes).
  Elsewhere the round is not this one, and the one-edge refusal stands by
  name. One construction serves a bevel beside a marched seat and a ring
  beside a rim, and needs no seated booleans. A bevel round a bore's rim on
  a drum comes off so: the drum and the bore grow back to meet along a
  closed spline, cut where their seams reach it, each regrown face holding
  both columns of its seam, and only the edges the removal made are
  rounded (the bore's far rim is the two faces' too).
- **Checked.** The old edge constructors (those that built and applied
  their own wedge, or read a strip off whole for the one-edge entries) are
  removed, so the marched seats have no old code to go back to.

- **A cone rim fitted.** Where no route closes a rim on a planar cap and
  a coaxial cone asked alone, its exact torus band is taken by the march
  instead, fitted through the ball's arcs, and the request goes through
  these seats as above. This is the current path's retry
  (`with_fitted_rims`): the boolean resolves some meetings of the fitted
  band, within its fit of the torus, that it does not of the exact one.
  A rim whose ball leaves its faces along the arc (another edge, such as
  an earlier round's flush end, crossing the strip between the rim and a
  contact) is refused by name before this retry: the band it builds over
  the arc alone leaves out the run-on over that edge.

### Amendment: mixed rolling corners (#902)

Chamfers rolling over their faces (amendment "M5b") that meet at one
vertex, some convex and some concave, were refused by name: their corner's
facet is not one tool's.

**What the systems do.**

| System | Behaviour |
|---|---|
| Creo Elements/Direct Modeling [P40] | "You cannot create two chamfers that meet at a vertex, where one is concave and one is convex." |
| COMSOL (Parasolid kernel) [P41] | A "Y-shaped chamfer at a vertex where three or more edges meet and there are two chamfer surfaces of different convexity"; "in some cases, using this option is necessary for the operation to succeed". |
| ACIS [P42] | At a vertex of mixed convexity a convex vertex chamfer is assumed, and a vertex of three edges of mixed convexity "may not chamfer successfully". |
| Cimatron [P43] | Vertex selection is ignored where the result is added material on a concave and convex chamfer at one vertex. |

**Rule.**

- **Three or more** at a vertex, of mixed convexity, are built (the
  Parasolid-based system builds them). The corner is the rings' own: the
  facet through the setback corners (ADR 0001, "chamfer corners are G0").
  Through the union of local tools, the vertex's side of the facet takes
  the sense most of the vertex's bevels take (chamfering the complement
  gives the complement, so the rule is the one that commutes with it).
  The piece is that side inside every bevel, less the solid where it is
  fused (within it where it is cut), its lump at the vertex. Each bevel of
  the other sense spares that side; each of the piece's sense spares the
  far side. On wide faces this is the rings' corner exactly.
- **As many convex as concave** at one vertex is refused by name: the
  bevels do not settle which side of the facet the material keeps.
- **Two** meeting at a reflex corner, one convex and one concave, stay
  refused by name, as Creo Elements/Direct refuses them and no surveyed
  system documents building them.

- [P40] Creo Elements/Direct Modeling, Modify3D Chamfer:
  https://support.ptc.com/help/creo/ced_modeling/r20.2.0.0/en/ced_modeling/OSDM_Main/Modify3D_Chamfer.html
- [P41] COMSOL Design Module User's Guide, Chamfer:
  https://doc.comsol.com/6.3/doc/com.comsol.help.design/design_ug_function.5.40.html
- [P42] ACIS, solid:chamfer-vertex:
  http://www-isl.ece.arizona.edu/ACIS-docs/HTM/DATA/BLND/BLND/02SC/0033.HTM
- [P43] Cimatron, Chamfer options and results:
  https://help.cimatron.com/en/2026/Chamfer_Options_Results.htm

### Amendment: narrow faces and extended flush ends

The narrow-face cut-off requests use the existing **keep-surface/notch**
semantics, not a new refusal based on the width of a neighbouring face.
The public evidence is:

| Source | A round reaching the end or side of a neighbouring face |
|---|---|
| Creo [P33] | Extended surface rounds maintain a convex round's radius and trim adjacent geometry. Concave solid rounds extend neighbouring surfaces. Stop, Blend and Intersect transitions are supported. |
| Onshape [P7] | Allow edge overflow is on by default and permits changing the neighbouring edges to keep a smooth, continuous surface. |
| SOLIDWORKS [P30] | The existing survey records Keep surface as maintaining the round and changing the adjacent edge. The current public page serves a JavaScript shell rather than its example text. |
| Fusion [P10] | Documents material removed at exterior edges and added at interior edges. No cut-off or overflow end rule is stated. |
| NX [P29] | The existing survey records maintaining the blend and moving sharp edges. The public API URL could not be retrieved for this amendment. |
| T-FLEX [P27] | Notch leaves the rounding surface undeformed and trims or extends the affected element's surfaces to it. |

The papers supply the geometric construction, not an application dialog's
end default: the offset intersection gives the constant-radius strip
[1, 2], and trimming resolves its interaction with other faces [12].
In particular, an old face's outline is not a new limit on the round's
radius once that face is extended.

- **Flush ends.** A concave strip extends its neighbouring face to its end
  section, in that face's plane even outside the original outline. Its
  contacts must still end on its two support faces. The same rule applies
  where two cylindrical strips meet in a crease: their crossing must meet
  the end section in the far face's plane, but that face may extend to the
  crossing. A convex strip retains amendment "M5f"'s local-material proof
  where its end leaves the original face.
- **Support first.** Amendment "M5d"'s far-edge round takes precedence over
  the ordinary sheet and its cut-off tools: where the ball rests on a
  narrow face's far edge, the changing support determines the round, not
  a full cylinder extended across that face.
- **Independent overflowing strips.** Where a contact leaves a support
  face over part of the edge and the sheet cannot place its rings, the
  engine closes its own cylindrical strip into a finite tool. Its ends
  are the sections square to the guiding edge at its original vertices,
  so it does not round material past the selected edge. The convex tool
  is cut from the original solid; the concave tool is fused, extending
  the neighbouring faces to meet it. This is the finite-tool convention
  of the non-local route, not a projection of the contact back onto a
  narrower face and not a reduction of the requested radius.
- **Domain and guards.** The original ball-fit and band-clearance
  predicates apply before tool construction. A face taken off whole is
  not this class. Bands sharing a vertex still use the sheet's common
  vertex blend. The migration retains the existing named overlap and
  mixed-sharp-corner refusals without enlarging their domain. The tools
  and result are closed, and the result passes `check`. An exposed flap
  of a concave tool can meet its cylinder at a zero-angle edge: the
  sheet's opposite-normal fold test is not a test for this solid's
  validity.

Independent checks are the roof's closed-form spandrel moment, the
straight dihedral's exact section area times its length, and a voxel
volume bound at two concave strips' joint. The latter uses only the
original three planes and the two tangent circles. Plane distance and
axis distance are 1-Lipschitz, so each voxel's half diagonal bounds the
uncertainty, independently of the blend and volume implementations.

### Amendment: round section laws, conic and elliptical (#902)

The round side's section laws beyond the rolling ball: a round meeting
each face its own distance, its section an ellipse or a conic of a given
`rho` (`fillet_edge_distances`, `Blend::RoundDistances`).

- **The law.** `Section::Conic` names each face with its distance, as a
  chamfer does; P1's setbacks are those distances. The strip is the
  section swept along the edge (the planar section's own conic spec, the
  current path's exact section), built by the rounds' sheet.
- **Its vertices.** Alone at a vertex of three planes it ends flush in the
  third face, as a ball's round does. With rounds at every edge of a vertex
  it closes on the transfinite patch: its section is no ball's, so no
  sphere, ridge or mitre is read from it. Where its corners there stand at
  different stations its end is skew, the strip (an extrusion along its
  edge) cut by the plane through both, exact as the ball's. Beside an edge left sharp, or
  reaching a face it does not end at, it is not built yet and goes on as
  before.
- **Routing.** `fillet_edge_distances` and `blend_edges` (rounds of both
  kinds, no bevels) take the engine first.
- **On a rim** (a circle between a planar cap and a coaxial cylinder or
  cone, `fillet_edge_distances`): the rings stand at the two distances, the
  cap's along it and the wall's along its generator, and the strip is the
  meridian conic (its control point the rim's own point, its weight the
  profile's for the legs' angle) turned the whole way about the axis, a
  surface of revolution, built by the rims' sheet as the ball's torus is.
- The patch reads the normal and curvature of any parametric strip surface
  from its chart, an extruded conic among them.
- **A varying radius** (`fillet_edges_variable` on one straight edge
  between planes): `Section::Varying` carries the law and the vertex its
  fraction starts at. Each face's distance is the ball's radius over the
  half-angle's tangent along the law, the section the circle (the
  elliptical section of equal distances), the strip the current path's
  exact varying band. Each end sets back its own distance (P2's corners
  reset to the law's there, on end faces square to the edge), and the strip
  ends flush; its chart's sense is read where it stands. Its contacts are
  the section's contact curves, bending with a law of points, each shared
  by the strip and its face.
- **A varying radius over a chain** of straight edges between planes,
  open or closed, the law laid over the chain by arc length from its
  first edge's start (or, asked from the middle of an open chain, from
  where the chain begins): each edge takes its own stretch of the law,
  held level past its ends, and the bands meet at the chain's turns as
  constant rounds meet there (amendment "M5e"): carried on through an
  inside corner, running out past a convex turn. At any other vertex a
  varying round is not built yet.

### Amendment: varying rounds on curved seats (#902)

A varying radius (`fillet_edges_variable`) over a chain the planar
engine does not read: a drum's rim, an open arc, a chain of arcs of one
circle, a drum's ruling, the seam of two drums, a marched crease, the
top loop of a pad whose sides are planes and whose corners are drums.

- **Survey.** Mainstream applications take a variable radius over any
  chain of edges, curved and closed ones included, and lay its points by
  arc length. NX stores a variable-radius point as a share of the whole
  chain's length since NX 11.0.1
  (https://support.sw.siemens.com/en-US/okba/PL8015439/The-variable-radius-points-cannot-be-specified-by-percent-Arc-Length-of-each-edge/index.html),
  and T-FLEX places points as percentages of the chain's total length
  (https://tflex.com/help/eng/T-FLEX%20CAD/17/14_edgeblend_types_roundvarrad.htm).
  SOLIDWORKS places control points by percentage of an edge's length
  (https://help.solidworks.com/2024/English/SolidWorks/Sldworks/r_Variable_Size_Fillet.htm).
  Inventor notes that a closed loop has no start or end point
  (https://help.autodesk.com/cloudhelp/2014/ENU/Inventor/files/GUID-A72E7D7B-80EB-4D4F-B6F9-C623104FE3E9.htm).
  Onshape propagates a fillet along tangent edges by default
  (https://cad.onshape.com/help/Content/PartStudio/fillet.htm).
  This is the law the current path already lays, and it does not change:
  - by arc length from the chain's first edge's start, held level past an
    open chain's ends;
  - periodic round a closed one;
  - each edge taking its own window of it;
  - the ball one radius from either side of a junction.
- **The band.** Each band is the march under the law (`marched/`), or
  the exact envelope on a straight edge between planes. An open chain of
  arcs of one curve is one band over them all, named for the first arc;
  the others go with it. Each band is closed into its wedge and built on
  the solid as given, with the chain's other edges as its mates, as
  amendment "marched seats" builds a constant one. Bands joined across
  tangent junctions are one wedge. A loop closing round a sharp corner
  opens on a straight edge between two of its junctions, the two halves
  meeting flush. Bands meeting at a convex or re-entrant turn are fitted
  to the plane they meet in, as the constant bands of the meeting's
  radius are.
- **Application.** The wedges are the one-boolean fallback's tools, as a
  marched seat's are: cut where the crease is convex, fused where it is
  concave, every face named for its edge. A result that does not check
  valid is handed back.
- **Still the current path's:**
  - a chain whose turn the bands meet in rounds, one built against what
    the other left (a drum's ruling turning into its rim);
  - a law's ball running off a narrow face (the cut-off family);
  - a law refused by name.

### Amendment: round distances on curved seats (#902)

A round set back its own distance on each face, with an elliptical or
conic section (`fillet_edge_distances`), over a seat the planar engine
and the rims' revolved conic do not read: a bore's rim on a drum, a rim
arc that stops, an open spline crease, a slanted edge whose dihedral
changes along it, a round running up under a roof or out along its wall
onto a ramp.

- **Survey.** Mainstream applications build asymmetric and conic rounds
  on any edge, curved ones included. The SOLIDWORKS tutorial's
  asymmetric fillet is on a cylindrical edge, with Distance 1 and
  Distance 2 and an optional Conic Rho profile
  (https://help.solidworks.com/2025/English/swconntutorial/t_tut_fillets_create_asymmetric.htm).
  NX's edge blend takes a conic section with two offsets and a rho
  (https://docs.plm.automation.siemens.com/data_services/resources/nx/12/nx_api/custom/en_US/nxopen_python_ref/NXOpen.GeometricUtilities.ConicCrossSection.html).
  Onshape's conic fillet is not symmetrical either
  (https://cad.onshape.com/help/Content/PartStudio/fillet.htm).
  The section is the current path's, unchanged: in the plane square to
  the crease, each contact its distance along its own face, the conic
  between them.
- **The band.** Each band is built as the current path builds it (the
  seated conic, marched where no closed form reads it, its ends as the
  constant round's), on the solid as given, closed into its wedge and
  collected rather than applied.
- **Application.** The wedges are the one-boolean fallback's tools, as
  in amendment "varying rounds on curved seats"; a result that does not
  check valid is handed back.
- **Tangent chains.** A `blend_edges` request of asymmetric rounds alone,
  meeting nothing but each other along tangent chains (the top loop of a
  pad, a pocket's floor), closes each chain as the current path does:
  its bands capped in their shared end sections, all set aside on the
  solid as given and applied together.
- **Still the current path's:**
  - asymmetric rounds in `blend_edges` beside rounds or bevels, or at
    their corners;
  - the largest-pair search;
  - refusals by name.

### Amendment: engine-owned variable-law and conic tools

The variable-radius amendments above and M5f's end-plane rule retain
their public meaning. Equal endpoint radii are a level law, not a reason
to enter a different constructor. The arc-length parameter, periodic
closed laws, endpoint holding and each edge's law window are unchanged.

- **Construction.** The engine closes the planar section's exact sweep
  into its own tool. It reuses the radius profile and varying-distance
  rational net as section mathematics, not the old solid constructors.
  Curved strips use the low-level march or exact revolved section;
  asymmetric-only tangent chains join those tools at shared end sections.
  This supersedes the collected-constructor implementation described in
  the two preceding amendments, including its narrow-face and curved-turn
  exceptions. Mixed asymmetric requests remain outside this migration.
- **End resolution.** Intersecting curved strips retain their original
  support surfaces. The surviving crease interval restricts the original
  law by its original arc-length fraction; the law is not restarted on the
  shorter crease. Guides resolve in a fixed order, straight before curved
  and then by source identity, independent of request enumeration. Planar
  end faces intersect the section's control hull to bound its extension;
  an overhanging end plane clips the tool, as M5f requires.
- **Compatibility.** No new public law or refusal rule is introduced.
  The earlier mainstream survey already supports variable circular and
  conic sections and edge overflow; Onshape's public fillet documentation
  also explicitly permits variable values for every cross-section type
  (https://cad.onshape.com/help/Content/PartStudio/fillet.htm). Existing
  named computation limits remain limits, not claims that mainstream CAD
  rejects the same geometry.
- **Evidence.** The variable and asymmetric suites retain their geometric
  and analytic oracles. An instrumented subprocess additionally exercises
  all three law APIs and curved conic entry points, requiring no old
  constructor event; result validity alone cannot distinguish the builders.

### Amendment: engine-owned mixed asymmetric requests

A request mixing asymmetric rounds with rounds and bevels is built by the
engine, not by a sequence of asymmetric API constructors. It follows the
section, tangent-chain and corner rules above, plus what a short survey of
user documentation not cited elsewhere in this record shows:

- **All edges blended means the vertex is blended.** T-FLEX CAD rounds the
  vertex when every edge meeting there is rounded in one operation, and
  recommends one operation over several
  (https://www.tflex.com/help/eng/T-FLEX%20CAD/16/blending_edges.htm). A
  convex corner of three planes whose three edges are all in the request
  closes on one setback patch whatever mix of circular, conic and bevel
  sections meets there, and the request's order carries no meaning.
- **Each edge has its own setback; the default is the least that fits.**
  Inventor sets a setback per edge at a vertex and computes the minimum
  allowable one on request
  (https://help.autodesk.com/cloudhelp/2014/ENU/Inventor/files/GUID-55B9D5C0-3859-4146-8866-B4E4AE89469E.htm,
  https://help.autodesk.com/cloudhelp/2014/ENU/Inventor/files/GUID-0C3675D8-7CE5-4664-AAE9-360EB324F363.htm).
  Each band's setback is the least the corner's widths admit, read from
  each band's width on each face, so an asymmetric band sets back by its
  own two distances.
- **Two of three blended edges of one convexity meet by intersection.**
  T-FLEX CAD leaves such a vertex unblended, with the two blend surfaces
  meeting along a new edge
  (https://www.tflex.com/help/eng/T-FLEX%20CAD/17/14_edgeblend_theory_2of3.htm).
  The engine does not build that intersection for an asymmetric band yet:
  an asymmetric round meeting another blended edge at a vertex where not
  every edge is blended stays refused by name, as before.
- **A bevel meets the corner in position only.** T-FLEX CAD cuts a chamfer's
  vertex with a plane offset from it; no source asks for tangency there.
  The patch is tangent to each round's band and meets a bevel's end in
  position.

- **Tools and provenance.** Circular, conic and bevel tools are built from
  the original seats in source-edge order. The convex planar corners that
  need setback patches are read before any boolean. Their independent tools
  remove the bands' union; section planes bound the cell replaced by the
  existing constrained G1 patch. Tool faces retain their source edges, also
  when an earlier step of the request rebuilt those edges, and the patch
  retains its source vertex through cutting and sewing.
- **Disjoint features.** Away from those corners, bevels precede circular
  rounds and asymmetric groups, with each edge and named face traced through
  the earlier engine result. Compatible tangent conics use separate capped
  tools with seated booleans, not calls back into the asymmetric constructor.
- **Periodic charts.** A partial revolved tool anchors its circle and wall
  charts at the arc's start. Its wall chart reaches past both contact levels,
  so the trim does not coincide with the chart's artificial boundary. This
  preserves the analytic pad and pocket loop volumes without asking the
  boolean to resolve a periodic seam as a material boundary.
- **Evidence.** Existing asymmetric tests are unchanged and keep their
  volume, tangency, validity, face-swapping and order oracles. New tests
  cover a bevel beside an asymmetric round, source-edge history at a mixed
  corner, a round away from that corner (which takes exactly its own
  section's volume) and the refusal of a distance of nothing. A subprocess guard reruns
  accepted corners, tangent loops, disjoint rims and named refusals with zero
  old constructor events.

### Amendment: rounds on a solid bounded by planes holding seams (#902)

A solid bounded by planes that a boolean built from boxes (an L-bracket
fused from a base and an upright) holds seams: edges between two faces
of one plane, which mainstream CAD merges after the boolean. The
chamfers read such a solid with its seams dissolved (M1, seam layer);
the rounds did not, so the planar engine read a corner of three faces
there as five, matched none of its vertex classes, and handed the
request to the current path.

- **The rule.** Rounds read the solid with its seams dissolved, as
  chamfers do: an edge asked that is a seam names nothing, the rounds
  are built on the dissolved solid, and the history is told of the solid
  as given. A solid with curved faces was read so already.
- **What it opens.** The mixed corners of §13 questions 6 and 7 on a
  fused bracket close as the engine closes them on a prism, its signed
  corner where an edge is left sharp. The current path's construction
  differs: it ends each band on its section plane and turns a shrunk
  patch round the sharp edge. The engine ends the bands on each other's
  rails, and the edge left sharp stays sharp up to the vertex. Both
  close one corner, G1 to the bands. The tests now hold any correct
  corner:
  - bit-equal orders;
  - a valid solid within the bracket and the concave round's fill;
  - every patch tangent to its neighbours but along the edge left
    sharp;
  - the patches' outline on the faces and bands;
  - the solid outside the corner's cell equal to the bands built one
    after another.
- **No refusal for a cell.** The current path refused a mixed corner
  whose rebuild box held a void, or reached through the upright's far
  face, because of how it builds the corner, not because of the
  geometry. The engine refuses a voided solid's rounds by name only where
  a round reaches a void. These corners are built (§13 question 7: no
  class of mixed convexity is refused), and the void comes through
  whole.
### Amendment: a later round reaching an earlier band at its end (#902)

Rounds asked one call after another are separate operations, each built
on what the one before it left (amendment "M5e", one request is one
operation). A later round's edge can end where an earlier round's band now
stands: the band ran on past the vertex, or ends flush in the later edge's
face. Where the band crosses the later edge's faces at an angle, the
engine already carries the later band out past that end until its section
has left the solid (amendment "M5f", "a crease carried out at both
ends"). Where the band is **tangent** to one of the later edge's faces
(it rounds the crease that face shares with the earlier edge), #1069 left
the end to the current path. That path stops the later band flush at its
own end section and keeps the corner's vertex for the corner tool
(`round_vertex`), so one edge at a time followed by the corner tool comes
out as the corner rounded in one call.

- **Survey.**
  - SOLIDWORKS' default corner solve extends the fillet faces to their
    intersection at the corner
    (https://blogs.solidworks.com/tech/2021/01/solidworks-advanced-part-modeling-partial-fillet-option-through-partial-edge.html).
    Stopping a fillet short of a face is an explicit option (Partial
    Edge, with a distance or reference offset end), not the default.
  - Onshape's default lets a fillet change the edges it meets to stay
    smooth (Allow edge overflow); keeping them is an option
    (https://cad.onshape.com/help/Content/PartStudio/fillet.htm).
  - SMLib's 3x1 corner trims the end face back to the fillet surface
    (amendment "corners where a round's rail misses").
  - No source found stops a round at its own end section so that a later
    corner tool can close the vertex.
- **The rule.** A later round reaching an earlier band at its end runs on
  past that end, as at an oblique end face, and the earlier band's surface
  trims it. The material it takes is its spandrel carried on, in the solid
  as it stands. Two convex rounds of one radius meeting so close in the
  mitre the two cylinders cut, the solid one call with both edges builds
  (§4.3). The bands are tangent to the face they share where their
  contacts cross, and the booleans meet that point tangentially; the
  intersector's tangent-contact fixes (#1054, #1080) make it build. Where
  a boolean still refuses, the request is handed back, not refused.
- **Domain.** (Widened by amendment "a later round reaching a band seated
  on a curved face".) Built where the earlier band is a cylinder seated on planes
  (every face it is tangent to is a plane). A band seated on a curved face
  (a drum's ruling rounded first on a cube the drum shaves) stays with the
  current path for now. Run on there, the rim's arc rounded after it no
  longer seats a ball at its start on the current path.
- **The corner tool afterwards.** `round_vertex` still closes such a
  corner. The current path's own corner tool already carries a band that
  ran out past the vertex back to the corner, so "one at a time, then the
  corner tool, is the corner in one call" still holds on every sheared
  block and placement in `crates/ogeom/tests/facade/blends.rs`. Its port (the
  vertex agent, #902 tracker) inherits that contract unchanged.

### Amendment: a crease's seat past an earlier blend (#902)

Extends amendment "a later round reaching an earlier band at its end"
to the faces an earlier round cut back. A straight crease's ball must sit
on both its faces along the crease, and the way to each contact must lie
on the solid's boundary: a groove beside the crease breaks that, and such
a band is cut off, not carried on. Near an end that meets an earlier
blend, the crease's faces are cut back by that blend, and the way to the
contact stands in air there although no groove is near.

- **A blend of planes.** A cylinder or a sphere tangent along its edges
  to at least two faces, each a plane or, two levels down, itself a blend
  of planes: a band on a crease between planes, and a corner tool's sphere
  and ridge beside the bands it meets. A face tangent to fewer than two
  (a drum a band runs along) is no ball's seat and is not one.
- **Cut back, not grooved.** A point of the way in air is cut back by an
  earlier blend where, straight in from the face's plane, the first
  surface met is the own cylinder or sphere of a blend of planes bordering
  that face, solved in closed form, the point met on the solid's boundary
  and the way to it in air. Over a groove the first surface met is its
  floor or wall, neither such a blend, so a groove still cuts the band
  off.
- **Past an end face.** For a crease carried out, a point of the way in
  air on the outer side of a planar end face at one of the crease's own
  ends is past that end, where the band runs out across the face (a
  pyramid's lateral edge meeting its base obliquely).
- **Ending at a blend.** A crease end that meets a blend of planes
  tangent there to one of its faces needs no run-out past it: the band
  carried on takes what lies under that blend's surface, the two bands'
  mitre.

### Amendment: a later round reaching a band seated on a curved face (#902)

Widens amendment "a later round reaching an earlier band at its end"
(#1098) and amendment "a crease's seat past an earlier blend" to an
earlier band seated on a curved face: a drum's ruling rounded first on a
cube the drum shaves, a drum's rim rounded first beside a straight edge of
the cube's top. #1098 left these to the current path and named the cost:
run on there, the rim's arc rounded after the ruling no longer seated a
ball at its start on the current path.

- **Survey.** #1098's own: SOLIDWORKS extends the fillet faces to their
  intersection at the corner by default, Onshape lets a fillet change the
  edges it meets, SMLib's corner of one rounded edge of three trims the end
  face back to the fillet surface, and no source stops a round at its own
  end section for a later corner tool. Nothing in it depends on what the
  earlier band is seated on.
- **The rule, unchanged.** A later round reaching an earlier band tangent
  to one of its faces at its end runs on past that end, and the earlier
  band trims it: it takes its spandrel carried on, in the solid as it
  stands. A rim's band runs on so too, its run bounded as amendment "a
  band's run past its end" bounds it.
- **A band, read.** An earlier band is a cylinder, a sphere or a torus
  meeting two faces or more tangentially along its edges, whatever their
  surfaces. A crease's or a rim's seat near such a band, cut back by it,
  stands in air there and is no groove (amendment "a crease's seat past an
  earlier blend").
- **Built so far.**
  - A straight edge between a plane and a cylinder along its ruling
    (`engine/ruling_out.rs`): its spandrel is a prism, carried on past
    both ends and cut from the solid as it stands, its seat read on the
    cylinder's surface and in air where the band cut the face back. It is
    tried before the curved routes, which would stop it at the band.
  - A straight crease between planes reaching a cylinder or sphere band,
    whatever that band is seated on (amendment "a later round reaching an
    earlier band at its end"'s route, its blends read so).
  - A rim reaching an earlier band it runs tangent into: the band is no end
    face. Past that end the ball runs on seated on the rim's own faces, its
    contact on the cap in air only where the band cut the cap back, until a
    contact is in the material. The run stops where the cap's contact first
    meets the band's other seat, a plane, as it would have met that face's
    edge with the cap had the band not been there (amendment "a band's run
    past its end").
  - A straight crease reaching a rim's torus band, read as a band like a
    cylinder or a sphere. The band, the crease's band and the top touch at
    one point; the boolean cuts that since #1139. Where the crease's ball
    does not seat along its faces up to the torus (a drafted wall standing
    in the way of its contact), the torus stays the face the band ends
    flush on, as a free end (amendment "M5e"), as before.
- **Order.** Rounds asked one call after another are separate operations
  and may depend on their order (amendment "M5e"; in every application).
  Convex rounds taking their spandrels carried on take the union of their
  cuts, which no order changes. One call rounds the corner with one ball
  (§4.3); one round at a time leaves no corner for the corner tool where a
  band run on takes the corner's vertex, and does not equal the one call
  there.

### Amendment: M5d, a round resting on a far edge (#902)

The current path's rolling rounds (`rolled.rs`, `stepped.rs`,
`carried.rs`), which M6 deletes, are §13 question 8's rule applied where the
seat change covers a whole seam. Their first class moves to the engine
here.

- **The case.** A concave straight seam between planar faces whose narrow
  face is narrower than the ball's setback all along. The ball touching the
  other face rests on the narrow face's far edge, a straight convex edge,
  from one end of the seam to the other: its seat on that side is the edge
  throughout, and no crossing starts or ends the run. Its centre stands a
  radius off the touched face's plane and a radius from the edge's line,
  in closed form at each station square to the seam.
- **Past the narrow face.** Clear of the narrow face's far edge, the ball
  may rest on the far edge of a strip beyond it (a staircase), or come
  down on the face past the strips (a floor). The strips are walked out
  from the seam, and the first support proved all along is taken. The
  strips before it go into the fill whole: the fill closes on the crease
  where the touched face's plane meets the plane of the strip whose far
  edge holds the ball (or the floor's), and each strip it takes must be
  gone from the result.
- **Carried across the change.** Where the narrow face widens past the
  setback along the seam, the ball rests on its far edge up to the station
  where the face is as wide as the setback, and touches the face past it
  (§13 question 8: the face's offset and the edge's pipe are tangent
  there, so the two pieces meet on one section). Each piece is its own
  tool, the two capped on the plane square to the seam at that station.
- **Reaching a face.** Where the balls come within their radius of another
  face (a post standing on the touched face), the round keeps its surface
  (amendment "M5c"): the faces reached come off a copy, the seam is rounded
  there, and the differences are applied, the post left standing in the
  fill or beside it. The current path refused these. A face joined to those
  the run holds, or to the touched face's outline, is not reached: a ball
  that does not clear it is not this run's.
- **Beside other rounds.** Asked with edges that are no such run, sharing
  no face and no vertex with the runs, those are rounded first by the
  engine and the fills fused into what they leave. A plain concave round
  (the ball on both faces) that the rings leave because its end stands in
  the open past a corner of the face it ends on is built the same way,
  its fill ended flush on the end face's plane; along the seam both its
  touches must stand on their faces within the end faces' planes.
- **Built** as one fused tool (amendment "M5a"): the balls' arcs from the
  touched face to the support, closed by the two planes (the far edge lies
  on its strip's), capped in the arcs' planes past the seam's ends and cut
  back to the end faces' planes. Where the centre runs on a line (a floor,
  or a far edge along the seam) the round is the cylinder about it, exact;
  otherwise the arcs are fitted within 1e-8 of their exact stations.
- **Ends.** Flush on the end faces' planes, as every round of the engine
  ends (§4.3). The current path capped the fill in the end arcs' planes,
  which stand proud of, or short of, an end face not square to the ball's
  path; on the slanted test part that was 5% of the fill. Its exact
  oracle now clips each swept section to the end faces' planes.
- **Proof** (§13 question 8). At stations between the caps, wherever the
  end faces' planes keep any of the arc:
  - each ball rests on the far edge alone, its centre within the edge's
    normal cone (on its side only where the ball comes down on a face) and
    its touch within the edge;
  - its other touch lies on its face;
  - every other face stands clear by the radius, with the distance's
    Lipschitz bound up to the next station, the interval halved where the
    bound is close (a planar face wholly behind a plane the ball touches is
    clear outright; the end faces are not asked, the fill being cut to
    their planes);
  - the arcs' planes cross the seam in order.
- **A narrow face taken off whole.** Where no ball touches both of an
  edge's faces because one of them is narrower than the setback, and the
  ball touching the other face and the face beyond the narrow one's far
  edge holds the narrow face in the corner it takes off (or under the fill
  it adds), the round is that crease's round: the narrow face comes off a
  copy, its neighbours closing over it, the crease is rounded there by the
  engine, and the differences are applied to the solid as the general
  route of amendment "M5c" applies them. This is that amendment's rule (the
  round keeps its surface, the feature it reaches is trimmed), the narrow
  face trimmed to nothing. It is built only where nothing of the narrow
  face is left. (#1237)
  - The differences are the rounded copy's from the solid, not from the
    copy. What the copy changed by losing the narrow face is the round's
    too: a corner its neighbours close past it, which the ball does not
    reach, or a slit under it that no ball enters.
  - Taking the face off changes the solid between it and its neighbours'
    planes. Where the crease stands beside the solid, the copy loses a
    sliver there. A ball inside the solid reaches into it across the plane
    carried on past the narrow face's far edge only where that edge
    stands farther from the crease than the crease's own setback. Where
    the crease stands off the solid, the copy gains the sliver, and the
    round takes back only what lies within its setback and outside its
    ball. So the face is taken only where each of its corners lies within
    the crease's setback of it and the crease's ball stays clear of it,
    both read exactly on its outline, the faces closing the crease
    planes. The copy's crease is rounded by the planar engine alone, so
    the ball read is the ball built. A knife whose narrow face ends at a
    reflex corner past which the next face turns only a little is handed
    back: the crease there sets back far less than the knife is long.
  - Where the turn is near a half turn the setback is long, and both of
    the edge's faces may be narrower than it. The narrower is taken.
  - Where the face beyond already meets the other face along an edge
    from an end of the seam, the crease they close in runs on as that
    edge. Rounded on the copy, the round would run along that edge too,
    which was not asked, so this route hands the seam back. A slit floor
    whose far edge leaves the seam at its end is of this kind; its round
    is the next item's.
- **A slit floor (#1237).** A seam between `F1` and a narrow face `F2`,
  the floor of a slit no ball enters. The face `G` past one of `F2`'s
  sides already meets `F1` along a concave edge out of the seam's end
  `V`. The ball touching `G` comes down on the crease where `F1`'s plane
  meets `G`'s, past `V` buried under `F2`.
  - `F2` is a triangle on the seam whose two other sides are straight
    and meet at `Q`. The faces past them are the slit's mouths: planes,
    the end faces at the seam's ends, meeting each other along an edge
    out of `Q`. `F2` is narrower than the ball's setback across the seam.
  - The slit is the tetrahedron on `V`, `W`, `Q` and the point `X` where
    `F1`'s plane meets both mouths'. A proved run closes it only where the
    slit is one no ball enters, by the next two items, and the run's end
    past it is proved, by the item on the end plane. Any other slit is
    handed back to the routes after this one, which build it or refuse
    it by name.
  - No other edge of the solid meets the slit but at `V`, `W` or `Q` or
    along `Q X`. A straight edge is clipped to it exactly. A curved
    edge, or a face that is not a plane, must stand
    wholly outside one of its planes by its guaranteed bound. A plane
    crosses it only through `F1` or `F2`, so only along an edge.
  - No ball pokes through a mouth. Across a mouth's foot, the mouth is
    the segment from `F1` up to `Q`'s height `h`, at air angle `beta`
    with `F1`, of length `L = h / sin beta`. A ball pokes through it only
    with its centre within a radius in front of it: in the rectangle
    `[0, L] x [0, r)` of the mouth's own coordinates, over the stretch of
    the foot under the mouth. Centred `d` past that stretch, it reaches
    the mouth only within `sqrt(r^2 - d^2)`. In each slice `F1` holds a
    band of width `w` in front of the foot, found by clipping `F1`'s
    straight edges to the slices exactly and bounding its curved ones.
    A ball off the solid lies at least a radius from that band. The
    distance to the band is convex, so its most over the rectangle is at
    a corner. The mouth is shut where every corner lies nearer the band
    than a radius, in the slices under the mouth and in eighths of a
    radius past either end, each by its narrowest band and its widest
    reach. Where `G` leans out over `F1`, `F1` must also reach under the
    mouth's top. Over a floor without end this is `h <= r (1 + cos beta)`
    for `beta` past 90 degrees and `h <= r` for a square mouth, and that
    bound is also checked on its own. A floor ending 0.05 of a radius in
    front of a square mouth open 0.9 of the radius, or of a mouth leaning
    back 110 degrees open 0.65 of it, leaves a ball resting on the
    floor's end reaching into the slit. Both are handed back. The
    rectangle stops where the other mouth crosses the foot, so it holds
    every reaching centre only where that mouth stands square to the
    foot; the check is claimed for those only, which are all the end's
    proof below admits. An `F1` edge on the foot's line is passed over
    only where `F1` lies in front of it; a band that cannot be read is
    taken as none.
  - Either end of the seam can be `V`. Where both read so, the run is
    the one whose crease runs nearer the seam's direction, and none
    where the two run alike, so the reading does not hang on which side
    a probe meets first.
  - Its run is that crease's, from the plane square to it through `V` to
    the end face's plane at the seam's other end, both caps flush.
  - Past `V` the crease is the edge `F1` and `G` already meet along. It
    is not asked, and it stays sharp. The fill subtracts the run's balls
    centred past `V`, but a ball centred just past `V` off the run's path
    can still reach a sliver next to `V`: 0.0007 within 0.022 of `V` on
    one measured part. That excess over the rolling-ball closing is the
    flush cap's, as on any round stopped flush mid-crease, and is
    accepted. On the tested part a rolling-ball closing finds none.
  - Past the end plane nothing walls the crease: the end face stands
    behind `G`'s plane. The run is closed only where `G` stands square to
    `F1`, the end plane square to the crease, and `F1` holds a band a
    radius wide, found as for the mouths, in front of `G` from `X` to a
    radius past it and in front of the end mouth over its last radius
    before `X`. A ball centred past the end plane within reach of the
    fill is centred over one of those bands, so at least a radius over
    `F1`. Take `t` past the end plane, `s` in front of `G` and heights
    over `F1`. A point of the fill has `t <= 0`, `u` in front of `G` with
    `0 <= u <= r`, and `w >= 0` under the run's centre in its slice;
    clear of the run's ball, `u^2 + w^2 >= 2 r u`. The squared distance
    is at least `t^2 + s^2 - 2 u s + u^2 + w^2`, so at least
    `t^2 + s^2 + 2 u (r - s)`. With `s >= 2 r` it is over
    `(s - u)^2 >= r^2`; with `r <= s <= 2 r`, as `u <= r`, it is at least
    `(s - r)^2 + r^2`. A centre with `s < r` clears the vertical line
    where `G` meets the end plane: below `Q` it opens the slit, which no
    ball reaches, and from `Q` up it is the solid's edge as far as the
    last station's touch on `G`, which the run's proof finds on `G`. So
    `t^2 + s^2 >= r^2` and the bound is `r^2 + 2 u (r - s) >= r^2`. Each
    of the four conditions is checked exactly and a slit failing one is
    handed back.
  - Without them the premise fails. Where `F1` ends at a convex edge
    near `X`, a ball resting on that edge past the end plane sits lower
    than a radius over `F1`. Where `G` leans or the end plane stands
    oblique, the line where they meet leans and the bound on `t` above
    no longer follows. The sampled parts all fall here: `G` at 96, 130
    and 144 degrees to `F1`, the end planes 3 to 9 degrees off square to
    the crease, and on one of them `F1` narrowing from 0.53 of a radius
    at `V` to 0.28 a radius past `X`. They are handed back.
  - Where `F1` beside the crease is as wide as the setback the ball
    touches `F1`. Where narrower it rests on `F1`'s far edge, a convex
    straight edge with a plane past it; a curved face past it is handed
    back. Off the crease by a few degrees that
    edge puts the centres on an ellipse and the fill is fitted.
  - The fill is fused with the slit closed up to `G`'s plane: the
    tetrahedron.
  - Checked on a slit under a prism on a slab, its mouths square and
    their feet square at `X`, open 0.95 of the radius: the fill is the
    slit's tetrahedron plus the round's quarter-disc corner along the
    crease, to 1e-6. Floors ending near either mouth, a leaning `G`, an
    oblique end plane, a mouth open past the radius and a hole up through
    the floor are each handed back.
- **Not yet built.** Each of these is handed to the current path until its
  own layer: a ball carried across a change of support past the narrow
  face, an end met by other than one plane, two such seams meeting, a slit
  floor whose ball's contact runs off `G` before the seam's other end. A
  ball on a vertex is amendment "a round rolling round a vertex". A seam
  whose ball rests on a far edge and that meets a convex round of the
  same request at a vertex is refused by name: that corner, of both kinds
  past a narrow face, has no layer yet, and the request's own check would
  only name the band's setback across the narrow face. (#1237)

### Amendment: M5e, rounds carried on through an inside corner (#902)

Two rounded creases meeting at a corner that is reflex in plan (a notch's
inside corner, a pocket's rim) are each carried on past the corner, and
the solid keeps whatever lies under either band. A point is taken only
where it lies above both bands carried on, or above one and past the
other's wall, where the corner is open. On square walls this is the
rings' flush meeting in the bisecting plane. Off square in plan, or where
the walls lean (drafted or moulded pockets), the bands meet along their
own intersection: no flush cap or patch at the vertex holds that meeting,
and capping there left the corner standing.

- **Built** (straight convex creases between planes, where the rings
  decline) by the one boolean of amendment "M5a":
  - each crease's band carried on is its spandrel prism, the wedge of its
    two faces' planes far longer than the solid, less that wedge rounded
    by the engine (an exact cylinder);
  - each crease's tool is its spandrel where, at each end shared with
    another asked crease, it also lies past that crease's wall or within
    its spandrel;
  - the solid is cut by the tools.
- **Ends.** A crease end met by no other asked crease must carry its band
  out of the solid, so the band ends flush on the faces it meets.
  Anything else is handed back.
- **Rims.** A rim (an arc between a plane square to its axis and a
  coaxial cylinder or cone, convex: a drum's, a bore's, a D-shaped block's)
  meets a straight crease or another rim at such a corner by the same rule.
  Its band carried on is its section turned about the axis over the arc,
  and past each end the end section run straight on along the arc's
  tangent there. Past its wall is the open side of the wall's cylinder or
  cone. The section's other sides stand off the wall's surface, so no tool
  face lies on the solid's own cone.
- **A convex turn.** In a request holding an inside corner, two creases
  meeting at a corner convex in plan each run out past the vertex as they
  do alone. A request of convex turns alone is left to the routes that
  close it, in one piece where they can. Where none does, each crease
  meeting the others only at vertices of three edges, across a convex
  turn on the face they share with the third edge left sharp, is rounded
  as it is alone, and the cuts take their union (`engine/alone.rs`).
  The bands then meet along their own intersection: the mitre of two
  equal straight rounds, and the general form of it where their sections
  differ (a D-shaped block's arc and chord). This is SOLIDWORKS' default
  for fillets meeting at a corner, which extends the fillet faces until
  they intersect. A rim's round alone runs on as amendment "corners where
  a round's rail misses" sets out.
- **A free end into the material.** Where a crease end met by no other
  asked crease runs on into the material, the band ends flush on the one
  plane the crease meets there, cut to the crease's side of it; past the
  crease's middle the clip does not reach, so the band carried on past
  the other end stays that end's.
  - **The same for a rim, and on a curved end face** (2026-11-16, by
    survey). SMLib's corner of one rounded edge of three, mixed in
    convexity, says "the end face will be extended out to the fillet
    surface". Where the rounded edge shares its convexity with one
    neighbour, that edge is extended to meet the rail too. Either way the
    band ends flush on the end face's surface, carried on past the face.
    The one face a crease or a rim's arc runs into at such an end is that
    end face, whatever its surface: a plane, a cylinder, a cone or a torus
    (`engine/flush.rs`), an earlier round's band among them. A rim's arc
    also ends on a band it runs tangent to; a straight crease ends only on
    a face standing across its way, and runs out past a band it merely
    touches (a block's corner rounded one edge at a time). Near the end, the band loses what lies on the far side
    of that surface from the crease. A lone straight crease with such an
    end goes through the carried-out route, carried only a few radii past
    that end. A rim goes through the run-on rims' route.
  - **A rim's band takes nothing past its wall.** The rim's tool stands
    off its faces' surfaces, so that no tool face lies on the solid's own.
    Where the solid holds material just past the wall near an end of the
    arc (a block leaning against the drum, at an inside corner), the tool
    loses that material: its standoff takes nothing the solid holds beyond
    the wall.
  - **Figures that change.** The current path capped a rim's band in the
    plane through the axis at such an end, so the keyhole's rounds lost
    the whole corner over their arcs (`chain.rs`). Rounded one edge at a
    time, the drafted drum on a leaning block takes its corner by the
    crease's rule when the rim is rounded first. With the crease first, the
    crease's band ends flush on the drum and, the block's wall leaning
    out, that end crosses the strip of the drum between the rim and its
    ball's contact; the rim's band would have to run on over the crease's,
    which no route builds, so the rim is refused by name. Separate rounds
    depend on their order, as in every application.
  - **A crease past a rim's flush end.** A rim's band ending flush on a
    plane leaves a piece of that plane beside the face it ended on; the
    route merges the two, and the crease along them is one edge again, to
    its real end on the band. A crease ending at an earlier band it runs
    tangent to ends there only while its line carried on stays on the
    solid (one of its faces runs on past the band); where the line leaves
    the solid over the band, it runs out as #1098 says. Past a torus band
    from outside lies its tube and, within the tube's height, the ring's
    hole beyond the tube's centre circle: a crease carried on through the
    tube does not come out again on the other side (`engine/flush.rs`).
- **Not built.** Two bands carried on that would pinch the solid where they
  meet (a crease turning back on itself, its notch and the bands' overlap
  past the corner meeting on the corner's line) fail the solid's guard and
  are handed back.
- **Refused by name: zero thickness.** A rim's band run on past its
  corner whose own figure leaves the solid touching itself along an edge
  (an earlier band and this one meeting their walls at one depth, the gap
  between them closing to the edge, material on both sides) is refused by
  name. SOLIDWORKS does not allow such zero-thickness geometry either
  ("Zero Thickness Geometry": edges or vertices that do not join the
  adjacent geometry, non-manifold; help.solidworks.com, Error Message -
  Zero Thickness Geometry). `guards::touches_itself` reads it: two faces
  back to back at an edge that part away from it with void between them.
  Faces folded flat on one another (no gap) are still handed back.

### Amendment: M5f, a strip's end cut by its end faces' planes (#902)

A strip of the rounds' sheet ends flush in the third face of a vertex of
three (§4.3), cut by that face's plane. Two more ends are cut the same way,
by the end faces' planes, as mainstream CAD caps a blend on the faces
around its end.

- **Two faces beyond, meeting on an edge left sharp.** One round at a
  vertex of four faces (a pyramid's base corner, its ridge rounded): the
  strip carried on is cut by the plane of the face beyond each of its own
  faces, from its corner on the face beside it to where the two cuts meet
  on the sharp edge, past the vertex. The sharp edge's end comes off with
  the strip, and each face beyond ends on its cut. Each cut is the
  section's exact plane end, trimmed where it crosses the other plane,
  found once on it. Built for a convex round beside a convex sharp edge,
  each cut within its face and the meeting point within the sharp edge.
- **Past the face, under a roof.** A leaning end face whose plane runs on
  past its edge through the round's material (a rib running up under a
  roof): the strip's end there stands in that plane, which caps it, the
  face carried on over the cap. Each point of the end must lie in the face,
  or in its plane with the solid's material on both sides of it at the
  vertex, read from the vertex's local cone.
- **Local cones at reflex corners.** The vertex's local cone reads each
  face's sector the wide way round where the face's corner there turns
  past a half turn, from the turn of its ring against the ring's winding.
- **A crease carried out at both ends.** A straight convex crease between
  planes that no other route closes (a chord's crease on a D-shaped block,
  its ends on the drum, square, drafted or overhanging), whose ball sits on
  both faces along it and whose band carried on past each end leaves the
  solid: the band ends flush on the faces it meets there, as a free end
  of amendment "M5e" does. Each end's faces meet the crease's at an
  angle; a face running on tangent from them (a band an earlier round
  left) is that round's to meet. Its tool is its spandrel carried on, which must
  meet the solid in one piece, so it takes the band and nothing farther
  along its line. Asked edges meeting or sharing a face are left to the
  routes that check their bands against each other.
- **A rim asked by one of its arcs.** Where a boolean leaves a closed rim
  as several arcs and the request asks some of them at one radius, the
  rim's other arcs join at that radius for the curved routes: one value
  rounds a tangent chain (amendment "what M6 refuses by name"), and the
  current path rounded the whole turn where the rim closes. A rim that
  stops, or arcs asked at different radii, are as asked.
- **Unproved faces.** A round's face whose proof within its material
  neither clears nor finds a point past it (a patch tangent to a face only
  to its fit) is handed back, not refused. One found standing past the
  material is still refused.

### Amendment: vertex-only rounding is a local corner feature

The vertex APIs are not shorthand for an edge selection. This distinction
matters when the last old constructors are removed: rounding all incident
edges removes entire strips that `round_vertex` must leave sharp.

**Public documentation surveyed.** No implementation source was read.

| Source | Evidence and limits |
|---|---|
| Blender 3.6, [Bevel Edges](https://docs.blender.org/manual/en/3.6/modeling/meshes/editing/edge/bevel.html), Affect: Vertices | Explicit vertex-only operation: “Only the areas near vertices are beveled, the edges remain unchanged.” It distinguishes vertex and edge selection. Its tessellated profiles are not an oracle for an exact B-rep sphere or for the size of its caps. |
| Fusion, [Fillet reference](https://help.autodesk.com/cloudhelp/ENU/Fusion-Model/files/SLD-REF-FILLET.htm) | Solid fillets select edges, faces or features. Rolling Ball and Setback describe corners where fillets meet; there is no documented standalone solid-vertex selection. This is not evidence that vertex-only rounding is refused. |
| Creo, [Round Transition Types](https://support.ptc.com/help/creo/creo_pma/r9.0/usascii/part_modeling/part_modeling/Round_Transition_Types.html) | Corner Sphere applies where three round pieces overlap. Setback distances modify that transition. Stop at Reference terminates at a specified datum point or plane. None defines rounding every incident edge merely by selecting a vertex. |
| Papers [5–7], and Salvi's [public abstract](https://arxiv.org/abs/2002.11347) | The setback literature separates the edge bands from the vertex opening. The abstract describes boundary interpolation from positional information, not a G1 guarantee or a vendor's vertex-only default. The papers and existing surveys therefore do not settle the standalone feature's cap placement or its refusal domain. |

The public ACIS documentation mirror could not be consulted because its
certificate did not match its hostname. The publisher's paper page returned
403. Neither supplies evidence for an additional refusal. The earlier
vendor survey in §13 still governs edge-round transitions; it must not be
extended to this different selection mode by assumption.

**Rule and compatibility boundary.**

- `round_vertex` changes only the corner. Where one ball fits, the corner
  is its spherical polygon. Each unrounded incident edge ends on its
  plane through the ball centre square to the edge, leaving a planar cap.
  These caps are intentional G0 stops, not failed G1 joins. Existing bands
  consume their caps and meet the same spherical polygon at G1. A band
  stopped by a different feature is not extended across that feature.
- Where no single ball touches all planar hosts, retain the exact envelope
  of feasible ball centres: spherical pieces at the offset region's tips
  and cylindrical pieces along its ridges. Do not replace it with an
  all-edge request's unconstrained vertex patch. Three curved hosts seat
  their ball by their surface offsets; radial end planes close that local
  spherical corner against the original solid.
- `round_vertex_setback` explicitly requests the incident edge bands as
  well as the corner. It retains one generated filling face over its
  opening; `round_vertex_setback_sharp` retains the point patch at the
  sharp edge and one filling face over the remainder. Their caps, trims,
  requested distances, G1 checks and named G2 refusal are unchanged.
  Both use the engine's sections, face trims and assembly. The common
  filling and point-patch fitters remain geometric primitives, not the
  old cut-a-cell-and-resew corner constructors.
- Every newly exposed face, including a vertex-only planar cap, is
  generated by its source vertex. Inherited host faces remain inherited.
  Composition must retain distinct ownership when several vertices are
  rounded in turn. No new refusal follows from an undocumented vendor
  feature; existing domain and foreign-feature safety checks remain.

The independent box oracle is local: the volume removed at one square
vertex is `r³ (1 − π/6)`, not the volume removed by three full edge bands.
The sphere has centre a radius from each host plane, and its three caps
lie on the planes a radius along the three edges. These geometry and
ancestry contracts survive replacement of the construction.

### Amendment: corners where a round's rail misses (#902)

Two vertex classes the earlier amendments left open, settled by survey
(2026-11-15). The SOLIDWORKS, Fusion, Onshape and NX documents describe
the options at a corner (setbacks, rounded or smoothed corners, rolling
ball or setback corner types, overflow handling), not what a round does
where its rail misses the edge it should meet. The SMLib manual's
fillet corners do, classing each vertex by how many of its edges are
rounded and by the convexity of all its edges:

- one rounded edge of three, all of one convexity: "the end face will be
  trimmed back to the fillet surface";
- two rounded of three, of one convexity, the third of the other: "the
  rail curves that are in the same face must be extended and/or blended
  to meet", and a corner patch is created.

Sources: SMLib, *Fillets* (docs.nvidia.com/smlib/manual/smlib/fillets);
SOLIDWORKS, *Constant Size Fillets*; Onshape, *Fillet*; Autodesk Fusion,
*Create a fillet*; Siemens NX Open, `EdgeBlendBuilder`. One request
rounds its edges as one operation, so the order its edges are asked in
changes nothing (as in every application, where only separate fillet
features depend on their order).

- **Two rounds at an inside corner whose rails meet past the face.** Two
  rounds of one sense meeting where the edge left sharp at their vertex
  is of the other sense (an inside corner): their rails on the face both
  share are extended to meet. Where they meet within that face, the
  bands meet along their own intersection, as amendment "M5e" (#1062)
  builds them. Where the extended rails meet only past the face (a crease
  turning back nearly on itself, its notch narrower than the bands), the
  rails are blended to meet on that face and the corner closed by the
  ball rolling round the sharp edge (section 13, question 8: the ball
  rests on the edge):
  - each band ends in the plane through the sharp edge square to its own
    crease, where its ball touches that edge;
  - between the two, the ball rolls round the sharp edge on the
    material's side, touching it and the shared face: the corner is the
    bands' section turned about the edge through the angle between the
    two end planes behind the vertex, G1 to both bands (all three sweep
    one section square to its plane where they meet);
  - the blended rail is the circle of the radius about the vertex on the
    shared face, tangent to both rails.
  Built for rounds of one radius whose sharp edge stands square to the
  shared face, the turned section's surface exact (a horn torus about the
  edge); other such corners are handed back. The bands are not carried on
  into one another there: carried on, their overlap past the corner and
  the notch meet on the corner's line, which pinches the solid.
- **One round whose rail crosses the adjacent edge away from the vertex.**
  One rounded edge at a vertex of three edges of one convexity (a boss's
  rim where a rib's wall leaves it, turned towards the material). SMLib's
  case has the end face trimmed back to the fillet surface where the
  rails meet the edges beside them at the vertex. Here the rail on the
  cap meets the edge it shares with the end face only well back from the
  vertex, and the boss's circle carried on can run back into the rib
  before it does (where the rib holds the boss's centre), so the case is
  extended:
  - the round's surface runs on past the vertex along its own spine (a
    rim's torus about its axis) only while the end face trims it: while
    its contact on the cap stands in the solid and its contact on the
    wall's surface carried on stands outside it;
  - it stops at the first station where that trim reaches either
    contact (the cap's contact leaving the solid, or the wall's contact
    entering it), and where it stops inside the material it ends in the
    plane through the axis there;
  - over the stretch it runs on, it takes what of its section the solid
    holds, and the end face is trimmed back to it.
  It is not capped in the plane through the vertex, which leaves material
  the ball takes standing, nor run on into the material past where the
  wall's contact enters it, which would cut a groove with a cliff on the
  wall's surface carried on.
- **Not a rim that stops.** An arc whose circle's arcs on the solid run
  the whole turn (a rim a boolean's seams split) has no end: one radius
  rounds the tangent chain ("what M6 refuses by name"), so the rim is
  rounded whole, as the curved routes round it with its seams dissolved,
  and not by this rule, which would leave the arcs not asked sharp.

### Amendment: a band's run past its end (#902)

Amendment "corners where a round's rail misses" runs a rim's band on
past its vertex while its contact on the cap stands in the solid and its
contact on the wall's surface carried on stands outside it. Amendment
"M5f" and the oblique rim arc run a band on "until its section has left
the solid". On a drum cutting a cube's corners the two part: the cap's
contact circle touches the cube's side at one point, a quarter turn from
the corner, and stays on the cap past it. Read by contacts, the band runs
on along the whole side to the next corner, taking a sliver that meets
the corner's own only at that point. Read by sections, it stops there.

**Survey.** SMLib's manual (*Fillets*) trims a surface fillet "to the
first intersection with a boundary of one of the base surfaces" (minimal
trim), and at one rounded edge of three of one convexity "the end face
will be trimmed back to the fillet surface". SOLIDWORKS' "Keep surface"
and the Parasolid family's notch trim the face a round overflows to it
(amendment "M5c, non-local rounds keep their surfaces"). None runs a
round on past the first boundary its contacts meet.

**Rule.** Past an end with no face standing across its way, the band runs
on along its spine and the end face is trimmed back to it, up to the
first station where either contact meets a boundary:
- the cap's contact meets an edge of the cap, crossing it (the contact
  leaves the solid) or touching it (the section's material shrinks to a
  point there: the section has left the solid);
- the wall's contact, carried on, enters the solid.
That station is found exactly: the cap's contact circle is intersected
with the cap's edges, touching points included. At a crossing the tool
runs half a step on, holding nothing; elsewhere it ends in the plane
through the axis there. This is one rule for both readings: where the
contacts cross the boundaries, the sections leave the solid at the same
station; where the cap's contact only touches, the section leaves and the
contacts alone do not see it.

### Amendment: a corner patch held within a convex corner (#902)

A corner's transfinite patch is interpolated on a net and held to the
bands' fit target against its sides. Between the sides it can lean past a
face it is tangent to along its side: a pyramid's apex at alternating radii
stood 4.7e-3 past the face, against a fit of 2e-4. P5 does not prove such a
patch, and declines it.

Over a convex corner, whose material is the half-spaces of its faces'
planes, a patch P5 did not prove has its net held within those planes
(`ogeom_algo::net_held_within`; docs/research/vertex-patches.md, §B):
- **Kept rows.** The net's two outermost rows each way are kept as they are.
  They carry the patch's sides and its derivatives across them, so its
  tangency to the bands holds by construction.
- **Moved points.** Every other point standing past a plane moves to the
  corner's nearest point. That point is the one minimum of the squared
  distance under the planes' inequalities, found by trying the planes'
  active sets in a fixed order over the planes sorted. The held net is the
  same to the bit whatever order the corner's edges are asked in.
- **Proof.** A B-spline with positive weights lies in the hull of its net,
  so the patch lies within the corner. P5 proves it again on the stored
  surface, as the independent guard. A bound it cannot settle is not read as
  inside.
- **Infeasible.** Where a kept point stands past a plane by more than the
  fit, no such net exists. The patch is not held and is declined as before;
  scaling the cross-derivative rows is not tried.

### Amendment: rounds either side of a cusp (#902)

Where a flat side runs tangent into a drum's wall (a plate's side into a
boss), the top between them narrows to a cusp at the tangent point. The
top's rim on the wall (the boss's foot) and the top's edge with the side
continue each other through the cusp, one concave and one convex. Where an
asked rim and an asked straight edge leave the cusp on the same side, the
two bands turn through an S, the trimmed assembly's cusp patch. This
amendment covers the requests where they do not: the foot alone, or the
foot on one side of the cusp and the edge on the other.

| Source | What it says |
|---|---|
| SOLIDWORKS, Fillet PropertyManager, "Overflow Type" | Where a fillet runs into adjacent geometry, "Keep surface" trims the fillet by the adjacent face; "Keep edge" keeps the adjacent edges and splits the fillet. [help.solidworks.com, Example: Overflow Type] |
| Fusion, Tangent chain reference; fillet best practices | A tangent chain is selected as one set; fillets that pass from concave to convex edges are best made as separate fillets, concave first. [help.autodesk.com, SLD-REF-TANGENT-CHAIN; Autodesk blog, Fillet Best Practices] |
| Onshape, Fillet help and forum | Tangent propagation extends a fillet along tangent edges; fillets passing from convex to concave edges are reported as unreliable. [cad.onshape.com/help, Fillet] |

No application documents a blend between a convex and a concave band of one
tangent chain other than as separate fillets. Where a band runs past the
face it stands on, the documented choice that keeps the round whole is to
trim it by the adjacent face. So:

- **Rule.** Each band is built as it is alone. A rim's band runs over its
  arc and ends in the meridian planes through the arc's ends. Where it runs
  past the side at a cusp, the side's plane trims it, and its fill ends
  flush with the side. A straight edge's band ends in the plane square to
  the edge through the cusp, as a band ends where a round of another kind
  continues it tangentially, and at its far end in its end face's plane.
  The request builds the same solid in any order.
- **Built** as the one boolean's tools (amendment "M5a"). A rim's tool is
  its section (the corner between the cap and the wall less the ball's
  disc, or the ball's fill) turned about the drum's axis over its arc. A
  straight edge's tool is its section swept along the edge. Only the
  round's own face (the torus or the cylinder) is named for its edge. The
  tools are applied in the solid's order of its edges, so the request's
  order does not change the result.
- **Refused by name:** a rim and a straight edge leaving a cusp the same way
  on one side of it while the top runs on past the cusp with its edges
  there left sharp. The S has nothing to close against on the cusp's other
  side, and the request is refused with a request to round the chain on
  both sides (the trimmed assembly's S), as before. Superseded where the
  trimmed assembly builds it: amendment "a cusp's S on one side while the
  top runs on".
- **Not this route:** a rim and a straight edge leaving a cusp the same way
  where the top ends at the cusp (the one-sided S); a rim on a cone; any
  other edge in the request.

### Amendment: a rim arc ending obliquely on a flat (#902)

A drum cut flat across its rim leaves the cap's rim an arc whose ends meet
the flat obliquely: the flat's plane neither holds the rim nor stands
square to it there. Rounded alone, where does the round end?

- **Rule.** The ball rolls on past each end through the corner it still
  finds in the solid, while its contact on the cap stands on the cap, and
  the flat's plane trims it. No sliver of sharp crease is left between the
  cap and the flat. This is the trim by the adjacent face that SOLIDWORKS
  documents as its "Keep surface" overflow [help.solidworks.com, Example:
  Overflow Type]. It matches how a straight round ends on its end faces'
  planes (amendment "M5f").
- **Built** as one tool of the one boolean (amendment "M5a"): the rim's
  section (the corner between the cap and the wall less the ball's disc,
  or the ball's fill) turned a whole turn about the drum's axis, cut by the
  plane of each face the arc ends on. Only its torus is named for the edge.
- **Also built so:** an arc in pieces of one circle asked together (a
  wall's seam splits a drum's foot), a concave arc (a drum standing on a
  block's top over its side, its foot filled and the fill cut back to the
  side), and an end on a plane square to the arc (a meridian plane: the
  whole turn cut there ends the round flush in it, as §4.3 ends a strip in
  its third face). The cap and the wall must share no edge but the arc's
  pieces: the whole turn rounds every edge they share.
- **Not this route:** an arc ending on more than one face at an end or on
  a curved face, and an arc asked with other edges.
- **The run-out is bounded.** The whole turn is cut only past the end
  faces' planes, so it is the run-out only where, round the circle away
  from the arc, the rim's section stands wholly past one of those planes
  everywhere but within four radii of either end. The section lies in the
  triangle on its corner and its two touches. A point `rho` off the axis
  and `h` along it, turned by `theta`, stands past a plane where
  `a + rho b cos(theta - theta_n) + h c > 0`, so the three corners do over
  one arc of the circle, read in closed form. Where they do not, the route
  hands back. That is so where the ball's touch on the cap never crosses
  an end face (the face nearer the axis than the touch circle: a cube's
  corner shaved by a drum, rounded wider than the drum stands off the
  sides). There the run on would take a sliver off the side all along and
  round the drum's next corner, which the turn met before. The round
  is then the arc's own band, ended in the planes through the axis at its
  vertices (amendment "contour chains on swept walls": a split rim that
  stops is restricted to its own arc). The mainstream overflow, a trim by
  the adjacent face, has no end here; the band ended at its vertices is
  the bounded answer. Within the run-out the turn
  must leave every face but the cap, the arc's walls and its end faces as
  they stood, read on the boolean's own result. (#1237)

### Amendment: contour chains on swept walls use engine-owned tools

A contour here is a chain of constant-radius creases on a planar host
whose other faces are straight walls, circular walls or walls swept from
fitted profiles. A tangent continuation may cross a split between planar
hosts. The rules are the existing end-trimming and marched-junction
rules, which mainstream systems share: a straight run under an
overhanging planar roof ends on that roof's plane; a split rim that stops
is restricted to its own arc; a fitted crease meeting its contour at a
re-entrant turn includes the junction between the two bands. No new
vertex type is introduced and nothing beyond the request is rounded.

The route is the last the engine tries. A rim whose band runs on past a
free end (amendment "corners where a round's rail misses") and every
other route keep the requests they take, so the route only receives
requests no engine route closed before it.

The engine builds every section on the original solid, using the whole
request for tangent stops and junction planes. The exact planar section,
revolved arc and marched band supply unapplied tools; no contour adapter
calls the old edge dispatcher, intercepts an old constructor, or applies
one edge before constructing the next. The tools retain their source-edge
credits when their adjoining caps are joined. Topology, fitted-contact
error, orientation and generated history remain independently checked.

The rib's straight and curved sections already have independent section
area, centroid and turn-moment oracles. For the radius-one fillet on the
closed pocket floor, the added volume is `L A - 2 pi M`, where `L = 18 pi`
is the perimeter, `A = 1 - pi/4` the corner-section area and
`M = 5/6 - pi/4` its first moment. The pocket's unrounded volume is
`30*30*10 - 5*(45 pi)`: a five-deep 120-degree annular sector of radii
6 and 12, with two radius-three semicircular ends. This independently
derived oracle replaces the recorded rounded-volume figure without
changing its tolerance.

### Amendment: rolling corners (#902)

`fillet_edges` closes a vertex where convex and concave rounds meet on one
G1 patch between the bands' ends (§13, questions 2 and 7). Users of other
systems also expect the corner the rolling ball itself makes, with no
patch. This amendment adds it as an option, `FilletCorner::Rolling`, through
`fillet_edges_corner`. `FilletCorner::Setback`, the default, is
`fillet_edges` unchanged.

**What the systems offer.**

| System | Behaviour |
|---|---|
| Autodesk Fusion [P44] | A corner type per fillet feature, **rolling ball** or **setback**. Asymmetric fillets always take the setback. |
| SOLIDWORKS [P45] | **Round corners**: constant-size fillets with "a smooth transition between edges", the ball's own corner. Setbacks are a separate, opt-in section. |
| SMLib [14, S1] | Equal radii at a vertex: the ball's sphere where it touches all three faces, and rolling-ball surfaces where a ball rolls round an edge's end. Coons patches only where neither fits. |

**Rule.** With rolling corners asked, every vertex where two or more of the
rounds meet is closed by the ball rolling through it. Every new face is a
plane, a cylinder, a torus or a sphere, and every contact is G1. The result
does not depend on the request's order.

- **Three rounds of one sense:** the ball's sphere, as by default.
- **Two convex and one concave, or two concave and one convex** (the lone
  round), at a vertex of three planes with every edge rounded at one
  radius `r`:
  - The lone band runs unbroken to where its ball touches the face across
    from it (the cap).
  - The other two bands end square at their corners on their other faces.
    Between those ends their ball rolls round the lone band's end, touching
    the cap and the lone band, so its centre runs on the circle of radius
    `2 r` about the lone band's axis, in the plane of the bands' centres.
  - The corner face is the torus that ball sweeps: major radius `2 r`,
    minor radius `r`, its axis the lone band's axis.
  - It meets the lone band along that band's end arc (the torus's inner
    equator), each straight band along a meridian, and the cap along its
    contact circle of radius `2 r`.
  - This is a torus only where the lone round's edge stands square to the
    cap, so the bands' centres stay `2 r` off its axis on a circle.
    Elsewhere the sweep is a canal surface on an ellipse, which is not
    analytic, and the vertex is refused.
- **Two rounds of one sense beside an edge left sharp:** the bands meet
  along the curve where they cross, as by default.
- **Refused by name, naming the vertex**, never closed by setbacks
  instead:
  - a vertex where convex and concave rounds meet that touches a curved
    face, or joins other than three edges (where the rounds are of one
    sense the default's corner is taken: amendment "rolling corners on
    curved faces");
  - radii that differ;
  - a convex and a concave round beside an edge left sharp;
  - a lone round's edge not square to the cap;
  - any vertex the default would close on a patch.

  A request that lies outside the engine's rounds between planes (a round
  reaching a face beyond its ends, a face with a hole) is refused too.

**Oracle.** With every edge of a prism rounded, the rolled body is the
opening of the prism's closing. Its volume follows from the cap's offset
region by slices. The printCAD stairs (three blocks, ten faces, 24 edges,
`r = 1`) give `4966 + 157π/3 + π²`. That equals the blocks less the
straight spandrels, `(1 − π/4)·r²·L` each, the twelve octant corners at
`r³(1 − π/6)` each, and the four elbows, each giving back
`r³(1 − 7π/6 + π²/4)`.
A boss 6 square and 6 high on a plate 20 square and 4 thick, rounded at
`r = 1` on its upright edges and its foot, gives `1808 + 17π/3 − π²`. There
each elbow takes `r³(1 − 7π/6 + π²/4)`, the same term with its sign turned,
as rounding the complement turns it.

- [P44] Autodesk Fusion API, `FilletFeature.isRollingBallCorner`:
  https://help.autodesk.com/cloudhelp/ENU/Fusion-360-API/files/FilletFeature_isRollingBallCorner.htm
- [P45] SOLIDWORKS, Constant Size Fillets (Round corners):
  https://help.solidworks.com/2019/english/SolidWorks/sldworks/r_constant_size_fillets.htm
- [S1] NVIDIA, SMLib Fillets: https://docs.nvidia.com/smlib/manual/smlib/fillets/

### Amendment: a cusp's S, one side or two (#902)

Where a flat side runs tangent into a drum's wall, the top between them
narrows to a cusp at the tangent point T. A round of the top's edge with the
side (convex) and of its rim on the wall (concave), leaving T on one side,
cannot stand side by side within two radii of T: the round there is an S,
off the side in a convex arc and onto the wall in a concave one. Both sides
of T may be asked (a plate's side tangent to a boss: two S's) or one, where
the top ends at T (an arm's side running into a hub: one S).

- **Lobes.** Each side of T asked with both rounds is one lobe. The two
  bands end in the meridian plane through the point where their contacts
  cross on the top, each cut by it, so the lobe turns smoothly from the one
  band into the other.
- **Two sides: one patch over T.** The hole is the two lobes and, between
  them, the rim's contact on the wall and the straight strip's contact on
  the side; one patch closes it, standing clear of T, where the side and
  the wall are tangent. On a plate's side tangent to a boss the rounded
  solid is tangent within 3e-5 at every radius from a twenty-fourth of the
  wall's to a quarter, against the 2e-4 target. A patch per lobe
  over the S's feet (below) has its pole at T, where at small radii the two
  feet leave T almost parallel: there it held 1e-4 and missed the target at
  a twenty-fourth (2.2e-4), finer nets diverging. The two-sided cusp keeps
  the patch over T (user, 2026-11-17).
- **One side: the S's feet.** Where the top ends at T there is no second
  lobe to close against, and the hole is the lobe and the S's feet down to
  T. Below the lobe the S is read section by section square to the
  straight edge: where the top stands open `u` of what it does at the
  lobe's end on a face (open: from the side's line out to the wall's foot
  along the radius, which reads at every station, also where the lobe's
  end on the side lies past the foot's reach along the top, as it does
  for the wider rounds), the S turns `t` off each face, `cos t = 1 - u`,
  its foot on the side `sin t` of the lobe's depth below the top and on
  the wall `sin t` of its height above. Both feet run from the lobe to T,
  each meeting its band's contact tangentially at the lobe. The patch over
  the lobe and its feet has its pole at T; the lobe runs from a convex band
  into a concave one, which one polynomial patch cannot follow, so the
  patch is fitted on each side of the line from that join to the pole and
  joined there C1 on a knot line, one face. Edges the S meets at T (the
  side's edge with the wall below the top, the wall's seam) run on to T.
- **Held** to the bands' fit target, gap and tangency, either way.
- **Refused by name:** one lobe asked while the top runs on past T with its
  edges left sharp (amendment "rounds either side of a cusp"). Superseded:
  that case is built, see amendment "a cusp's S on one side while the top
  runs on".

### Amendment: a round rolling round a vertex (#902)

Where the narrow face is a triangle over the seam, the ball resting on its
far edge reaches the triangle's corner before the seam's end. Past it the
ball touches the corner alone: its centre runs on the circle where the
plane a radius over the touched face meets the sphere a radius about the
corner, tangent there to the path it had on the edge (§13 question 8: the
edge's pipe and the corner's sphere are tangent where the edge's touch
reaches the corner).

- **The case.** Amendment "M5d"'s run, where the touch on the far edge
  reaches an end of the edge inside the seam. The ball on the edge, then
  on the corner, are two pieces meeting on the arc's plane where the touch
  is at the corner; the corner's piece runs on to the seam's end.
- **Built** as M5d's tools, one a piece. The corner's band is the ball's
  arc from the touched face to the corner turned about the line through
  the corner square to that face, exact: a spindle torus, every arc ending
  on the corner. The edge's piece is fitted as M5d's are. Each fill is
  closed by the touched face's plane, the narrow face's plane from the
  crease to the support, and the arcs' planes at its ends. Where a
  piece runs to the seam's end, the arc's plane caps it where the plane
  crosses the seam's end.
- **Ends.** Not cut to the end faces' planes. Both end faces carry the
  support (the corner lies on each, and the far edge in one), so their
  planes pass through the balls' touch on it and would cut into the fill
  the support itself holds. The fill is each piece's sections whole, to
  the arc's plane through the seam's end, and the oracle sums those
  sections unclipped. Sampled point by point against the rolling balls
  (each point in its nearest centre's normal plane, outside that ball,
  between the seam's two faces and on the corner side of the chord from
  the touch to the support), the material past the end faces' planes is
  that region and nothing else. Cutting flush (the boolean does it on the
  exact band) takes 28% of the fill, the edge piece's whole touch on the
  touched face with it, which lies past the plane of the end face holding
  the far edge: its round would no longer meet that face tangentially.
- **Proof** as M5d's, the corner standing for the far edge, at every
  station whether or not the end faces' planes keep it: each ball's touch
  on its face lies on the face, no face of the solid stands nearer than
  the radius (the end faces and the narrow face asked too, so the ball
  meets the faces at the corner only at the corner), and the arcs' planes
  cross the seam in order. The edge's piece is proved on the edge, within
  its normal cone, up to the switch.
- **Not this route:** a corner where the circle and the edge's path do not
  meet within the seam, a corner on a curved face, a piece whose fill
  shell does not close.

### Amendment: inside-corner meetings on a solid holding seams

Rounds meeting at an inside corner (amendment "M5e") read the face both
creases share. On an imported solid with curved faces elsewhere, a seam
can split that face at the corner into two faces on one plane, and the
creases then share none. As for a solid bounded by planes holding seams,
the request is read again on a copy of the solid with its seams dissolved,
and the history is told of the solid as given. Nothing else changes:
where the solid holds no seam, or the dissolved solid does not close the
corner either, the request goes on as before.

### Amendment: edges split into collinear pieces (#902)

Three blocks stepping up, fused and unified, keep each straight side
edge of the step face as three collinear pieces: the unification merged
the faces, not the edges. The engine read such a solid as given only
where a seam ran into it, so with no seam left it declined, and the
current path rounded each piece as its own band and closed each inside
corner with its signed-corner box. Each side edge became three
cylinders with seams between them, and each inside corner kept the
parts of three faces inside its box as faces of their own, their
outline standing as edges.

- **The rule.** The engine reads a solid bounded by planes with its
  seams dissolved **and** its runs of edges on one curve joined, whether
  or not any face merged: a vertex only two pieces of one straight edge
  between the same two faces meet at is no vertex of the part's form.
  A round or chamfer of any piece is one of the whole edge, as tangent
  propagation carries a pick along its smooth continuations by default
  (SOLIDWORKS in the M6 refusals amendment's survey, Onshape in the
  amendment on varying rounds on curved seats). Pieces asked at
  different radii are declined there, as for pieces a seam split.
- **What it fixes.** The stepped block's every-edge round goes through
  the engine: one cylinder per straight edge, one sphere per convex
  corner, one G1 patch per inside corner (§13 question 7), and every
  original face one face. The setback assembly leaves no same-carrier
  pieces beside their parent faces on this class. The signed-corner box
  of the current path is not reached.
- **Unification joins edges by default.** `ogeom_heal::unify_same_domain`
  now joins each run of edges on one curve after merging faces, as
  `merge_edges` does, and counts both; its history modifies each face
  of a merged set into the merged face. Public documentation of
  mainstream refinement does the same: in CadQuery's `clean`, "adjacent
  faces and edges lying on the same underlying geometry are merged", and
  it runs after every boolean unless `clean=False` [P46]; build123d's
  `clean` returns the shape "with extraneous internal edges removed"
  [P47]. `unify_same_domain_with` and `UnifyOptions { edges: false }`
  keep the edges split; `unify_same_domain_around` merges faces only,
  since an edge it joined is another face's boundary too.
- **Pieces on one carrier merged after any route.** Other routes do
  leave them: strips applied by a boolean, rolling bevels meeting in
  corner pieces, a slab rounded at half its thickness whose top and
  bottom bands are one half cylinder. Every round and chamfer the engine
  builds is followed by one merge (`engine::merged`): the faces the
  blend made, unified with their neighbours on one carrier
  (`unify_same_domain_around`), the result checked, and the merge's
  history composed after the blend's. A face taken into another is
  modified into the merged face, so an edge still names the face its
  blend became. A cluster the unification leaves split (a band closing
  round its axis with no seam) stays split; splits between faces the
  blend left alone stay as the input held them.
- **A cusp is a pinch, not a smooth turn.** A concave band's end lies on
  the face it ends on, so the merge joins the two: an L-bracket's end
  face then holds the band's arc between the leg's top edge and the
  wall's edge, each tangent to the arc where they meet. The route for
  rounds either side of a cusp read those tangent points as cusps (a
  flat side tangent to a drum's wall) and built the rim's round as its
  separate tools, cut off at the "cusp". A cusp is where the top narrows
  to nothing: the straight edge and the rim's arc leave the tangent point
  the same way. Where they leave it opposite ways, the top runs on
  straight across it, the chain turns smoothly, and the route does not
  apply.
- **A cusp edge is not a fold.** P5 refused two faces meeting along an
  edge facing opposite ways as folded flat. Two elementary surfaces of
  different kinds (a rim's torus and a drum's cone) cannot lie on one
  another; meeting so, they are tangent along the edge and the material
  narrows to it, as a rim's band carried round past a crease's flush end
  leaves it (the crease's cone piece beside the torus). The fold guard
  holds where the two can coincide: one surface kind, or a B-spline or
  other non-elementary surface. The merge above joins the drum's cone
  that the crease's end split, and the rim's round carried past the
  corner, refused before for that edge and built by the current path,
  goes through the engine's exact route to the same volume.

### Amendment: rounds standing apart (#902)

A request can hold edges that no route closes together, though each group
of them closes alone: a boss's base rim and a rib's base creases on one
plate. The rib's creases end flush in its end faces' planes, beyond the
plate's top, and the curved assembly does not carry an end face over a
fill's end section, while the rounds asked alone are built.

- **Rule.** The edges fall into groups, two edges in one group where a
  chain of edges sharing vertices joins them. Where no route closes the
  request whole, each group is rounded as it is alone on the solid as
  given. What its rounds take off and what they add are its tools. Where
  every tool stands clear of every other group's (a gap wider than the
  confusion tolerance), the tools are applied as the one-boolean
  fallback's (`engine/apart.rs`).
- **Why it is the rounding asked.** A band built alone meets only the
  faces within its tool's reach. Where no other group's tool comes within
  that reach, no band of one group meets a band of another or a face
  another group changes, so the rounds asked together are the rounds
  alone. This is amendment "M5e"'s convex-turn rule (each crease rounded
  as it is alone, the cuts taking their union) for groups that do not
  meet at all, with fills as well as cuts. No new behaviour is defined:
  each group's result is the one the engine already builds for it.
- **In turn.** A group's tools are read by booleans between the solid
  and its rounded copy, which share every face but the round's; on a part
  whose faces the booleans cannot match (two bores crossing), they refuse.
  The groups are then rounded in turn, each on the result of those
  before, those holding a marched seat first (the march reads the solid
  as given more surely than a rebuilt one), and a group the engine does
  not round there is moved first, once. The rounds are those standing
  apart only where each later group's edges come through the earlier
  rounds as one edge on the same ends, and each face an earlier round
  made comes through the later ones with its edges as they were (a band
  that met it would cut a new edge into it); otherwise the route
  declines.
- **Not this route:** groups whose tools touch or overlap (their bands
  meet and the meeting is the routes' to close), a group the engine does
  not round alone, or a request of one group.

### Amendment: a straight crease run out across a curved face (#902)

Amendment "M5e" carries a straight crease's band out past an end that
runs out of the solid, the band ending flush on the faces it meets there.
Its seat check excused a contact in air only past a planar end face. A
curved end face can stand over the crease's faces before the crease
ends: a drum cut across a block's bottom edge overhangs the back wall, so
the edge's contact on the wall runs off the wall onto the drum short of
the edge's end.

- **Rule.** Per section 13, question 8, the contact that runs off its
  face onto the curved face the crease ends at ends there: the band runs
  on straight and the curved face trims it. The seat check excuses a
  contact in air past such a face as it excuses one past a planar end
  face, by the test amendment "a crease's seat past an earlier blend"
  makes: straight in from the crease face's plane, the first surface met
  is the end face's own cylinder or sphere, the point met on the solid's
  boundary and the way to it in air. A groove beside the crease is met
  first over a groove, and is not excused.
- **Past the gap.** Carried on across the gap the curved face leaves (a
  groove), the band can meet the solid again farther along its line.
  That piece is no ball's of this crease, which ended in the gap. The
  tool is kept to a box about the piece holding the crease's own
  spandrel, a radius past it and clear of every other piece's box;
  where the boxes meet, the route declines as before.
- **Oracle.** The grooved block's bottom edge and groove crease rounded
  together (`blends.rs`) are held to the rolling ball: the groove band's
  opening of the floor less the drum and the wall band's spandrel
  carried on until the drum trims it, each section bounded by
  1-Lipschitz cells.

### Amendment: a corner one ball rounds, from its bands alone (#902)

A corner of three convex creases asked together, where one ball a radius
in from all three faces fits, closes on that ball (the corner sphere, the
default of section 13, question 2). On a solid with a curved face the
trimmed assembly can build the corner but not every band's far end (a
straight band running out across a drum at its other end), and the
request went to the current path.

- **Rule.** No new behaviour: the corner is the rolling ball's. Where the
  three faces are planes or walls holding the material inside them, the
  solid is locally convex there, and the round is what no ball within the
  solid reaches. A point of a crease's spandrel is reached by no ball
  within that crease's two faces, so by none within the solid: each
  crease's round alone, carried past its ends as it is alone, is part of
  the corner's round. What is left of the round is the corner's cell: the
  points whose nearest centre of a ball within the solid is the corner
  ball's centre (the cone of the three faces' normals there), farther than
  a radius from it.
- **Build** (`engine/ball_corner.rs`). The ball's centre is solved a radius
  in from the three faces (Newton's method on their signed distances). It
  is proved to touch each face within its trim and to stand at least a
  radius from every face of the solid. Each crease's round alone is a
  tool. So is the cell: the normal cone, held within the three faces'
  tangent planes at the ball's touches moved a radius out (the solid stands
  within them there), less the ball. They are applied as the one-boolean
  fallback's.
- **Oracle.** The shaved cube's corner (`blends.rs`) takes the union of its
  three bands alone, in closed form, plus the cell outside it, integrated
  by rays from the ball's centre over the normal cone.
- **Not this route:** a face of another kind or a wall holding the
  material outside it, a vertex with a fourth edge, radii that differ, a
  crease whose round alone the engine does not build, or a ball that does
  not fit.

### Amendment: convex bands crossing apart (#902)

Amendment "rounds standing apart" rounds each group of a request alone
and applies the tools where every tool stands clear of every other
group's. Two convex edges that share no vertex can still cut into each
other: the shaved cube's top edges along two sides, with the rim arc
between them left sharp, each run out across the drum at both ends, and
near the shaved corner the two bands' cuts overlap.

- **Rule.** Two groups' cuts may touch or overlap; the cuts take their
  union, where the request passes the overlap guards every request of
  two edges or more is held to (no two bands overlap across a face they
  share, as section 11's rounds that no ball fits). A request failing
  them leaves this route and is refused there by name: two edges of a
  face narrower than their two setbacks still are. A fill must still
  stand clear of every other group's tool, cut or fill.
- **Why it is the rounding asked.** Where two convex rounds meet across
  material both take off, each band removes what no ball within its two
  faces reaches, and a point that one band removes is reached by no ball
  of the solid there. This is amendment "M5e"'s convex-turn rule (each
  crease rounded as it is alone, the cuts taking their union), applied to
  groups whose cuts meet away from any shared vertex. A fill meeting
  another group's tool would change material that tool's round was
  proved on, so that case still declines.
- **Oracle.** The shaved cube's two top edges in one call (`blends.rs`)
  take twice one band alone, in closed form, less the square where the
  two overlap within the drum, integrated column by column.
- **Not this route:** a fill touching another group's tool, or two bands
  overlapping across a face they share.

### Amendment: a far edge leaving the seam (#902)

Amendment "M5d"'s run caps its fill on the arcs' planes past the seam's
ends, stepping out until an arc clears the end face's plane, and cuts the
fill back to that plane. Where the far edge the ball rests on leaves the
touched face's plane past the seam's end, faster than the ball can follow
(beyond some station no ball a radius over the touched face reaches the
edge's line), the balls run out before any arc clears the end face's
plane: the stress case `blend/boxes/48`, a short concave crease in a 20
degree wedge between two oblique boxes, where the first box's bottom
strip is narrower than the setback and its far edge runs off at 23
degrees to the crease.

- **Rule.** No new kind of end. At an end where the ball runs out before
  its arc clears the end face's plane, the run ends where its arc's plane
  crosses the seam's end, as a run rolling round a vertex does (amendment
  "a round rolling round a vertex"). The other end is capped and cut back
  as before. The current path ends the same band on the same plane at
  that end.
- **What is left.** Between that arc's plane and the end face's plane the
  wedge stays sharp, as the current path leaves it.
- **Proof** as M5d's, over the stations the fill spans.
- **Oracle.** `blend/boxes/48`'s two edges in one call (`blends.rs`): the
  fill is the ball's sections square to its path (bounded by the crease,
  the strip, the arc and the touched face, clipped to the end faces'
  half-spaces) moved along the path from where they leave the first end
  face's plane to the arc's plane through the seam's other end, by
  Simpson's rule; the other edge is a plain round between square faces.
- **Not this route:** a ball that runs out within the seam.

### Amendment: a bevel stops at a concave floor (#1145)

A downstream report: "a chamfer wider than the face or wall beside it
builds instead of being refused". Two shapes of it:

- **A bevel past a convex far side.** A 12 mm chamfer on the top edge of
  a block 10 high runs past the front's foot, a convex edge. That is the
  notch of amendment "M5b", deliberate: the bevel carries on and trims
  what it reaches (`1400` mm³ off a 20 × 20 × 10 block, the bevel's
  triangle less the part below the bottom).
- **A bevel past a concave far side.** A 2 mm chamfer on a step's back
  edge, the wall under it 1 high and meeting the block's top at a concave
  edge. M5b built it by its tools, cutting a groove 1 deep into the floor
  beyond the wall.

**Rule.** A convex bevel on a straight edge between planes whose leg on a
face crosses a concave edge of that face's outer ring, between the
edge's ends, is refused by name, naming its spec: its bevel would cut
below the floor or ledge the face ends on. The maintainer decided this in
#1145. It matches the rounds: a round whose ball would come down on the
floor beyond its wall does not seat and is refused (section 13, question
4: what does not fit fails, naming the edges). A notch trims the element
a blend overflows onto; a floor beyond a concave foot is material the
bevel would pass under, a change to a face the request does not name.

- A convex far side still rolls over (M5b).
- A bevel reaching under a feature standing within its face (a hole of
  the face, such as a block on the top) is non-local, as amendment "M5a"
  builds it, and not this.
- A leg that reaches the concave edge exactly builds.
- A rim's seat (a cylinder, a cone or a sphere under a planar cap) is
  read the same way (amendment "a rim's bevel stops at a concave
  floor"), and so is a crease on a marched seat (amendment "a marched
  seat's bevel stops at a concave floor").

**Oracle.** The step: at 1.5 the request of three edges is refused naming
the step's spec alone; at 1 the step's bevel alone takes `20 · 1²/2`.

### Amendment: tangent chains stop at a kink (#1145)

A downstream report: a fillet picked on one edge with tangent
propagation "runs past a 4 degree kink instead of stopping there". Two
questions: which edges a tangent chain takes, and what a round that
stops at a kink does at its end.

**Which edges a chain takes.** The default tangency tolerance, from
public documentation:

| Source | Default |
|---|---|
| Surface modeler A [P48] | The document's angle tolerance, 1 degree by default, decides when two curves or surfaces are tangent. |
| Parametric system B [P49] | The modeling angle tolerance, the largest angle allowed between tangents at matching points: 0.5 degree by default (a user forum gives the value; the vendor's API reference defines the setting). |
| Parametric system C [P50] | Tangency propagation runs "up to the first edge that is not continuous in tangency". No angle given. Its tangency check works down to 0.5 degree. |
| Parametric systems D, E and F [P51] | Tangent propagation or tangent chain is on by default. No angle given. |
| Parametric systems G and H | Not found. |

No source takes a turn of more than 1 degree as tangent. A 4 degree
kink stops tangent propagation in every documented system.

**Rule.**

- `tangent_chain` takes the picked edges and every edge reached through
  vertices where the way one edge leaves is the way the next arrives,
  within an angle. `TANGENT_CHAIN_ANGLE` is 1 degree, the widest
  documented default. Edges meeting back to back (a cusp) are not a
  chain.
- The angle chooses edges only. The engine runs bands on into each other
  with no corner only where the edges are tangent (`setbacks::TANGENT`,
  a millionth of a radian). It closes every other vertex of a chain as a
  corner, as it would if the edges had been picked one by one.

**A round that stops at a kink.** The reported part is a block whose
front turns 4 degrees into the material at x = 20, its first top edge
rounded alone. That is one rounded edge at a vertex of three convex
edges. Under amendment "corners where a round's rail misses" the band
runs on past the vertex while the turned front trims it, until the trim
reaches its contact on the top, `r cot(kink)` past the vertex. The
report's figure, `20 r²(1 − π/4)`, caps the band square at the vertex,
which leaves a cliff the ball does not leave.

The engine built that run-on only where it ended before the part's far
end. Where the far end came first, it treated the band as reaching a
face beyond its ends, and the cut-off route ended its tool square at the
vertex. So a 0.9 degree kink on a 20 mm face was capped and a 4 degree
one was not. Now the cut-off route's tool runs on too: at a vertex of
three convex edges it ends square where the band's last contact crosses
the end face's plane (the farthest setback corner past the vertex), and
the cut takes only what of that the solid holds.

**Oracle.** At `x` past the vertex the band takes what of its spandrel
lies at `x tan(kink)` or more from the front. With `A(s)` that area over
`y ≥ s` for the unit round, the round takes

`20 (1 − π/4) + cot(kink) ∫₀^m A(s) ds`, `m = min(1, (far − 20) tan(kink))`,

and `∫₀^1 A(s) ds = 5/6 − π/4`. For the reported part (4 degrees,
far = 40) that is `4.977542`, against the report's `4.292037`.

- [P48] Vendor help page, units and tolerances, and the vendor's
  tolerance FAQ.
- [P49] Vendor API reference, part modeling angle tolerance; the default
  from a user forum thread on modeling preferences.
- [P50] Vendor user guide, edge fillet propagation modes; vendor support
  record on the tangency check's lower limit.
- [P51] Vendor help pages on tangent propagation and tangent chain
  selection.

### Amendment: tangent chains through fading creases (#1241)

A downstream request: picking one arc of the seam where two equal drums
cross at right angles should be able to take the whole seam. The seam is
two ellipses whose four arcs meet at the two points where the drums
touch. There the arcs of different ellipses meet square, so the rule
above takes one ellipse and stops. Each arc's crease fades there: its two
faces turn tangent to each other.

**What documentation says.** The surveyed help pages [P53] define the
tangent chain by the edges alone: the picked edge and the edges that
continue tangent from it, extending to faces tangent to the picked one.
None defines a rule for a vertex where the creases fade but the edges
meet at an angle, and none takes edges meeting back to back (a cusp).
The rule is ours.

**Rule.**

- `tangent_chain` is unchanged: it runs on only where edges are tangent.
- `tangent_chain_with` takes `ChainRules { angle, through_fading,
  through_cusps }`. With `through_fading` the walk also runs on through a
  vertex where both edges' creases fade: at the vertex each edge's two
  faces have outward normals within `angle` of each other, whatever the
  angle between the edges. An edge whose faces agree at every interior
  sample (a seam, a smooth edge), or that has other than two faces, has
  no crease and never fades.
- With `through_cusps` the walk also runs on where two edges leave the
  vertex the same way, within `angle`.
- As above, the rules choose edges only. The engine closes every vertex
  that is not tangent as a corner.

**Oracle.** The drums of radius 5 about the x and y axes: the seam is
every edge on both `y² + z² = 25` and `x² + z² = 25`. One arc in the
plane `y = x` takes that ellipse by default and the whole seam with
`through_fading`. At `(0, 0, ±5)` the drums' normals `(0, y, z)/5` and
`(x, 0, z)/5` agree and the two ellipses' arcs meet at π/2. A box edge
takes no other edge under every rule. A prism whose profile has a cusp
takes the cusp's second edge only with `through_cusps`.

- [P53] Vendor help pages on the tangent chain, tangent propagation and
  rule-based chain selection (systems C to F of amendment "tangent
  chains stop at a kink").

### Amendment: tangent chains meet at the shared vertex (#1431)

A downstream report: on imported parts, an arc and the line after it
share a vertex and leave it in the same direction, but the chain from
either is that edge alone. The walk took two ends as meeting only when
they stood at one vertex and their curves' end points lay within the
vertex's tolerance of each other. Exporters often leave an edge's curve
further from its vertex than the vertex's tolerance claims (1.1e-6 mm
against 6.8e-7 mm on the reported part).

**Rule.** The vertex is the topology. Each end of an edge belongs to the
nearer of its two vertices, and two ends at one vertex meet however far
apart their curves' end points stand. Ends at two different vertices
never meet, however close: joining those is a weld, not a walk.

**Oracle.** A line and an arc tangent to it by construction share a
vertex of tolerance 1e-7; the arc's curve starts 1e-6 past the vertex.
The chain from either edge is both. With the arc turned 5 degrees at the
vertex, the chain from the line is the line alone.

### Amendment: rolling corners on curved faces (#1145)

Amendment "rolling corners" refused every vertex where rounds meet that
touches a curved face or joins other than three edges. `Setback` builds
many of those: pocket floors and rims whose outlines have arcs, tangent
chains of lines and arcs, a pyramid's apex of four rounds, a round on an
edge already rounded (rounds meeting on its cylinder or torus), a kidney
pocket's floor of arcs alone.

**What the default builds there.** At each of those vertices the rounds
are all of one sense, and the default's corner is already the rolling
ball's (section 13, question 2):

- rounds meeting tangentially: the band runs on, with no corner;
- three rounds of one sense where one ball touches every face, on planes
  or a curved face: the ball's sphere (the corner tool of the curved
  route);
- an apex of four rounds or more: the envelope of the ball, its sphere
  where one ball touches every face, spheres and cylinders where none
  does;
- two rounds of one sense beside an edge left sharp: the bands cross.

None is a patch. The patch, and the setback, come only where convex and
concave rounds meet.

**Rule.**

- Where the rounds at every vertex of the request are of one sense, a
  rolling corner is the default's corner, built by `fillet_edges`.
- Where a vertex mixes convex and concave rounds, amendment "rolling
  corners" stands: between planes at a vertex of three edges, the torus
  round the lone band's end; elsewhere refused by name, naming the
  vertex.
- Mixed rounds on a curved face are refused by `Setback` as well ("a
  convex and a concave round meeting at one vertex close as one corner
  only where every face of the vertex is planar"), so every request
  `Setback` builds, `Rolling` builds too. `Rolling` now closes some of
  them (amendment "mixed rolling corners on curved faces").
- The order of the edges changes nothing, as for the default.

Making `Rolling` the default corner is a separate decision and is not
taken here.

**Oracle** (`tests/fillet/rolling_curved.rs`), each with `Rolling` in three
orders, sound and with no patch face:

- the obround pocket's floor and rim, the kidney pocket's floor, the
  square pocket's floor, a rounded rectangle's top loop and a rounded
  block's top loop: the section swept round the loop by Pappus, within
  1e-6;
- a pyramid's apex of four rounds, a notched corner of three convex
  rounds on a concave cylinder, uprights rounded into an earlier rounded
  top: as `Setback`;
- a D-shaped boss's foot with its uprights (mixed, on its cylinder):
  refused by name by both at the time; `Rolling` now builds it (amendment
  "mixed rolling corners on curved faces").

### Amendment: chamfers the engine refused on 0.19.0 (#1161)

A downstream report: chamfers that built before M6 were refused with
"the blend engine builds no chamfer of this kind here". Three causes.

**`Point` where no three bevels meet.** `ChamferCorner::Point` and the
default facet differ only at a vertex where three or more bevels meet
(section 13, question 1). The `Point` call took the mitre's own route for
every request, and that route lacked the default's routes for rims and
for solids holding seams. So a cone's or a boss's foot rim on a plate,
or an edge of a block holding seams, was refused with `Point` and built
by default.

- A `Point` request with no vertex of three bevels takes the default's
  route and builds exactly what the default builds.
- Where three or more do meet, the mitre now reads a solid holding seams
  with the seams dissolved, as the facet does.

**Faces a boolean imprinted inside a flat.** Where a fuse joins two parts
whose sides are coplanar (a bar fused between flanges, faces flush in
front), it can leave a piece of one face whose every side is a seam.
Dissolving the seams of a solid bounded by planes now matches such a
piece to the face that holds its neighbour across a seam, as the curved
reading already did. Before, the whole solid was read as one the engine
cannot chamfer. A concave edge where the bar meets a flange was then
refused, though the same part built as one prism chamfers.

**Concave bevels round a tangent loop.** In mainstream CAD, a chamfer
picked on a pocket's floor edge with tangent propagation takes the whole
loop of lines and arcs and builds one continuous bevel, as a fillet on
the same loop does. The engine's curved rings build convex bevels only,
and the one-boolean route for creases joined only pieces of one curve
between the same two faces.

- **Joints.** Asked edges meeting at a vertex are a joint when their
  curves leave it back to back within `setbacks::TANGENT`, they share one
  face (the floor), and their other faces stand tangent there. Every other
  edge at the vertex must be a seam or the smooth edge between those two
  faces.
- **Tools.** Each bevel's tool is its section swept along its edge (a
  prism along a line, the triangle turned about a wall's axis along an
  arc). It is capped on the plane square to the chain at each joint, cut
  where the edge is convex and fused where it is concave. Both sides of a
  joint share the plane and the section, so the tools meet face to face.
- **Unchanged.** A kink is no joint: amendment "tangent chains stop at a
  kink" stands, and such a request is handled as before. Amendment "a
  bevel stops at a concave floor" concerns convex bevels and is not
  touched.

**Oracle** (`tests/fillet/chamfer_point_and_pockets.rs`), sound, within 1e-6:

- the obround and kidney pocket floors at 1: the pocket plus `d²/2` along
  the lines and, by Pappus, round each arc, its centroid `d/3` from each
  face;
- the slanted bar's four concave edges at 1: `base + 20 cos(a)`, with
  `a = atan(13/36)`;
- the cone and boss rims, and edges of a block holding seams: `Point`
  equal to the default to the bit, both to Pappus or the prism's section;
- a corner of three bevels on the seamed block: `Point` the mitre, and the
  default `d³/12` less.

### Amendment: a cusp's S on one side while the top runs on (#900)

Amendments "rounds either side of a cusp" and "a cusp's S, one side or two"
refused one case by name: a plate's top edge and the boss's foot arc asked
on one side of the tangent point T, the top running on past T with its
edges there left sharp. They held that the S had nothing to close against
on T's other side. It does not need anything there. The one-sided S of an
arm running into a hub closes down to T on its own feet, and nothing past T
enters its hole.

- **Rule.** The lobe and its two feet close on one patch with its pole at
  T, as the one-sided S does where the top ends at T. The top's edges past
  T, with the side and with the wall, stay sharp and run on to T, where the
  S's feet meet them. The rim's arc past T is not asked and stays sharp.
  The asked arc's band ends at its far end in the meridian plane there,
  capped where it runs on into the rest of the circle.
- **The arc as asked.** A closed rim asked in part is rounded the whole
  turn where that builds (the curved routes' `whole_rims`). Here the whole
  turn is a different request: the foot's band past T would run beyond the
  plate's side next to the S. Where the whole turn does not build and the
  request as asked makes a cusp corner, the trimmed assembly takes the arc
  as asked.
- **A cap at a concave band's end.** Where a rim's arc runs on into the
  rest of its circle left sharp, the only faces at the vertex are the cap
  and the wall, both square to the cap, so their outward normals do not
  say which way the cap faces. The cap faces into the band where the edge
  is convex and out of it where the edge is concave. The cord between the
  band's contacts tells which: it lies behind the faces' outward normals
  at a convex edge and in front of them at a concave one.
- **Held** as the one-sided S is: the bands' fit target, G1 within 2e-4.
  On printCAD's plate it is G1 within 6.6e-5 at every radius from 0.25 to
  1.5, and its volume is within the patch's own distance of the S oracle
  (0.029 at r 1).
- **Still refused by name** (`engine::cusp_sides`): the same request
  wherever the trimmed assembly declines it.

### Amendment: what #877 left of asymmetric rounds (#907)

#907 listed five asymmetric-round cases still refused by name. The rules
below come from surveys this record already holds; none is new
behaviour.

- **Concave and mixed corners.** Amendment "engine-owned mixed asymmetric
  requests" holds that a vertex whose edges are all blended is blended. The
  engine's planar request already closes these corners on one patch,
  tangent to each round's band: a pocket's inside corner, and the mixed
  corner where a concave upright meets two convex top edges. They now have
  tests of their own.
- **Two of three blended, the third left sharp.** The same amendment's
  survey: two blended edges of one convexity meet by intersection, and the
  vertex is not rounded. That amendment refused this for an asymmetric
  band. It is now built:
  - each band's tool comes from its original seat and runs to its end
    faces, the circular round's ends;
  - the tools are applied together, so the solid loses (or gains) their
    union and the two band surfaces meet along their intersection.
  - Still refused by name: bands of opposite convexity, and a curved edge
    or a bevel at such a vertex.
- **Varying distances.** Amendment "varying rounds on curved seats" lays a
  law by arc length from the edge's start, held level past an open edge's
  ends and closed round a closed one. Amendment "engine-owned variable-law
  and conic tools" holds that every cross-section type takes variable
  values. So:
  - Round a rim and along any crease the march seats, the asymmetric band
    is marched under its two laws, each leg walked its station's distance.
  - On a straight convex edge an end not square to the edge takes the
    constant band's ends (M5f), the laws held level past it: run on to an
    end face leaning back, trimmed by one overhanging.
  - A concave edge stays capped square, and an end not square to it is
    refused.
  - No request takes a law over a chain of asymmetric rounds, so a chain
    stays out of reach.
- **Along a drum's ruling.** The section follows amendment "round
  distances on curved seats": each leg runs its distance along its face's
  section square to the crease (round the drum's arc), and the conic is
  tangent to both sections at the contacts. Along a ruling, with a flat or
  a second drum of a parallel axis, that section is the same at every
  station. The band is therefore the shoulder conic extruded along the
  edge, exact, capped square at end faces square to the edge. A ruling
  ending at a face not square to it is left to the march.
- **The largest pair on other seats.** On a seat that is neither a
  straight edge between planes nor a rim, each leg is walked as the band
  walks it, at stations over the edge. The scale is stepped up until a
  contact first leaves its face, then bisected, and the answer stands back
  by the reach the faces are read within. Building the band is the only
  check on such a seat, so the answer is the elliptical round built on a
  copy of the model; a refusal there is `NotDone`.

**Oracles** (`tests/fillet/asymmetric.rs`):

- the ruling, convex and concave: the drum less (or plus) the drum's
  height times the shoulder conic's corner, less (or plus) the sliver
  between the tangents and the arc, `r² (tan β − β) / 2`; to 1e-8;
- two of three: the box less each band's corner along its edge, plus once
  what both take. That is the column of the conic's depth times the
  round's width, integrated over the left face, or the shallower depth
  over the top. Sampled independently, to 1e-7 and 1e-5;
- the pocket's two fills: the same, with the shallower fill;
- the concave and mixed corners: the bands' own sections past the corner's
  cube, the remainder within the cube, and the patch tangent within
  2e-4;
- varying laws: the integral of the conic corner over the edge, plus a
  quarter of the end section's first moment where the end leans back by a
  quarter, or the part of each section under the overhang, to 1e-6. Round
  a rim, Pappus station by station; along the spline crease, the corner
  less the crease's curvature times its first moment. Both within 1e-4
  of what the band takes, the march's fit;
- the largest pair: 10 along the half drum's ruling (the flat is 10
  wide) and 2/0.7 on the slab's spline crease (the wall is 2 deep), each
  to 1e-4. The answer builds valid, and 1.01 times it is refused.

### Amendment: the rest of asymmetric rounds (#907)

The amendment before this left four asymmetric-round cases refused by
name. The public user documentation of mainstream CAD was surveyed on
2026-11-20 for the two of them this record had no rule for:

| Question | What mainstream CAD documents |
|---|---|
| A varying size along a chain of tangent edges | Tangent propagation carries a variable fillet across the tangent edges; sizes are set at vertices and control points along the edges, and the value at a shared vertex is one value for both edges. Asymmetric (two-distance) fillets take variable sizes too, with control points at vertices where filleted edges meet. |
| A concave fillet whose edge ends at a face not square to it | Not documented. Forum answers describe the fillet stopping on that face, and split faces or lofts as workarounds where it does not. No source asks for a square cap past the face. |

Rules:

- **A chain of varying distances.** `fillet_edges_distances_variable`
  takes a tangent chain, as `fillet_edges_variable` takes one for a
  radius. Both laws are laid by arc length along the walk from the first
  edge's start, closed round a closed chain, so a junction reads one
  value for both edges. The named face lies beside every edge.
  - Each straight edge between planes takes its exact band under its
    stretch of the laws. Any other edge takes the marched band, which now
    stops flush in its end section where a chain mate continues the
    crease. The bands are joined across each junction into one tool.
  - Measured limit: where both laws vary at a junction between a straight
    edge and an arc, the two bands share the end section, and their
    tangent planes across it differ by what the sections square to the
    crease give. A section's points run along the crease at a pace that
    jumps at the junction by how far each stands in from the crease over
    the arc's radius, while the laws move them across it alike on both
    sides, so the planes part by about the laws' slope times that jump.
    No band with these sections is G1 there, and a rolling ball of
    varying radius is not either: its contact circle leans with the
    centre's pace, which jumps too.
    - On the rounded corner's chain (laws 0.6 to 1.2 on the top and 0.4
      to 1.0 on the walls over about 30.7, corner radius 3) the sections
      part by 1.2e-3 and 1.4e-3 rad at the two junctions with the
      elliptical section, and 3.8e-4 and 4.3e-4 with the conic of rho
      0.65. The built bands meet within 2.4e-5 of that, elliptically and
      conically, since the marched conic band holds its fit in angle
      (amendment "marched conic bands hold their fit in angle"). Under
      one radius law of 0.6 to 1.2 the circular round meets as its
      sections do, 1.42e-3 and 1.60e-3, to 1e-6.
    - The few hundredths of a radian first reported here (0.07, and 0.016
      for the circular law) were the sewing's, not the bands': the
      marched band's end edge was carried onto the straight band's end
      curve with its own pace, the two curves meeting at their middles
      only, so the normals compared at one parameter stood at two places
      of the section. Sewing now refits a carried pcurve at the survivor's
      pace unless the quarters agree too (#1237).
- **A concave edge ending at a face not square to it.** The fill ends in
  the plane of each face at its end. Where one is not square to the
  crease, the fill runs on with its laws held level and is trimmed by
  each such plane, kept on the side of the material that face bounds. A
  fill capped square stood past a face leaning in (the constant fill
  failed there with folded faces) and left a notch beside one leaning
  out. The constant fill and the varying one now end alike, so level laws
  are still the constant round to the bit. An end meeting a face that is
  not a plane stays refused by name.
- **Two bands at a vertex whose third edge is left sharp.**
  - One cuts and the other fills: question 6's rule. The bands end
    through their faces' setback corners, and the signed patch closes
    the corner. That patch reads only the strips' end sections and the
    setback corners, so it now takes conic sections as it takes circular
    ones. A request with a bevel, a concave sharp edge, or setback corners
    that do not stand either side of the vertex stays refused by name.
  - A bevel and a round of one sense: they meet by intersection, as two
    rounds do. This is what question 3's "bevels first" gives here: the
    round's edge, shortened by the bevel, runs on to the bevel's plane,
    which leans back from it. The bevel's tool is its prism between its
    ends, so each of its ends must meet only faces square to it or
    running along it, or it is refused by name.
  - A curved edge at such a vertex stays refused by name.
- **The largest pair on curved seats.** The seat reading also stops where
  a station's faces, read in its section plane, leave their contacts
  along tangents that no longer meet in front of the crease: the shoulder
  the conic stands on. On a convex ruling that is a leg a quarter round
  its drum (the shoulder at infinity). On a concave one it is the drum's
  tangent crossing the other face's line past that face's contact.
  - The concave bound is where the build itself refuses, so the confirm
    step brackets it at once.
  - On a convex ruling the section gives out before the shoulder does.
    As the drum's leg turns far past the flat's, the conic standing on
    the shoulder bulges toward the drum, and from some scale it crosses
    the drum between the contacts: no band of that section is tangent to
    the drum there without leaving it. With legs 0.1 and 1 on the half
    drum that is at 1.69143, well short of the quarter turn (5π/2 =
    7.854). The ruled section is refused by name there ("crosses the
    drum"), read exactly: the arc against the drum's circle is a quartic
    in the arc's parameter, the contact's double root divided out, and
    the rest a quadratic whose sign over the arc is read in closed form.
    The seat reading on a ruled seat applies the same test, so seat and
    build agree: the confirmed answer is 1.69140, refused at 1.69150.
  - Past that scale the build used to go on: the boolean took the band
    bulging out of the drum and returned a solid with material outside
    the original, valid by `check`, up to about 1.9, and refused only
    from there. So the old answer of 1.9085 was already past the
    geometry's limit.
  - Just below it, from about 1.675, the boolean refused bands that clear
    the drum by under 1e-4. The band's tool shared the drum's end planes,
    and in each the band's end conic, hugging the drum's rim circle, was
    read as running along it. Where the solid lies wholly behind an end's
    plane (read on its guaranteed bound) a cut's prism now runs on past
    that end, so the end plane cuts the band in its own exact section.
    A fill does not run on: past the solid it would add material.

**Oracles** (`tests/fillet/asymmetric.rs`):

- the chain round a block's rounded upright: each station's conic corner
  integrated along the straight edges, and round the arc times
  `(R - c) / R`; within 1e-4 of what the band takes, the march's fit.
  Valid, each band tangent to its faces within 1e-3;
- the concave fill on the slab on the leaning block, both leans: constant
  distances `A (L - k c)` to 1e-8; varying laws, the corners' integral plus
  the end's run-on moment, or each section under the overhang, to 1e-6.
  The same solid whichever face is named, and tangent to both faces
  within 1e-7;
- the L-bracket's signed corner with an asymmetric round on either band
  or both: the bracket less the convex corner along 12, plus the fill
  along 20, the remainder within the cube of the widest leg. Every point
  near the corner lies within the bracket or the fill (2e-4), and the
  patch is tangent to the bands but along the sharp edge (2e-4);
- a bevel beside an asymmetric round (box) or fill (pocket): each section
  along its edge, less (or plus) once the shallower depth over the face
  under both; to 1e-5;
- the largest pair on the concave ruling: the root of
  `r (1 / cos(b s / r) - 1) = a s`, to 1e-4 relative. The answer builds
  valid, and 1.01 times it is refused.

### Amendment: asymmetric rounds' last leftovers (#1237)

The amendment before this left asymmetric-round cases refused by name.
No new survey: each rule below follows from rules this record holds.

- **A convex ruling near a quarter turn.** Settled by the section
  crossing the drum (the amendment before this): the geometry gives out at
  1.69143 on the half drum with legs 0.1 and 1, before the boolean does,
  and `largest_fillet_distances` reads that limit. Nothing is left here.
- **A concave edge ending at a cylinder.** The fill ends in the face at
  its end, as it ends in a plane. Where the face is a cylinder spanning
  the fill's end, the fill runs on with its laws held level until it
  clears the cylinder, and is trimmed by it, kept on the material's side
  (inside the cylinder where the face's material lies within it, outside
  where it lies without). The constant fill and the varying one end
  alike.
  - The cylinder spans the end when each point of the fill's end section,
    run along the crease to the cylinder and carried along its axis to
    the vertex's height, lies on the face itself. A D-shaped boss's
    straight foot ends at its drum, which lies beyond the flat: the
    cylinder through the fill is not the face there. A constant fill stops
    square at such an end, as before; a varying one is refused by name.
  - A fill ending at a face that is neither a plane nor a cylinder is
    refused by name (a sphere is built since amendment "a concave fill
    ending at a ball"), constant or varying: a square cap stands past a face
    leaning in and leaves a notch beside one leaning out.
  - The constant fill used to stop square at a cylinder: a notch where the
    drum leans out (8.148 added on the test's slab, 8.176 due), and folded
    faces where it leans in.
- **A round on a rim's arc beside an edge left sharp.** Two bands of one
  sense meet by intersection, each run to its end faces. A round on an
  open arc of a rim, circular or asymmetric, takes its section revolved
  over the arc, capped in the planes through the axis at the arc's ends.
  That cap is the band run to its end face only where each face following
  the rim at the vertex is such a plane, so that is required, or the
  request is refused by name. A circular round there is the asymmetric
  round of equal distances with the elliptical section: the torus.
  - Beside it, a straight edge's band runs to the cylinder at its end, to
    which it is square there; the cylinder curves away from the band, so
    the square cap leaves no material the band should take.
  - Any other curved edge at such a vertex stays refused by name.
- **A bevel and an asymmetric round of opposite sense beside an edge left
  sharp.** Section 13, question 3: bevels first, then rounds on what the
  bevels left. The bevel is cut, and the asymmetric round's edge, now
  ending at the bevel's face, ends there as a straight band ends at any
  plane: a fill trimmed by the plane, a cut ending in it (the band's end
  is the plane's section through it, carried into the material below the
  bevel). Circular rounds beside a bevel already met it so.
- **A convex and a concave band beside a concave sharp edge.** Stays
  refused by name, as it is for circular rounds: the patch at the sharp
  edge's point would be a cone turning outward across the convex edge.
- **Setback corners that do not stand either side of the vertex.** At a
  vertex of three planes with one concave edge and two convex ones, the
  face opposite the concave edge is reflex there and the other two are
  not; a face with an edge of each kind cannot be, or a fourth edge would
  meet the vertex. A band's setback corner on the sharp edge's line falls
  behind the vertex on a reflex face and ahead of it on the other, so the
  convex band's corner and the concave band's always stand either side.
  The test stays in the signed patch as a guard; no request of three
  planes reaches it.

**Oracles** (`tests/fillet/asymmetric.rs`):

- the slab on a block ending in a drum, leaning out (within radius 20)
  and in (a radius 12 cut out): each point of the fill's section times its
  run along x to the drum's line, constant; under the laws, each point's
  depth under its station's laws integrated over the plan. Measured within
  3e-11 constant and 2.3e-9 varying; asserted to 1e-8 and 1e-7. Tangent
  to top and slab within 1e-7, the same solid whichever face is named;
- the D-shaped half drum, the top's arc and straight edge rounded, the
  uprights sharp: both bands hang from the top, so the solid loses the
  deeper of their depths at each point of the half disc, integrated.
  Asymmetric arc with a round or an asymmetric straight band (measured
  within 2.1e-9), and a circular arc with an asymmetric one; asserted to
  1e-7;
- the L-bracket with a bevel and an asymmetric round of opposite sense:
  the bevel's prism, and the round's section integrated against the
  bevel's plane, `(20 - p) A - (p / q) M` for the fill and `(12 - p) A -
  (p / q) M` for the cut, `M` the section's first moment about the floor;
  asserted to 1e-7, the same solid naming the other faces.

### Amendment: a concave fill ending at a ball (#1237)

Amendment "asymmetric rounds' last leftovers" ends a concave edge's fill
in a cylinder at its end and refuses any other curved face. A sphere is
built now, by the same rule: the fill ends in the face at its end, the
face continued where the fill stands past it.

- **The trim.** The fill runs on with its laws held level until it clears
  the sphere, and the whole sphere trims it, kept on the material's side
  (inside where the face's material lies within the sphere, outside where
  it lies without). A sphere has no ruling to carry the face along, so its
  continuation is the sphere itself, as mainstream CAD extends an analytic
  face to trim a blend ending against it.
- **Spanning the end.** The continuation is read from the faces of the
  edge (the hosts) the sphere meets. Each point of the fill's end section,
  run along the crease to the sphere, is pulled to the sphere's nearest
  point in the plane of each host sharing an edge with the face; each of
  those points must lie on the face itself. On a cylinder whose axis is a
  host's normal this is the drum's own test (carried along the axis to the
  vertex's height). A sphere the line misses, a face meeting neither host,
  or a pulled point off the face is refused by name, constant or varying:
  the sphere through the fill is then not the face continued. A ball cut
  by an upright flat and a plate, off its centre, is the case: the flat's
  foot runs into the ball, which lies only beyond the flat, so the fill
  beside it would end in the ball's continuation across the floor.
- **Tangent.** A crease running into the sphere along its surface gives
  no end, and is refused by name as at a cylinder.
- Any other end face (a cone, a torus, a free-form surface) stays refused
  by name.

**Oracles** (`tests/fillet/asymmetric.rs`): the slab on a block ending in a ball,
leaning in (the radius 12 ball about (35, 0, 5) cut out, the fill running
past the edge's end above the top and stopping short below) and out (kept
within the radius 45 ball about (-20, 10, 5)). Over the top's leg `u` and
along x, the height of the fill's section standing on the block's side of
the ball, the ball's chord at `(x, 5 - u)` in closed form, split where the
ball's circle passes the section's foot or top and where the laws kink.
With constant distances each point's run along x is closed too, and the
two references agree within 4e-15. Tripling the reference's resolution moves
it by less than 3e-12. Measured: constant within 1.5e-10, asserted to
1e-9; varying (laws 1 to 2 on the top, 0.5 to 1.5 on the slab) within
2.6e-9, asserted to 1e-8. The block itself matches its closed form within
1e-11. Valid, tangent to top and slab within 1e-7, the same solid to the
bit whichever face is named.

### Amendment: a rim's arc ending off the axis beside an edge left sharp (#1237)

Amendment "asymmetric rounds' last leftovers" ends a round on a rim's
arc, beside an edge left sharp, in the meridians at the arc's ends, and requires each face
following the rim at the vertex to be a plane through the axis. Item 14
of #1237 asks for other curved edges there. The first one with a sound
reference is a plane parallel to the axis but off it. No new rule:
amendment "a rim arc ending obliquely on a flat" ends an arc by running
its band on past the end and trimming it by the end face's plane, kept
on the arc's side. Mainstream CAD documents the same for a round meeting
another band at a sharp edge: each band runs to its end faces and the
two meet by intersection.

- **Built**: a round on the arc, circular or asymmetric, cut away, where
  each following plane is parallel to the axis and a step from the
  vertex toward the axis leaves the material (the plane's outward normal
  does not point along the radial out to the vertex). The plane then
  turns into the arc's own turn: on a drum's top cut by a flat at
  `x = c > 0`, the top's corner at each vertex is acute. Each point of
  the material within the band's reach of the rim lies inside the
  meridians at the arc's ends, since a line's polar angle is monotone
  and moves into the arc from the vertex. So the band over the arc's own
  turn is the run-on band trimmed by the plane, and no run-on is built.
  The straight band beside it stops square at the vertex: the drum
  curves back inside its square end, as it does where the flat holds the
  axis.
- **Refused by name**, each pinned:
  - a plane parallel to the axis that turns away from the arc (the flat
    past the axis): the material by the ends stands past the meridians
    and past the straight band's square end, so both bands would have
    to run on, and a cut band runs on only to planes;
  - a plane leaning from the axis;
  - a fill (a cut drum's foot on a plate): past the flat off the axis
    the arc's run-on would stand against no wall, beside the sharp
    upright, and no reference settles that fill;
  - an elliptic or other curved edge, as before;
  - a bevel beside such an arc: its prism stops square at the drum, as
    before.

**Oracle** (`tests/fillet/rim_arc_sharp_vertex.rs`): the drum of radius 5 and
height 4 cut by the flat `x = 1.5`, the top's arc and straight edge
rounded, the uprights sharp. Both bands hang from the top, so the solid
loses the deeper of their two depths under each point of the top's
circular segment, the straight band's at the distance from the flat and
the arc's at the distance in from the rim, integrated over the segment
split where either contact or their crossing runs. The segment's own
area and first moment are closed forms. Asymmetric arc with a round or
an asymmetric straight band, and a circular arc with an asymmetric one,
each in either order: volume within 2.2e-9 and centre's x within 3.4e-11,
asserted to 1e-8 and 1e-10.

### Amendment: a signed pair beside a bevel (#1237)

Amendment "the rest of asymmetric rounds" closes a convex and
a concave band beside an edge left sharp on one signed patch, but only
in a request of rounds alone: a request with a bevel anywhere stays
refused by name. Item 14 of #1237 asks for that pair beside a bevel. No
new rule: section 13, question 3 makes a request holding both kinds two
features, the bevels first, then the rounds on what the bevels left.

- **Built**: a request with an asymmetric round whose bevels share no
  vertex with any round of the request. The bevels are cut first, as one
  set, and the rounds are then the request of rounds alone on that
  result, each edge and named face traced through the bevels. So the
  signed corner closes as it does with no bevel asked, and the bevel is
  its own prism. A request of circular rounds and bevels already took
  this order.
- **Refused by name**, each pinned:
  - a bevel meeting one of the pair's edges at its far end: the corners
    of that request are read together, and the signed corner is not
    closed among them ("both cut or both fill");
  - a concave edge left sharp, with a bevel apart as with none;
  - the pair at a vertex where a face is curved.
- **Setback corners that do not stand either side of the vertex.**
  Still unreachable at three planes (amendment "asymmetric rounds' last
  leftovers"). The first vertex where they could occur has a curved
  face, and a signed pair there is refused by name before any setback is
  read: the L-bracket's front cut to a cylinder along x, its floor's
  front edge a ruling and its upright's front edge an arc. No reference
  settles that corner, so nothing is built there.

**Oracle** (`tests/fillet/signed_corner_beside_bevel.rs`): the L-bracket's
front corner, an asymmetric round (conic 0.4, legs 2 along the floor and
1 down the front) on the floor's front edge, a round of 1.5 in the
re-entrant edge and the upright's front edge sharp, and a bevel of 1.2
by 0.8 on the upright's top back edge, more than ten from the corner.

- The bevel's prism, `20 p q / 2`, comes off whole: measured 1.8e-12
  against the pair with no bevel, asserted to 1e-10.
- The bracket less the convex conic corner along 12 and the bevel's
  prism, plus the fill along 20, each a closed form: the corner's
  remainder -0.129, within the cube of the widest leg (8).
- Every mesh point within 6 of the corner lies in the bracket or the
  fill: measured 3.6e-8, asserted to 1e-6. None stands inside the convex
  band's conic past the corner: 1.5e-15, asserted to 1e-9.
- The bevel's face has its corners where the legs put them.
- Either order, and naming the other faces, the same solid.

### Amendment: overflow handling

A round often runs into geometry that is not one of its own two faces: an
existing round, a sharp edge, another feature. Amendment "M5c, non-local
rounds keep their surfaces" settled one behaviour for all of it: the round
keeps its own surface and the feature it reaches is trimmed or extended.
§13, question 8 records the other behaviour practice offers there, the ball
resting on what it meets. This amendment makes the choice a request
option, as mainstream CAD does.

**The survey.** The public user documentation of mainstream CAD, read in
general terms:

- Every system with an overflow option offers more than one behaviour and
  resolves them in a fixed order, with every behaviour on by default.
- The first is a **smooth** overflow: where a round reaches a face joined
  tangentially to its own (most often an earlier round), the ball rolls on
  across the tangent edge onto that face, and the new round's surface
  bends to meet it with no step and no crease.
- The second keeps a **sharp edge** the ball meets: the round there is
  swept by a ball touching one of its original faces and resting on the
  edge, which is kept on its curve. Several systems also apply the rule at
  a band's end alone, as a separate switch.
- The last keeps the round's own surface and **trims or extends** the
  faces it reaches (the notch, or "keep surface").
- A system that offers no option builds the last, or refuses.
- A tight concave zone, narrower than the ball (a narrow passage), is a
  separate setting in the same option set where it exists: a choice of how
  general (and how slow) the solver may be.

**Rule.** A fillet request carries `Overflow { blend_into_round,
hold_edge, hold_edge_at_end, trim_through }`, every field on by default.
Where a round reaches geometry other than its own two faces, the
behaviours are tried in that order and the first that builds wins:

1. **Blend into round**: the round reaches an existing round of the body.
   In the transition zone the ball rests on the existing round instead of
   on the face it left, so the new round meets it G1. This is §13
   question 8's smooth overflow, the seat moving across the tangent edge.
2. **Hold edge**: the ball would roll over a sharp edge of the body. The
   edge is kept, and the round there is swept by a ball touching one
   original face and resting on the edge (§13 question 8's edge seat).
   **Hold edge at the end** applies the rule where only a band's end runs
   over such an edge, and matters only with hold edge on.
3. **Trim through**: amendment "M5c"'s rule, today's construction.

A behaviour switched off passes the request to the next. Where every
behaviour that is on fails to build a round that reaches other geometry,
the request is refused by name; trim through stays the construction where
it is on, so the default request builds what it built before.

**What is built in this step.**

- **Blend into round**, for a boss's foot: the closed rim between a
  planar floor and a cylindrical wall standing square on it, whose round's
  contact circle crosses one straight edge of the floor along which a
  convex cylindrical round meets the floor tangentially.
  - Over the floor the round is the torus its ball sweeps.
  - Past the tangent line the ball rests on the wall and on the existing
    round. Its centre runs where their offsets meet: the cylinder about
    the wall's axis and the cylinder about the round's axis. The sections
    are exact at every station, and the piece is fitted through them
    within a confusion.
  - The two pieces meet where the ball touches the tangent line. The
    spine's tangent is level there, so the section lies in the plane
    through the wall's axis on both sides: one quarter circle, G1.
  - The fill between the round, the wall, the floor and the existing round
    is one closed tool, fused into the solid by amendment "M5a"'s boolean.
    It is built only where nothing of the solid but those three faces
    stands within the box the fill can take up, which proves the fill
    touches nothing else. The fuse must add the tool's whole volume, and
    the result must check valid.
  - Any other round reaching a round (two rounds at once, one not tangent
    to the floor, a concave one, a wall not square to the floor, an open
    arc of a foot) is not blended in this step and goes on to the next
    behaviour. The part "Blend into round, more feet" below builds the
    first three of those.
- **Hold edge** and **hold edge at the end** were not built in this
  step; the amendment's "Hold edge" part below builds them.
- **Trim through** is the engine's construction unchanged. With it off,
  a result that changes any face other than the edges' own and those at
  their ends is refused by name. A face counts as unchanged where the
  result holds a face of its area and bounds on its surface. A foot that
  blend into round would take is refused by name when both are off.
- **Narrow passages** were not part of this step. The part "Narrow
  passages" below builds them under the same option set.

**Oracle** (`tests/fillet/overflow.rs`). The case is a block 40 × 30 × 15 whose
long top edge is rounded r 5, with a boss r 6, 15 tall, standing at
`y = 12`. Its foot round, r 3, reaches 2 past the edge round's tangent
line.

- The result is valid and closed, and every edge of the fitted piece
  meets its neighbours within 1e-5 rad of tangent.
- The reference volume is the morphological closing, computed without
  the construction. A point above the floor is in the fill where its
  distance from the centres clear of the solid exceeds the radius. That
  distance comes from projections onto the two offset boundaries and a
  search along the spine. The columns are integrated by Gauss–Legendre
  quadrature, split where the seat changes. The reference reproduces
  Pappus for a boss clear of the edge round to 1e-6. Its own error bound
  is the change from 48 to 96 points per range, 6e-6. The fill the round
  adds matches the reference within that bound plus 1e-6.
- Blend into round off: trim through's refusal, as before. All off: a
  refusal naming blend into round. Trim through off on a rim trimming
  through a pocket's walls: a refusal by name. A local round with every
  behaviour off builds the same closed-form solid as the default.

**Hold edge.** The public documentation surveyed above defines the rule
by the ball: it touches one original face and rests on the kept edge. It
gives the end case as the one where only the ending part of the round
overflows a sharp edge, as a sub-option of hold edge, and says that where
hold edge and trim through could both apply, hold edge is applied. It
describes no geometry past that, so the following is settled here.

- **Where the ball rests.** Along the stretch (the *run*) where the band's
  contact on face `a` would lie past a sharp convex edge of `a`, the ball
  touches the other face `b` and rests on the edge: its centre stays on
  `b`'s offset at the radius from the edge's curve, found from the band's
  centre toward `a`'s plane. The round there is the canal surface those
  balls sweep. Each ball's arc runs from its contact on `b` to its foot on
  the edge; both lie on its characteristic circle, in the plane through
  its centre square to the spine. The edge lies on the canal, so it is
  kept on its curve as the edge between the round and the face past it.
- **The seat change.** Where the contact crosses the edge, the ball
  touches `a`, `b` and the edge at once: the offset of `a` and the pipe
  about the edge are tangent there, the spine's tangent runs along the
  edge, and the section is the band's own. The canal meets the band G1
  on that section.
- **At the end.** A run that reaches one end of the band and not the other
  is *at the end*, and is held only with both hold edge and hold edge at
  the end on. A run inside the band is held with hold edge on. A run over
  the whole band is not held: the round would take face `a` whole, so it
  is larger than its seat allows, and the largest-radius readings stand. With the option it needs off, the request goes on to
  trim through, and with trim through off too it is refused by name,
  naming the option.
- **Past an end face.** The centres run on as they are past the band's
  end, the held edge's curve carried on past its vertex there, and the end
  face's plane cuts the round (amendment "M5f"), as it cuts a band. No
  vertex seat is built: a run that would need the ball to rest on a
  vertex of the held edge (one ending inside the band) is not held.

**What is built for hold edge in this step.**

- A round of one straight edge between two planes meeting convexly at any
  angle, ending flush on an end face square to the edge at each end. The
  held edge is a line or a circle (a whole one or an arc) in the plane of
  `a`, convex, its face falling away from `a`. There is one run, with a
  seat change at one end at least, and the balls' feet over it stay on
  the held edge but within the radius of an end face the run reaches.
- The canal is fitted through its sections by the planes square to the
  edge, each point found exactly on a ball's arc, within a confusion. Its
  ends lie in an end face's plane or on a band's section.
- The region between the edge and the round (the bands, the canal, the
  planes of `a`, `b` and the end faces) is one closed tool cut from the
  solid by amendment "M5a"'s boolean. It is built only where nothing of
  the solid but those faces and the face past the held edge stands within
  the box the tool can take up. The cut must take the tool's whole volume,
  the result must check valid, and its edges on the held edge's curve must
  still hold every ball's foot over the run. Otherwise the request goes
  on to trim through.
- Anything else (a chain of edges, a curved face, a held edge that is
  neither a line nor a circle, a run needing a vertex seat, two runs, an
  oblique end face) is not held in this step and goes on to trim through.
  The part "Hold edge, more seats" below builds vertex seats, several
  runs, chains along one line and oblique end faces.
  The part "Hold edge, curved faces and general held edges" builds a
  cylinder beside the edge and held edges of any curve in `a`'s plane.

**Oracle** (`tests/fillet/hold_edge.rs`). The reference is the definition,
sampled without the construction: the ball's centres in closed form (at
the radius under the top while the contact lies on it, else at the radius
from the held edge's curve), and a point of the corner cut away where it
lies farther than the radius from every centre, on the corner's side of
its nearest one. The cut is integrated by Gauss-Legendre quadrature in
`x` and down the front in `s`, `z = -s^2`, split at the seat changes. It
reproduces the band's closed form to 1e-9. Its bound is the change from
24 to 48 points per range.

- Hold edge: a block 30 × 20 × 15, its front top edge rounded r 4, a
  pocket r 5 sunk 8 into its top about `(15, 7)`. The rim comes within 2
  of the edge, so between `x = 11` and `x = 19` the ball rests on it.
- Hold edge at the end: a block 20 long whose top narrows from 6 to 2
  deep, a cliff 6 high falling from its back edge, the front top edge
  rounded r 4. Past `x = 10` the ball rests on the cliff edge to the end.
- Each result is valid and closed, the held edge is kept on its curve over
  the run, the volume cut away matches the reference within its bound
  plus 1e-6, and the canal meets the band and the front within 1e-5 rad of
  tangent.
- Hold edge off: trim through's notch, the rim cut away. Hold edge at the
  end off: the same at the end, with no change to a run inside the band.
  Either off with trim through off: a refusal naming it. Trim through off
  alone: hold edge builds.

**Chamfers.** A chamfer takes the same option set, limited to the
behaviours that apply to a flat bevel. Mainstream CAD offers the same
choice for chamfers where it offers one for rounds, without the edge seat.

1. **Blend into round**: the bevel reaches an existing round of the body.
   In the transition zone the bevel's surface is adjusted to meet the
   round with no step: its leg on the face it left runs on over the round.
2. **Trim through**: amendment "M5b"'s rule, today's construction. The
   bevel keeps its own surface, and the faces it reaches are trimmed or
   extended to meet it.

**Hold edge** and **hold edge at the end** do not apply: a bevel has no
ball to rest on an edge. They are ignored for chamfers. Both behaviours
are on by default and tried in that order. With both off, a chamfer that
reaches other geometry is refused by name; it never yields a wrong solid.

**What is built for chamfers in this step.**

- **Blend into round**, for the same boss's foot as the round's, every
  edge of the rim asking the same legs (any of the three spellings),
  whose leg on the floor crosses the tangent line of a straight convex
  round meeting the floor tangentially, and stays on that round.
  - Over the floor the bevel is the cone between its legs.
  - Past the tangent line the legs are read as on any curved seat: the leg
    on the round is where the wall's offset (the cylinder `out` from the
    wall) meets the round, straight below the circle it draws on the
    floor, and the leg on the wall stays where the floor's offset meets
    the wall. Each section is the straight ruling between the legs in the
    plane through the wall's axis. The piece is fitted through its exact
    sections within a confusion.
  - The two pieces share the ruling where the leg crosses the tangent
    line. The round leaves the floor tangentially, so the leg's tangent
    is the same on both sides there, and the bevel meets the cone G1.
  - The fill is one closed tool fused into the solid, under the round's
    proofs: nothing else of the solid within its box, the fuse adding its
    whole volume, the result valid.
- **Trim through** is the engine's construction unchanged. Before this
  step the foot's bevel was built by it: the cone runs on, and the floor's
  plane is carried on under it as a ledge over the round.
- With trim through off, a result changing any face other than the edges'
  own and those at their ends is refused by name, as for rounds. A foot
  that blend into round would take is refused by name when both are off.
- `chamfer_edges`, `chamfer_edges_with` and `chamfer_edges_cornered` are
  the default set, so the foot bevel above now blends into the round
  where it used to leave the ledge.

**Oracle** (`tests/fillet/chamfer_overflow.rs`). The block and boss are the
round's, the foot bevelled 3 along the top and 3, then 2, up the wall: its
leg on the top reaches 2 past the tangent line.

- The result is valid and closed. The bevel meets the round along edges
  lying on it, with no ledge, and the two edges where the fitted piece
  meets the cone are tangent within 1e-5 rad.
- The reference volume integrates the bevel's definition without the
  construction: at each angle the straight line from the wall's leg to the
  floor below the leg on the floor, less the floor, by Gauss-Legendre
  quadrature split where the leg leaves the top and where a column crosses
  the tangent line. It reproduces Pappus for a boss clear of the round to
  1e-9. Its bound is the change from 48 to 96 points per range. The fill
  matches it within that bound plus 1e-6.
- Blend into round off: the solid built before this step, face for face
  and of the cone's whole fill. Both off: a refusal naming blend into
  round. A notch with trim through off: a refusal by name, and with it on
  the notch as before.

**Blend into round, more feet.** The public documentation surveyed above
describes the smooth overflow by its result alone: the round runs on over
the tangent face it reaches with no step. It says nothing of a round that
reaches several such faces, of a wall leaning from square, or of a concave
face. The papers define a constant-radius round by the rolling ball, and
its fill as the closing of the solid by that ball [3]; that is the rule
settled here, and it needs no choice beyond the seat.

- **Several rounds.** Where the contact circle crosses more than one
  tangent line, the ball rests on each round over its own arc and on the
  floor between, so the round is a torus piece between each two fitted
  pieces, meeting each G1 at its seat change as in the first case. It is
  built only where the arcs stand apart, so that no ball rests on two
  rounds, or on the corner where they meet, at once: at a corner the top's
  corner stands farther from the axis than the contact circle. Arcs that
  meet or overlap are not blended here; the part "Blend into round, arcs
  that meet" below builds them round a rounded corner.
- **A leaning wall.** The wall is a cone about an axis square to the floor,
  narrowing away from it. The ball touches the cone and the floor or the
  round: its centre runs on the cone's offset (a cone about the same axis)
  where it meets the floor's. Over the floor that is a circle, so the
  round is a torus of that circle; past the tangent line the centre's
  height and radius solve together. The seat change keeps its section in
  the plane through the axis, since the round leaves the floor
  tangentially and the cone's offset depends on height alone, so the
  pieces meet G1 there. A cone leaning more than 45 degrees is not
  blended. A cone widening away from the floor (an undercut) is built by
  the part "Blend into round, harder feet" below.
- **A concave round.** The round curves up from the floor: its axis
  stands above the floor at its radius. The ball climbs it, its centre on
  the cylinder of the round's radius less the ball's about that axis. It
  is built only where the ball's radius is less than the round's and the
  centre stays inside that cylinder short of its edge, so every ball lies
  inside the round's cylinder, clear of the faces beyond it.
- **Proof.** The fill's room is the union of boxes between each two of
  some hundred stations per arc, each box holding both stations' sections,
  their feet and the floor under them, padded by the chord's sag. Nothing
  of the solid but the wall, the floor and the rounds crossed may stand in
  it, and no edge of those faces but the rim and the tangent lines. Every
  other face whose box meets a ball's is measured from each centre: it
  must stand farther than the radius plus the stations' spacing. The fuse
  must add the tool's whole volume and the result must check valid, as
  before.
- **Not blended** (these go on to trim through): an open arc of a foot
  (the part "an open arc of a foot" below builds some), a round not
  tangent to the floor, a curved floor, and a bevel reaching anything but one convex
  round from a cylindrical wall (the part "harder feet" below builds more
  bevels).

**Oracle** (`tests/fillet/blend_into_round.rs`). The reference is the closing,
sampled without the construction, as for the first case, generalised: the
free centres are bounded by the wall's offset (a line in each plane
through the axis) and the floor's offset (the plane at the radius, each
round's offset cylinder past its tangent line). At each angle about the
axis the columns are integrated from where the fill starts on the wall to
where it ends on the floor, both found by bisection, split at the wall's
foot circle on a cone, and the angles are split at every seat change.
Gauss-Legendre throughout; the bound is the change from 32 to 64 points
per range. On a conical boss clear of any round it reproduces Pappus
(the section is the quadrilateral of the foot, the touches and the centre,
less the ball's sector) to 1e-6.

| case | fill built | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| boss r 6 at (12, 12) by a corner of two rounds r 5 | 75.108708877 | 75.108707894 | 9.8e-7 | 1.8e-5 | 9.7e-7 rad |
| cone r 6 to 4 over 15 at (20, 12), edge round r 5 | 55.909500322 | 55.909500788 | 4.7e-7 | 3.0e-6 | 5.6e-7 rad |
| boss r 6 at (20, 21), concave round r 6 meeting the floor 7 off | 92.217220722 | 92.217224303 | 3.6e-6 | 7.3e-6 | 2.1e-6 rad |

Each result is valid and closed, with one fitted piece per round reached.
With blend into round off each foot gets trim through's refusal, as
before, and with every behaviour off a refusal naming blend into round.
An open arc of a foot reaching the edge round gets what trim through
gives.

**Blend into round, an open arc of a foot.** The rim may stop before it
turns once round the axis: a boss cut through its axis, a half boss
standing against a wall. Its ends need no new rule. Amendment "a rim arc
ending obliquely on a flat" settled how a rim arc ends: the ball rolls on
past each end and the plane of the face the arc ends on trims it, the
"keep surface" trim of the public documentation surveyed there. On a
plane through the wall's axis that trim is the section itself: every
ball's section lies in the plane through its centre and the axis, so the
round ends flush in the end face's plane, as §4.3 ends a strip in its
third face. Blend into round keeps that end.

- **Built.** A round's rim of one or more edges on the foot circle,
  joined end to end, whose two end vertices each meet one face besides the
  floor and the wall, a plane holding the wall's axis. The end face may lie
  on the boss's side (a cut boss's flat, the cap carrying it on) or on the
  air's (a wall the boss stands against, the cap touching it). Every
  crossing's arc stands inside the open arc, clear of each end by the
  least angle kept between two crossings' arcs (0.01 rad); a crossing
  wholly off the arc is left out. The
  tool is the closed rim's pieces over the arc, capped at each end by the
  corner between the wall and the floor, less the ball's section, in the
  end face's plane. The proof is the closed rim's over the arc's angles
  alone, the end faces seated, and the edges of the seated faces along the
  caps' two straight sides (up the wall and out along the floor from the
  foot) taken as the caps' bounds.
- **Not blended** (these go on to trim through, as before): an arc ending
  on a plane beside the axis (the part "an open arc ending beside the
  axis" below builds it), or on a curved face or several faces, where
  the trim would cut the round obliquely; an arc whose seat on a round
  reaches one of its ends, where the end plane would cut the fitted piece;
  a bevel's open arc (the part "harder feet" below builds it).

**Oracle** (`tests/fillet/blend_into_round.rs`). The reference is the closing of
the whole boss, as above, integrated over the arc's wedge alone, the end
planes cutting it there. On a boss clear of any round it reproduces
Pappus over half a turn to 1e-6. The parts are the cone's block with a
cylinder r 6 at (20, 12) whose half beyond `y = 12` is gone, its foot
round r 3 reaching 2 past the edge round's tangent line.

| case | fill built | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| boss cut through its axis at `y = 12` | 37.554354418 | 37.554353947 | 4.7e-7 | 9.0e-6 | 9.7e-7 rad |
| half boss against a wall at `y = 12` | 37.554354439 | 37.554353947 | 4.9e-7 | 9.0e-6 | 9.7e-7 rad |

Each result is valid and closed, with one fitted piece. Blend into round
off: trim through's own solid on the cut boss and its refusal by name
against the wall; every behaviour off: a refusal naming blend into round.
A boss cut at `y = 13`, beside its axis, and one cut at `x = 20`, whose
seat on the edge round straddles the arc's end, get what trim through
gives.

**Blend into round, arcs that meet.** The contact circle may reach the
corner where two of the floor's rounds meet, so the arcs over which the
ball rests on each meet or overlap. This needs no new rule: the closing by
the rolling ball, settled in the part "more feet", says where the ball
rests, and the public documentation surveyed above describes the smooth
overflow only by its result, no step and no crease. What the closing gives
depends on how the rounds meet.

- **Round a rounded corner.** Where convex rounds of one radius `a` meet
  one another G1, the top past the floor is the set of points within `a`
  of the floor's region (seen from above) sunk by `a`: straight edges on
  cylinders, arcs on tori about axes square to the floor, corners of the
  region rounded by spheres. A ball touching it stands over the nearest
  point of the region's outline, at the height where its distance from
  the sunk region is `a` plus its radius, and touches the round there
  only. The ball never rests on two rounds at once: it passes from one to
  the next where its centre crosses the plane square to the outline
  through the vertex between them, its contact then on the edge between
  the two rounds' faces. The offsets meet G1 there, so the pieces do.
- **Built.** A closed rim on a cylinder, whose contact circle crosses such
  a stretch of the outline. Each stretch is read off the floor's loop:
  where the circle leaves the floor and comes back, and where the nearest
  piece of the outline changes, by sampling and bisection. The round is a
  fitted piece over each round of the stretch, between the seats, and the
  torus over the floor between stretches. The tool's faces on the rounds
  are bounded by the outline, the ball's contact and the edges between the
  rounds, down from the floor's vertex to the contact. The proof is the
  closed rim's, the stretch's rounds seated, their outline and the edges
  between them taken as the fill's bounds. Each ball's contact at a seat
  between two rounds must lie on the edge between them, measured.
- **Not blended** (these go on to trim through): two rounds meeting in a
  crease (the ball would rest on the crease, an edge seat this part does
  not build), rounds of different radii or concave rounds at the corner,
  an open arc reaching a corner, and a stretch whose seats stand closer
  than 0.01 rad. A cone's foot was in this list; the part "a cone's foot
  round a corner" below builds it.

**Oracle** (`tests/fillet/blend_into_round.rs`). The reference is the closing of
the part "more feet", its top over the corner taken in closed form from
the floor's region (the quadrant inside both tangent lines, its corner
rounded): a point's distance from the top is its distance from the sunk
region less `a`, and its projection onto the floor's offset runs from its
nearest point of that region. The seat changes it splits at come from the
reference's own region. The block's top edges are rounded r 5 round the
corner at the origin; the foot round is r 3.

| case | fill built | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| boss r 5 at (11, 11), torus corner (upright edge r 12) | 59.918253068 | 59.918253429 | 3.6e-7 | 1.8e-6 | 7.4e-7 rad |
| boss r 4 at (9.5, 10), sphere corner (three edges r 5) | 50.455154954 | 50.455154670 | 2.8e-7 | 2.1e-6 | 1.5e-6 rad |

Each result is valid and closed, with three fitted pieces. Blend into
round off: trim through's refusal by name; every behaviour off: a refusal
naming blend into round. The second boss on the block whose two top edges
alone are rounded, meeting in a crease, gets what trim through gives.

**Blend into round, a cone's foot round a corner.** The arcs that meet
round a rounded corner, on a boss whose wall is a cone (narrowing away
from the floor or widening as an undercut, up to 45 degrees) instead of a
cylinder. No new rule: the closing by the rolling ball gives it, as in the
part "arcs that meet". The ball's centre lies on the cone's offset, whose
distance from the axis changes with height, and on the floor's offset,
whose height over a point of the floor's plane depends on that point's
distance from the sunk region. So, at each angle about the axis, the
point under the centre and the centre's height are solved together, as a
fixed point. While the cone's lean times the offset's slope stays under
one the iteration contracts, so it reaches the one solution; where the
solve leaves a residual the foot is not blended.

- **Seats.** The ball still passes from one round to the next where the
  point under its centre crosses the plane square to the outline through
  the vertex between them. On a cylinder that point runs on the contact
  circle; on a cone it moves along the radial as the ball drops over the
  rounds (out on a narrowing cone, in under an undercut). So the seats
  between rounds are found on the solved point, not on the circle. Where
  the ball leaves the floor and comes back it stands at its radius, the
  point under it on the contact circle, so those seats do not change.
- **Built.** A closed rim on a cylinder or a cone, its round reaching such
  a stretch. The tool, its faces and the proof are those of the part
  "arcs that meet". Each centre's solve must close within a thousandth of
  a confusion, and each ball's contact at a seat between two rounds must
  lie on the edge between them, measured.
- **Not blended**, as before: an open arc, a bevel, and the other cases
  listed under "arcs that meet".

**Oracle** (`tests/fillet/blend_into_round.rs`). The closing of the part "arcs
that meet", given the cone's lean; its spine (where the two offsets meet)
is solved by secant steps. Under the undercut its slanted lines are split
where each leaves the floor's region round the corner. Block and foot
round as in that part; cones lean by 2 over their height of 15.

| case | fill built | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| cone r 5 to 3 at (11, 11), torus corner (upright edge r 12) | 43.314581592 | 43.314581460 | 1.3e-7 | 1.1e-6 | 7.4e-7 rad |
| cone r 3.5 to 1.5 at (9, 9.3), sphere corner (three edges r 5) | 31.695105594 | 31.695105345 | 2.5e-7 | 1.2e-6 | 9.6e-7 rad |
| cone r 5 to 7 (undercut) at (11, 11), torus corner | 82.064109603 | 82.064109614 | 1.1e-8 | 1.8e-7 | 7.2e-7 rad |

Each result is valid and closed, with three fitted pieces. Blend into
round off: trim through's refusal by name; every behaviour off: a refusal
naming blend into round.

**Blend into round, harder feet.** Three more feet. The closing by the
rolling ball (the part "more feet") and the bevel's legs read on any
curved seat (the chamfer step above) give each one; the public
documentation surveyed above describes the smooth overflow by its result
alone, so there is no choice to make beyond what the part builds.

- **An undercut wall.** A cone widening away from the floor, by up to 45
  degrees, is built as the narrowing cone is. The ball's centre runs on
  the cone's offset where it meets the floor's; over the floor that is a
  circle and the round a torus, past the tangent line height and radius
  solve together. The offset depends on height alone, so the seat change
  keeps its section in the plane through the axis and the pieces meet G1.
  The fill now stands under the wall as well as beside it; the proof is
  the closed rim's, unchanged.
- **Bevels beyond the first case.** A bevel's foot is now taken on the
  round's terms, except where the round's own reading needs a ball:
  - several rounds whose arcs stand apart, the cone between each two
    fitted pieces;
  - a concave round, its leg on the floor climbing the round short of
    where it turns square. The floor along the radius is convex there, so
    the ruling between the legs stays over it;
  - an open arc whose ends stand on planes through the axis, capped flush
    in each end's plane, which holds the ruling there.
  The leg on the floor crosses each tangent line under the angle that
  says the floor and the round are left wedges too sharp to build; where
  it does so under a hundredth of a radian, a convex or a concave round
  alike, the refusal by that name holds.
- **Not blended** (these go on to trim through, pinned by tests):
  - a round not tangent to the floor, where the ball would rest on the
    crease between them, an edge seat (a top milled down across its edge
    round). The part "Blend into round, a round meeting the floor at a
    crease" below builds the convex crease round a cylinder's closed rim;
  - a curved floor, where the round over the floor is no torus and the
    rounds' tangent lines are no lines (a boss on a drum by its rounded
    end);
  - a bevel up a cone, whose leg on a leaning wall is not read as the
    round's offset is (the part "Blend into round, a bevel up a cone"
    below builds it); a bevel whose arcs meet at a rounded corner, which
    needs the ball's nearest-point reading.

**Oracle** (`tests/fillet/blend_into_round.rs`, `tests/fillet/chamfer_overflow.rs`).

- **Undercut.** The closing of the part "more feet", integrated in each
  plane through the axis along lines parallel to the wall, from the floor
  up to the ball: a vertical column there would pass the ball and meet the
  pocket between it and the wall. The line from the foot runs up the wall
  to its touch, where the ball is tangent to the wall, so the first range
  runs in the square of its root. On a boss clear of any round it
  reproduces Pappus (the quadrilateral of the foot, the touches and the
  centre, less the ball's sector) to 1e-6.
- **Bevels.** The bevel's definition integrated without the construction,
  as in the chamfer step, for any straight rounds of the floor, convex or
  concave, and within an open arc's wedge. On a clear boss it reproduces
  Pappus over the whole turn and over half of it to 1e-9.
- Gauss-Legendre throughout; the bound is the change from 32 to 64 points
  per range. Each result is valid and closed, with one fitted piece per
  round reached.

| case | fill built | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| cone r 6 to 8 over 15 at (20, 12), edge round r 5, foot round r 3 | 107.873066065 | 107.873066080 | 1.5e-8 | 1e-9 | 1.8e-6 rad |
| bevel 3 of a boss r 6 at (12, 12), two rounds r 5 | 193.743217880 | 193.743217900 | 2.0e-8 | 1e-9 | 3.2e-7 rad |
| bevel 3 of a boss r 6 at (20, 21), concave round r 6 | 199.638554683 | 199.638554675 | 7.7e-9 | 1e-9 | 6.3e-7 rad |
| bevel 3 of a half boss r 6 cut at `y = 12`, edge round r 5 | 96.871608919 | 96.871608950 | 3.1e-8 | 1e-9 | 3.2e-7 rad |

With blend into round off each gets trim through's refusal or its own
different solid, and with every behaviour off a refusal naming blend into
round. The milled top and the drum get what trim through gives.

**Blend into round, an open arc ending beside the axis (#1237).** An end
face may be a plane parallel to the wall's axis that does not hold it: a
boss cut off its axis, a boss standing out of a wall by more or less than
half. No new rule: amendment "a rim arc ending obliquely on a flat" ends
a rim arc by rolling the ball on past the end and trimming it with the end
face's plane, kept on the arc's side. Through the axis that trim is the
section itself; beside it the plane cuts the run-on round obliquely.

- **Built**, for a round and for a bevel. Each end face is a plane
  parallel to the axis, leaning from the plane through the axis at the
  vertex by at most 60 degrees (`asin(d / R)`, `d` the axis' distance from
  the plane, `R` the foot circle's radius), with the whole rim on one
  side of it. Past such an end the tool runs on round the axis over the
  wall's own surface until every point of its section (the foot, the
  wall's touch, the ball's arc or the bevel's ruling, and the contact
  circle's point) stands past the plane by a twentieth of the blend's
  reach, at most a quarter turn. It is capped there in the plane through
  the axis, closed as before, and cut by the half-space past the plane.
  Where the arc runs past half a turn the plane already cuts the sections
  near the end inside the arc; where it falls short the sections lean
  back over the arc and the tool runs on over the floor where the boss is
  gone. Every crossing's piece stands short of each such plane by the same
  margin, so the plane never cuts a fitted piece. The proof is the open
  arc's over the run-on angles too; edges of the seated faces lying in a
  trimming plane bound the fill there and are not counted against its
  room, and the fuse adding the trimmed tool's whole volume proves the
  fill takes up nothing of the solid. The 60 degrees matches the end faces
  hold edge takes.
- **Not blended** (these go on to trim through): an end plane leaning
  more than 60 degrees, where it meets the wall in a sliver; a plane
  that would cut a crossing's piece; an end face that is not a plane
  parallel to the axis; an arc whose seat on a round reaches an end, as
  before.

**Oracle** (`tests/fillet/blend_into_round.rs`, `tests/fillet/chamfer_overflow.rs`). The
fill is the closing of the whole boss (for a bevel, the `Feet` reference
of the part "harder feet") kept on the arc's side of the end plane: over
the whole turn, each column clipped where the plane crosses its radial,
each angular range split where the clip crosses the foot circle or the
contact circle. On a boss clear of any round each reference reproduces
the section revolved through the angle each circle of radius `rho` keeps,
`pi + 2 asin(d / rho)`, integrated in one variable: to 1e-6 for the
round's closing and 1e-9 for the bevel, with `d` = 1 and -1. The parts
are those of the part "an open arc of a foot", with the plane at `y = c`.

| case | fill built | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| round r 3, boss cut at `y = 13` | 41.432100023 | 41.432099532 | 4.9e-7 | 9.0e-6 | 9.7e-7 rad |
| round r 3, boss cut at `y = 11` | 33.676608854 | 33.676608362 | 4.9e-7 | 8.9e-6 | 9.7e-7 rad |
| round r 3, boss out of a wall at `y = 13` | 41.432100023 | 41.432099532 | 4.9e-7 | 9.0e-6 | 9.7e-7 rad |
| bevel 3, boss cut at `y = 13` | 105.903433401 | 105.903433414 | 1.3e-8 | 1e-9 | 3.2e-7 rad |
| bevel 3, boss cut at `y = 11` | 87.839784478 | 87.839784487 | 8.7e-9 | 1e-9 | 3.2e-7 rad |

The built fills at `y = 13` and `y = 11` add up to twice the half boss's
of the part "an open arc of a foot", 75.108708, as they must: the strips
between `y = 11` and 12 and between 12 and 13 are mirror images, the edge
round lying far in front of both. Each result is valid and closed, with
one fitted piece; blend into round off gives trim through's own solid or
its refusal by name, and every behaviour off a refusal naming blend into
round. A boss cut at `y = 17.5`, whose end plane leans 66 degrees, gets
what trim through gives.

**Blend into round, a round meeting the floor at a crease (#1237).** A
convex round of the floor may meet it at an angle instead of tangentially:
a top milled down across its edge round leaves the round turning down
from the floor by its lean `phi` along a line, a convex crease. No new
rule: the closing by the rolling ball gives it. The floor and the round
make a convex body near the line, so the ball's centre stands at its
radius from the nearest point of that body, which past the line is first
the line itself and then the round.

- **Seats.** Measured by how far past the line the centre stands, `s`:
  - up to nought, the floor, the centre at height `r`;
  - up to `r sin(phi)`, the line, the centre on the pipe of radius `r`
    about it, at height `sqrt(r^2 - s^2)`;
  - past that, the round, the centre on its offset.
  The three heights meet with one slope, so the centre's path is smooth
  and each pair of pieces shares the ball's arc where the seat changes:
  they meet G1. While the ball rests on the line it meets the round
  there under the angle `phi - asin(s / r)`, so the result keeps an edge
  along the line that closes up to tangency where the ball leaves it.
  This is what the closing does at any convex edge: it does not round it.
- **Built.** A round of a cylinder's foot, round a closed rim, reaching
  convex rounds at creases (and tangent rounds as before) over arcs
  apart. Over each creased arc the blend is one fitted piece where the
  ball rests on the line throughout, or three (over the line, over the
  round, over the line) where it reaches the round, with the round's face
  under the middle one in the tool. Where the ball leaves the line within
  a hundredth of a radian of its seats or of where it comes back, the
  middle piece would be a sliver and the foot is not blended. The tool is
  closed and proved as before.
- **Not blended** (these go on to trim through, pinned by tests): a round
  rising from the floor at a concave crease, where the ball would rest on
  the floor and the round at once; a crease reached by a cone's foot, by
  an open arc, or by a bevel; a creased corner, as before.

**Oracle** (`tests/fillet/blend_into_round.rs`). The closing of the part "more
feet", its floor's offset taken over the convex body: the plane, the pipe
about the line inside the cone between the floor's normal and the
round's, and the round's offset past it, each projection kept only where
it lands on its own seat. The angles are split where the ball reaches the
line and where it leaves it; each radial is split where it crosses the
line, where the ground turns down. A self-check holds the offset's
closed form over the line and the single slope `-tan(phi)` where the
seat changes. Block 40 by 30 by 15, its top edge along `y = 0` rounded
at 5, then milled down; foot round r 3. The bound is the change from 32
to 64 points per range.

| case | fill built | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| milled by 1 (crease at 36.9 degrees), boss r 6 at (20, 9): line, round, line | 73.876056917 | 73.876056916 | 1.4e-9 | 5.5e-8 | 7.0e-7 rad |
| milled by 2 (crease at 53.1 degrees), boss r 6 at (20, 8.5): line throughout | 77.091852428 | 77.091852426 | 1.9e-9 | 1e-9 | 2.2e-6 rad |

Along the line each piece meets the round under the closing's angle
`phi - asin(s / r)`, within 5.3e-7 rad. Each result is valid and closed;
blend into round off gives trim through's refusal by name, and every
behaviour off a refusal naming blend into round.

**Blend into round, a bevel up a cone (#1237).** A boss's wall may be a
cone, narrowing away from the floor or widening as an undercut, up to 45
degrees, as for a round. A bevel's legs are measured along its faces
from the edge, as the plain chamfer measures them, so the leg on the wall
runs `rise` up the cone's slant: it stands `rise / sqrt(1 + k^2)` over
the floor, `k` the cone's change of radius per unit of height, at the
radius the cone has there. The leg on the floor is the first case's: the
circle `out` from the foot on the floor, carried straight down onto each
round past its tangent line. It depends on the floor alone, so the
wall's lean does not move it.

- **Sections.** Each section is the straight ruling between the two legs
  in the plane through the axis, as on a cylinder. Over the floor the
  bevel is the cone between the two leg circles, which is the plain
  chamfer's cone, so away from the rounds the result is the plain
  chamfer. Past each tangent line the pieces share the ruling where the
  leg crosses the line and meet G1 there, since the round leaves the
  floor tangentially.
- **Built.** On a closed rim or an open arc whose ends stand on planes
  through the axis, reaching convex or concave rounds over arcs apart,
  the cone of either sense of lean.
- **The ruling must lean in.** From its leg on the floor to its leg on
  the wall the ruling leans in toward the axis by at least a hundredth of
  a radian. Under an undercut whose leg on the wall stands out about as
  far as the leg on the floor, the bevel would stand square on the floor
  or overhang its own leg there; such a foot is not blended. It goes on to
  trim through, pinned by a test.
- **Not blended**, as before (these go on to trim through, pinned by
  tests): a bevel whose arcs meet round a rounded corner, which needs the
  ball's nearest-point reading; a crease reached by a bevel.

**Oracle** (`tests/fillet/chamfer_overflow.rs`). The bevel's definition of the
part "harder feet", given the wall's lean: in each plane through the
axis, a column at radius `rho` runs from the floor, or from the wall
where it narrows over the floor, up to the ruling, or up to the wall
where it overhangs. The radii are also split at the foot and at the leg
on the wall. On a boss clear of any round the section is the triangle of
the foot and the two legs, and the reference reproduces Pappus over the
whole turn and over half of it to 1e-9, for leans of `+-2/15` and
`+-1/2`. Block 40 by 30 by 15, its top edge along `y = 0` rounded at 5;
bevel 3 on both legs; cones r 6 at the floor, 15 tall. The bound is the
change from 32 to 64 points per range.

| case | fill built | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| cone r 6 to 4 at (20, 12), edge round r 5 | 189.988363822 | 189.988363832 | 1.1e-8 | 1e-9 | 2.9e-7 rad |
| cone r 6 to 8 (undercut) at (20, 12), edge round r 5 | 198.218354841 | 198.218354851 | 9.4e-9 | 1e-9 | 3.4e-7 rad |
| half cone r 6 to 4 cut at `y = 12`, edge round r 5 | 93.748314265 | 93.748314275 | 1.1e-8 | 1e-9 | 2.9e-7 rad |
| cone r 6 to 4 at (20, 21), concave round r 6 | 194.530888558 | 194.530888549 | 8.8e-9 | 1e-9 | 6.3e-7 rad |

Each result is valid and closed, with one fitted piece; blend into round
off gives trim through's refusal or its own different solid, and every
behaviour off a refusal naming blend into round.

**Narrow passages.** A concave zone is a narrow passage where it is
tighter than the radius, so that the ball cannot roll through touching its
seats on both sides: two walls of one floor closer than twice the radius,
or a corner face whose curvature is tighter than the radius. The public
documentation surveyed above says, in general terms:

- The setting is a choice of how general the solver may be. The cheapest
  assumes the tight zone is made only by constant-radius rounds and
  refuses anything else; the next assumes the zone runs through one whole
  face of a wall; the most general lets the zone cover part of a wall
  face, the round being split to suit. Turning the general ones off keeps
  rebuilds fast. Nothing there describes the resulting geometry.
- Where two rounds of one operation intersect each other, the
  intersection is computed and the rounds are trimmed to it, so that the
  result is a valid solid [14].

The rolling ball gives no answer here: no ball touches both seats. The
rule settled here is the second statement's, carried across the zone:

- **Every round keeps its own constant section.** Each wall's band runs on
  past its edge's ends through the tight zone, to the plane of the next
  wall (a square corner) or to the plane square to the edge through the far
  side of the face closing the zone (a half cylinder between facing
  walls). The fill is the union of the bands' fills, cut to the solid's
  air: where two rounds cross they meet along their intersection, a G0
  crease, and the faces of the tight zone (a floor narrower than twice the
  radius, a corner face) are buried where the fill covers them. Each round
  still meets its own wall G1.
- At a corner face tighter than the radius between two planar walls
  neither parallel nor in line (a pocket's corner rounded earlier, a
  cylinder meeting its walls at kinks, an elliptic corner), the ball
  rolling along a wall stops where it touches the other wall's plane too,
  clear of the corner face. The material between that ball, the floor,
  both walls and the corner face is what no ball resting on the floor
  reaches, and it is filled (amendment "the ball stopped against both
  walls"). The bands mitred there would leave part of it air and fill
  less than the round at a tangent corner's own radius, where the ball
  rolls round the corner face. Across a narrow floor no ball is clear of
  the far wall, no ball stops, and the union is the trimmed intersection
  above, but at a circular corner face tangent to both walls, which is
  refused by name.
- **The strategies** are the three switches `narrow_blend_made`,
  `narrow_whole_face` and `narrow_partial_face`, on by default and tried
  cheapest first. They say what the tight zone may be made of, and each
  takes what the ones before it take:
  - **blend-made only**: constant-radius rounds only. These are the
    request's own rounds crossing over a narrow floor, and corner faces
    that are cylinders tangent to both their walls closing a narrow floor
    (a stadium's ends);
  - **whole face**: also one whole corner face that no constant-radius
    round made, such as a cylinder meeting its walls at kinks;
  - **partial face**: also a zone covering part of a face, the band split
    where the zone starts and ends.

  A passage that the strategies switched on do not take is refused by
  name, naming them. These switches stand apart from blend into round,
  hold edge and trim through, whose order and option-off behaviour they
  leave unchanged.

**What is built for narrow passages in this step.**

- A planar floor's rim of concave edges, with planar walls square to the
  floor. Each pair of neighbouring walls meets in one of these ways:
  - at a square corner, sharp or through a cylindrical corner face square
    to the floor and tighter than the radius, which stands within the
    radius of both walls and meets them at kinks (one tangent to both is
    refused by name, above);
  - across a half cylinder tangent to two facing walls.

  Open ends must be flush on end faces square to the edge. There must be a
  tight corner face, or two facing walls no farther apart than twice the
  radius but farther apart than the radius. Exactly twice the radius
  apart, the two contacts meet on one line of the floor and the two rounds
  make one half circle, the trough's section.
- Each band's fill is its spandrel swept along the band, one prism, and
  the prisms are fused into the solid one boolean each. They are built
  only where nothing of the solid but the floor, the walls, the corner
  faces and the end faces stands within the prisms' boxes, and none of
  those faces' edges but the request's and those between two of them.
  The fuses must add material, no more than the prisms hold, and the
  result must check valid. Otherwise the request goes on to the engine.
- **Not built** (the part "Narrow passages, more shapes" below builds
  several of these):
  - a zone covering part of a face. Nothing needs partial face alone
    yet; such a request goes on to the engine, which refuses it by name;
  - walls not square to the floor or to each other;
  - a curved floor;
  - a corner face that is not a cylinder;
  - facing walls no farther apart than the radius (a band would cross the
    wall it faces);
  - walls lower than the radius.

  These go on to the engine, which refuses them by name.

**Oracle** (`tests/fillet/narrow_passage.rs`). The reference is the union's
definition, sampled without the construction. Over a point of the floor
at distance `s` from the nearest wall plane, the fill stands
`H(s) = r - sqrt(r^2 - (r - s)^2)` tall. It is integrated over the air's
plan in one variable: the strip `s` in from the walls of a rectangle is
`2 (w + l) - 8 s` long, a stadium's chord at `s` is known in closed form,
and each corner face's material is taken off by its own integral. That
integral is checked against a direct integral over both halves of the
corner. Gauss-Legendre throughout, with `s = t^2` where a square root
starts. The bound is the change from 24 to 48 points, below 1e-15 in
every case. A through slot has a closed form.

| case (r 4, floor 7 deep) | fill built | reference | error | worst G1 (round to wall) |
|---|---|---|---|---|
| through slot 6 wide, 20 long | 135.662523995 | 135.662523995 | 1.1e-12 | 0 rad |
| stadium pocket 20 by 6, ends r 3 | 119.916295109 | 119.916295109 | 1.5e-12 | 0 rad |
| pocket 20 by 14, corners r 3 at kinks 2 in | 194.342573041 | 194.342573041 | 2.9e-12 | 0 rad |
| through slot 8 wide (twice the radius), 20 long | 137.345175426 | 137.345175426 | below 1e-6 | 0 rad |

- Each result is valid and closed. The narrow floor is taken whole.
- The pocket 20 by 14 whose corners are rounded at 2, tangent to both
  walls, was built with its bands mitred at the corners (fill
  198.927647132). It is now refused by name, as the corner rule above
  says.
- With blend-made off, a blend-made passage gets the same solid from
  whole face, and with whole face off too, from partial face. With all
  three off it is refused by name. The kinked corners with whole face and
  partial face off are refused by name.
- A slot twice the radius wide or wider is no narrow passage: it builds as
  before with every strategy off.
- A slot no wider than the radius, and one shallower than the radius, go
  on to the engine's refusal by name.
- A slot exactly twice the radius wide answers within a time bound: the
  two rounds give the half-circle trough, and one round alone gives its
  own band. The ball of that one round stands tangent to the far wall all
  along, so the far-edge proof that every face clears the balls has no
  margin anywhere. That proof halves each interval between its stations,
  and it now stops after 2^17 distance measures per interval, the face
  then not shown clear, instead of walking the whole tree of 24 halvings.
  The most a passing proof uses is about 46,000.

**Narrow passages, more shapes.** The rule of the part "Narrow
passages" stands: every round keeps its section, runs on to the plane of
the next wall, and the fill is the union of the bands' fills cut to the
solid's air. What follows settles how it reads on more shapes.

- **A zone covering part of a face.** Two walls face each other closer
  than twice the radius over part of one's length only (a pocket narrow
  up to a step and wider past it). The tight zone covers that part of
  the wall's face, and the band is split there in effect: the other
  wall's band crosses it along a G0 crease over the zone, and past the
  zone the band is its own round, meeting its wall G1 as everywhere.
  Such a passage needs `narrow_partial_face`; with it off, it is refused
  by name.
- **A convex corner of the walls** (the floor's rim turning outward, as
  at a step). The ball rolls round the walls' vertical edge resting on
  it, so the fill there is the band's spandrel turned about that edge
  through the angle between the walls' normals. The bands either side
  stop flush on it. This is the rolling ball's own fill, not a tight
  zone.
- **Walls not square to each other.** At a concave sharp corner of any
  angle each band runs on past the corner to the next wall's plane and
  is cut by it; the two bands meet along their intersection, mitred as
  at a square corner. A band runs on `r cot(alpha)` past an obtuse corner
  of angle `pi - alpha`, and none past an acute one, whose band the next
  wall's plane cuts before the corner. Where the run on passes the next
  wall's far end, that end must be a concave corner too (the run on is
  then behind the wall beyond, inside the solid); otherwise the run on
  must stand against the next wall's own face.
- **Walls no farther apart than the radius.** Each band crosses the wall
  it faces and is cut there, so over the slot the fill stands as tall as
  the taller of the two rounds. A section that passes into the solid
  through a wall must not come out into air again: no other wall of the
  passage in a band's room may face the way its sections run (a thin rib
  standing nearer than the radius, with air behind it, is not built).
- **Walls not square to the floor.** The engine already builds these
  (each wall's round spanning the dihedral angle between floor and wall,
  the rounds meeting where they cross), and its result is the union of
  the bands' fills: the oracle below measures it.

**What stays refused by name.** A floor that is not planar; a corner
face that is not a cylinder (an elliptic corner, for instance, which the
part "Narrow passages, elliptic corners" below builds); a band that would
cross a thin wall into air beyond (the part "Narrow passages, a band
through a thin rib" below builds one case); walls lower than the radius.
Each goes on to the engine, which refuses it by name.

**Oracle** (`tests/fillet/narrow_passage.rs`). The reference is the plan's
erosion, computed without the construction. Over the plan `P` of the
passage's air, the fill's section at height `z` above the floor is the
part of `P` within `h(z)` of its rim (`h(s) = r - sqrt(r^2 - (r - s)^2)`
is its own inverse, the quarter circle's height and reach swapping), so
the fill is the integral over `z` of `P`'s area less the area of `P`
farther than `h(z)` from its rim. That area is `P` clipped by its sides'
lines moved in (a convex plan) or the step's closed form (its two
rectangles moved in, less their overlap, and beside the convex corner a
square less its quarter disc). The integral is Gauss-Legendre on 400 and
800 panels with `z = t^2`; the bound is their difference. The new
reference reproduces the strip integral of the part above on a 20 by 14
rectangle to 1e-12. Leaning walls take the plan at each height (each
wall moved out `z cot(alpha)`) and the arc's reach there,
`r cot(alpha / 2) - sqrt(r^2 - (r - z)^2)`, up to `r (1 + cos(alpha))`.

| case (r 4, floor 7 deep) | strategy | fill built | reference | error | bound |
|---|---|---|---|---|---|
| stepped pocket, 6 wide to 12 wide | partial face | 193.207983816 | 193.207983853 | 3.6e-8 | 3.5e-7 |
| stepped pocket, 3 wide to 12 wide | partial face | 180.938946060 | 180.938945557 | 5.0e-7 | 9.2e-7 |
| through slot 3 wide (below r), 20 long | blend-made | 109.512215925 | 109.512214747 | 1.2e-6 | 2.1e-6 |
| through slot 4 wide (= r), 20 long | blend-made | 123.460848223 | 123.460847646 | 5.8e-7 | 1.0e-5 |
| pocket 20 by 6, corners chamfered 1.5 (135 degrees) | blend-made | 144.992378358 | 144.992378433 | 7.5e-8 | 7.1e-7 |
| parallelogram pocket 6 wide (60 and 120 degrees) | blend-made | 142.014167859 | 142.014167918 | 5.9e-8 | 5.6e-7 |
| pocket 20 by 6, walls leaning out 0.05 rad | (engine) | 138.600086899 | 138.600087045 | 1.5e-7 | 1.4e-6 |
| pocket 20 by 6, walls leaning in 0.05 rad | (engine) | 167.891947753 | 167.891947306 | 4.5e-7 | 7.6e-7 |

- Each result checks valid with a closed shell, and every round meets its
  own wall G1 (worst 0 rad).
- The stepped pockets build with partial face alone, and are refused by
  name ("partial face is off") with it off.
- Refused by name: a pocket with elliptic corners, a thin rib 2 from a
  wall with air behind it, a slot whose floor is a cylinder.

**Narrow passages, elliptic corners.** The rule of the part "Narrow
passages" stands for a corner face that is an elliptic cylinder square to
the floor, its rim edge an arc of an ellipse in the floor's plane.

- **Tight all along.** The arc's radius of curvature must stay below the
  radius everywhere on it. On an ellipse that radius is greatest at an end
  of the arc or at an end of the minor axis within it, so the check is
  exact. A corner whose radius of curvature reaches the radius somewhere
  is no tight zone there: the ball touching the floor rolls along the arc,
  and the round is the rolling ball's own, which this rule does not give.
  Such a corner is refused by name.
- **Read as the circular corner that meets its walls at kinks**, tangent
  to them or not. At a square corner the arc must stand
  within the radius of both walls, and each band runs on to the next
  wall's plane, mitred with the other. Between two facing walls the arc
  must be tangent to both, and each band runs on to the plane square to
  its edge through the arc's far point, the arc's greatest reach along
  the edge. The fill is the union of the bands' fills cut to the solid's
  air, and the corner face is buried where the fill covers it.
- **Whole face.** No constant-radius round makes an ellipse, so an
  elliptic corner needs `narrow_whole_face` even where it is tangent to
  both walls. With whole face and partial face off it is refused by name.
- A corner face of any other curve (a B-spline, for instance) stays
  refused by name.

**Oracle** (`tests/fillet/narrow_passage.rs`). Over each point of the plan the
fill stands `H(s)` tall, `s` its distance to the nearer wall plane. The
elliptic pocket's fill is the sharp rectangle's strip integral less, at
each corner, the integral of `H(min(u, v))` over the corner material under
the arc (`u`, `v` the distances to the two walls), each column split
where the arc crosses the diagonal, `H`'s own integral in closed form. The
elliptic stadium's is the strip integral with each strip as long as the
straight walls plus the two half ellipses' chords at its distance from the
wall. Gauss-Legendre on 24 and 48 points, `s = t^2` where a square root
starts; the bound is their difference. With equal semi-axes the corner
reference reproduces the circular corner's to 1e-9, and swapping the
semi-axes (columns taken the other way) gives the same value to 1e-12.

| case (r 4, floor 7 deep) | strategy | fill built | reference | error | tolerance |
|---|---|---|---|---|---|
| pocket 20 by 14, quarter-ellipse corners 2.5 by 2 | whole face | 196.670045010 | 196.670045233 | 2.2e-7 | 1e-6 |
| stadium 20 by 6, half-ellipse ends reaching 3.2 | whole face | 118.866546517 | 118.866546517 | 1.2e-10 | 1e-6 |

- Each result checks valid with a closed shell, and every round meets its
  own wall G1 (worst 0 rad).
- The pocket's error comes from the corner faces' trimming curves, where
  each round meets the elliptic cylinder: they are fitted, and lie within
  6.3e-8 of both surfaces, under the model's confusion of 1e-7. The
  original solid's volume matches its closed form to 4e-12.
- Refused by name: the elliptic pocket with whole face and partial face
  off ("whole face and partial face are off"); quarter ellipses 3.5 by 2,
  whose radius of curvature reaches 6.1 at the long walls.

**Narrow passages, a band through a thin rib.** The rule of the part
"Narrow passages" stands: the fill is the union of the bands' fills, cut
to the solid's air. A band may now cross a thin rib (a wall standing
nearer than the radius, with air behind it) in one case.

- **The case.** The rib's far wall is a wall of the same passage (its
  edge with the floor is asked too), parallel to the crossing band's wall
  and facing the same way, and its own band spans that wall whole and is
  not cut at a corner. A point that comes out behind the rib lies nearer
  the far wall's plane than the crossing band's wall, and over the far
  wall's band, so that band's section stands taller there: the far band
  already holds all that comes out, and the union is unchanged by it.
  The crossing band's prism is fused as it stands.
- **A rib's convex corners.** The ball pivots on each of the rib's
  vertical edges as at any convex corner. A wall of the passage standing
  wholly behind such an edge (square to the floor, facing neither of the
  turned spandrel's end sections away, the edge on its air side) is
  clear of the turned fill, which no section carries through it; the
  pocket's wall beside the rib is such a wall for the rib's far corners.
- **Still refused by name**: a rib whose far side is not asked (what
  comes out behind it would be air nothing fills); a far side not
  parallel to the crossing band's wall; a far band cut at a corner; walls
  lower than the radius. The union is still the definition there, but no
  check here shows the prism's part behind the rib is held.

**Oracle** (`tests/fillet/narrow_passage.rs`). The plan is a pocket 20 by 14
less a rib 10 by 1 standing 2 from one long wall. Its part farther than
`s` from the rim is the pocket moved in by `s` less the rib grown by `s`
(a rectangle with quarter discs at its corners) where it lies within the
pocket moved in, in closed form row by row across the rib. The fill is
the integral over `s` of the plan within `s` of the rim against
`-H'(s)`, split where the closed form changes pieces (at 1, 2, 2.5 and
3), with `s = a + t^2` from each `a` where a square root starts (0, 1
and 2.5). Gauss-Legendre on 24 and 48 points a piece; the bound is their
difference. Self-checks: the closed form reproduces the unclipped grown
rib below 1 and the half disc's rows from 2 to 2.5 to 1e-12, and a count
of 0.01 grid cells by distance to the rim to 5e-3; the layered integral
over the height of the part above agrees within its own bound.

| case (r 4, floor 7 deep) | strategy | fill built | reference | error | ref. bound | test tolerance |
|---|---|---|---|---|---|---|
| pocket 20 by 14, rib 1 thick 2 from a wall | partial face | 268.038055924 | 268.038055924 | 1.8e-12 | 2.8e-13 | 1e-10 |

- The result checks valid with a closed shell, and every round meets its
  own wall G1 (worst 0 rad).
- It needs partial face: the rib's ends face the pocket's ends over part
  of their walls. With partial face off it is refused by name.
- Refused by name: the rib's far edge not asked; a rib whose far side
  runs from 1 to 1.5 off its near side.

**Narrow passages, walls lower than the radius.** A wall lower than
the radius gives no band of the part "Narrow passages": its section would
stand above the wall's top, material over the top face in the air. The
rule here is the one round of such a wall already has, carried into the
passage.

- **Each wall's round.** The ball touches the floor and rests on the
  wall's top edge, the far-edge round of amendment "M5d": the wall is the
  narrow face, the edge its far edge. A wall `h` high holds the ball's
  centre `r` above the floor and `d = sqrt(h (2 r - h))` out from the
  wall, where it touches the floor. The section closes on the crease
  between the floor and the wall, so the wall is buried whole and the
  round meets the top face at the edge at a kink, `acos((r - h) / r)`
  between their normals. This follows the public documentation surveyed
  above for a round wider than its wall (part "Hold edge, more seats"):
  the ball touches one original face and is supported by the kept edge,
  and the round ends on that edge rather than staying tangent to the
  wall's plane and standing above the top face.
- **In a passage.** The fill is the union of the two walls' sections,
  as in every narrow passage: where the two rounds meet over the floor
  they are trimmed to their intersection, a G0 crease, and the floor is
  buried. The two balls' centres stand at one height, so the crease runs
  midway between them.
- **Built** for a through slot only: two straight floor edges along
  facing walls square to a planar floor, over the same run, each wall a
  rectangle under a plane facing up, the ends flush on end faces square
  to the edges. Both floor touches must lie on the floor (`d < w` for each
  wall, `w` the slot's width), so neither section reaches the far wall,
  and the sections must meet (`w <= d + d'`); otherwise the request goes
  on as before. Nothing of the solid but the floor, the walls, their top
  faces and the end faces may stand in the box the two balls take up
  rolling the run (from behind each top edge to the balls' tops), and none
  of those faces' edges but the request's and those between two of them.
  Each section is one prism fused into the solid, under the checks of the
  part "Narrow passages". The tight zone is the request's own rounds
  crossing over the floor, so it needs `narrow_blend_made` (or a later
  strategy); with all three off it is refused by name.
- **Still refused by name**: a slot narrower than a ball's reach on the
  floor (the section would pass under the far wall); a low wall facing a
  wall at least the radius high; low walls meeting at corners (a pocket);
  any other low wall. Each goes on to the engine, which refuses it.

**Oracle** (`tests/fillet/narrow_passage.rs`). The section is in closed form.
The area under one arc is `r d - G(d)`, `G` the integral of
`sqrt(r^2 - u^2)`, and the two arcs cross `delta = (d + d' - w) / 2` in
from each ball's touch, so the union is
`r d - G(d) + r d' - G(d') - 2 (r delta - G(delta))`, times the run's
length. Self-checks: each arc passes its top edge and touches the floor
flat, both arcs pass the closed form's crossing, and Gauss-Legendre on
200 points either side of the crossing agrees with the closed form to
1e-12 (48 points leave 1e-12 on the 3.5 high wall, whose arc is steep
at the wall). The built solid is also measured against the closed form's
geometry: the angle between the round's and the top face's normals along
each top edge, and the crease's place.

| case (r 4, floor 7 deep, 20 long) | strategy | fill built | reference | error | test tolerance |
|---|---|---|---|---|---|
| through slot 6 wide, walls 3 high | blend-made | 119.303631057 | 119.303631057 | 1.7e-13 | 1e-9 |
| through slot 5 wide, walls 2 and 3.5 high | blend-made | 103.624071420 | 103.624071420 | 8.0e-13 | 1e-9 |

- Each result checks valid with a closed shell; no face of the floor or of
  either wall is left.
- Along each of the two top edges the angle between the round's and the
  top face's normals is within 2.2e-16 rad of `acos((r - h) / r)`, and
  the one crease lies within 8.9e-16 of its closed-form line (tolerance
  1e-9 for both).
- With every narrow-passage strategy off the 6 wide slot is refused by
  name. A slot 3 wide with walls 3 high (each ball touching the floor
  3.87 out, past the far wall) goes on to the engine's refusal by name.

**Hold edge, more seats.** The public documentation surveyed above
gives the edge seat by the ball (it touches one original face and is
supported by the kept edge) and adds that the ball may roll onto
adjacent edges; it gives no geometry for where one kept edge stops and
the next begins, for several stretches on one round, or for a round's
end on an end face that leans. §13, question 8 already rests the ball on
whatever of the boundary it meets, a vertex among the seats, its offset
the sphere about it [3]. The papers on rolling-ball blends define the
round as the envelope of a ball kept in contact with the boundary [2].
What follows is settled from those.

- **Where the ball rests.** The ball touches `b` and stands as near
  `a`'s plane as the region of `a` (its faces in that plane, taken as
  one) lets it: its centre on `b`'s offset at the radius from the nearest
  point of that region. That point is the ball's contact on `a` where the
  contact lies on `a` (the band), a point inside a sharp edge of `a` (the
  edge seat of the part above), or a vertex where two sharp edges of `a`
  meet (a vertex seat). This reads the single run of the part above as
  before.
- **A vertex seat.** Where the foot on a held edge reaches the vertex
  where that edge stops and the next goes on, the ball rests on the
  vertex: its centre stays the radius from it while it touches `b`. Every
  ball of that piece passes through the vertex, so the piece closes to it
  there. The nearest point moves from an edge to a vertex only where the
  vertex is a convex corner of `a`'s region; the centre's path is then
  smooth (C1) across both changes, the two offsets are tangent, and the
  pieces share the ball's arc there, which lies in its plane square to the
  spine. The pieces meet G1 on it.
- **A ball on two edges at once.** Where `a`'s region turns the other
  way at a vertex (a pocket's corner, a notch), the nearest point jumps
  from one edge to the other without passing the vertex, the ball resting
  on both at once. The centre's path turns a corner there, and the balls
  next to the corner reach into the pocket past both edges, so the round
  would pass through the pocket's walls and the edges could not both be
  kept. That is not held; the request goes on to trim through, as before.
  The part "Hold edge, two edges at once" below builds it.
- **Several stretches.** Each stretch where the ball leaves the band is
  held on its own terms, and the band runs between them. With hold edge at
  the end off, a round any of whose stretches reaches an end of the band
  goes on to trim through as a whole.
- **A chain.** Edges end to end along one line, each between a face of
  the same two planes, are one round over the line from the chain's first
  vertex to its last; the seams between faces of one plane are not edges
  of `a`'s region. Inside the chain no other face may meet it.
- **An oblique end face.** An end face whose normal stands within 60
  degrees of the edge cuts the round in its own plane, as amendment
  "M5f" cuts a band: the band in the ellipse its plane cuts from the
  band's cylinder, a fitted piece through sections by planes that turn
  from the piece's other end to the end face's plane. Where no ball's
  foot reaches the end face's plane (a held edge leaving the end too
  steeply, its feet trailing the balls), the piece has no end there and
  the request goes on to trim through. (The part "Hold edge, end faces"
  below settles these ends.)
- **The boss's underside (amendment "M5c").** There the contact on the
  wall runs into the boss, not past a sharp edge into air: the edge where
  the wall meets the boss's underside is concave, and the vertex where it
  meets the wall's cut is not a corner of the wall's region the ball could
  rest on from outside. It does not reduce to a vertex seat, and stays
  with trim through.

**What is built for hold edge in this step.** A round of a chain of
straight edges along one line between two planes meeting convexly, ending
on end faces whose normals stand within 60 degrees of the edge. The edges
of `a`'s region within reach are lines or circles in its plane. The
ball's seat is read at a thousand stations and each change found by
bisection; the pieces between are kept only where every change is the
band onto an edge, or an edge onto a vertex where it stops, and no piece
is shorter than a ten-thousandth of the radius. A piece on an edge or a
vertex is fitted through its balls' arcs, or, reaching an end face,
through its sections by planes turning to that face's plane. A piece on a
vertex closes to the vertex along one side of its patch; its pieces' ends
there are that patch's own boundary iso-curves, whose pcurves are the
chart's straight sides, read exactly. The tool, its proofs and the
options are those of the part above, every face past a held edge or at a
held vertex counted with the faces past the held edge.

**Oracle** (`tests/fillet/hold_edge_seats.rs`). The reference is the definition,
sampled without the construction: the ball's centre stands the radius
behind the front, at depth `sqrt(r^2 - h^2)` under the top, `h` the
distance in the top's plane from its contact to the top's region, worked
from the region's polygon or pockets directly. The cut is integrated as
in the part above, split at the seat changes. On the leaning ends: the
band's part near each end is its spandrel over the length between the end
planes, a closed form from the spandrel's first moment
`r^3 (5/6 - pi/4)`; at a canal's leaning end the columns are integrated up
to the end plane, in `q` with `x = 20 - q^2 / 4` where the plane clips
them.

| case (r 4) | cut away (built) | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| vertex seat: top narrowing behind a cliff edge with a kink at `(14, 2.5)`, held from `x = 4` to the end | 53.507792555 | 53.507792541 | 1.4e-8 | 6.0e-8 | 2.1e-6 rad |
| two runs: two pockets r 5 beside a band 40 long | 124.215057101 | 124.215056840 | 2.6e-7 | 1.3e-8 | 1.7e-6 rad |
| a chain of three edges over a split top and front, pocket r 5 | 96.443822236 | 96.443822276 | 4.0e-8 | 6.5e-9 | 1.7e-6 rad |
| both end faces leaning (`x = y / 4`, `x = 30 + 3 z / 10`), pocket r 5 | 94.756504255 | 94.756504295 | 4.0e-8 | 6.5e-9 | 1.7e-6 rad |
| a canal cut by a leaning end face (`x = 20 + z / 4`) | 63.109947456 | 63.109947560 | 1.0e-7 | 4.6e-9 | 1.1e-6 rad |

The volume comparisons are in the heavy tier; the builds, joins and kept
edges are in the default one.

- Each result is valid and closed, every fitted piece meets its
  neighbours, the band and the front within 1e-5 rad of tangent, and the
  held edges are kept on their curves.
- The vertex seat reaches its part's end: with hold edge at the end off,
  or hold edge off, the request goes on to trim through, which refuses
  this part by name; with trim through off too it is refused naming hold
  edge at the end.
- A square pocket beside the edge (the ball on two rims at once) is held
  by the parts "Hold edge, two edges at once" and "Hold edge, steep ends
  and one point" below.

**Hold edge, chains that turn (#1237).** The part above reads the ball's
seat as the nearest point of `a`'s region and keeps two kinds of seat
change: the band onto an edge, and an edge onto the vertex where it stops.
A chain of held edges that turns tangentially (a line, an arc and a line
in `a`'s plane, as where a top's outline has a rounded corner in plan)
needs a third, and the same rule settles it, as the surveyed
documentation's ball rolling onto adjacent edges does; no new source is
needed.

- **Where the ball rests.** Where two held edges meet tangentially, the
  nearest point of `a`'s region passes from one to the other through their
  vertex and never rests on it: on either side the other edge's own foot
  is as near. The vertex is not a seat.
- **The seat change.** At the vertex the ball's foot lies on both edges,
  the pipes about them (a cylinder about the line, a torus about the arc)
  are tangent along the circle about that point, and so the centre's path
  on `b`'s offset is C1 there. The two pieces share the ball's arc, in its
  plane square to the spine, and meet G1 on it, as at a vertex seat.
- **Either turn.** The chain may turn either way. Where it bends away
  from `a`'s region (the arc's centre outside it), the nearest point stays
  on the arc only while the balls stand behind the region by less than the
  arc's radius. Past that, it jumps from one line to the other, the ball
  resting on two edges at once, and that is not held, as for a pocket's
  square corner. The part "Hold edge, two edges at once" below builds it.

**What is built.** The part above, with an edge onto the next one where
they meet tangentially, within the angular tolerance, as a further seat
change, kept only where the feet of the balls on both edges at the change lie at
their vertex within a millionth of the radius. Every other change,
including a jump between edges that do not share a vertex, still goes
on to trim through.

**Oracle** (`tests/fillet/hold_edge_seats.rs`). As in the part above. The top's
region is the wedge between its two lines moved by the arc's radius toward
the arc's centre, grown by that radius where the centre lies in front, the
rest of the plane so grown where it lies behind. The distance `h` from
each contact to the region is then worked out from that wedge directly.
With the corner's radius at 1e-9 it gives the polyline's distances to
1e-8.

| case (r 4, part 20 long) | cut away (built) | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| narrowing: cliff edge `(0, 4.8)`, `(12, 3.6)`, `(20, 0.4)`, corner arc r 8, held from `x = 8` to the end | 56.964521731 | 56.964521704 | 2.7e-8 | 7.3e-9 | 1.1e-6 rad |
| widening: cliff edge `(0, 7)`, `(9, 2.5)`, `(20, 1.5)`, corner arc r 6, held from `x = 6` to the end | 52.196848416 | 52.196848455 | 3.9e-8 | 7.9e-8 | 9.8e-7 rad |

- Each result is valid and closed, and every fitted piece meets its
  neighbours, the band and the front within 1e-5 rad of tangent.
- The result keeps the two lines and the arc whole, on their curves
  within 1e-9 (measured 2e-15).
- Hold edge at the end off and hold edge off give the same refusal by
  trim through; with trim through off too, the request is refused naming
  hold edge at the end.
- The widening chain with its arc at r 1.5 has its foot jump from line to
  line and is not held: the request gets the same refusal as with hold
  edge off.
- Here the held edges turn and the round stays straight; a round whose
  own chain turns is the part "Hold edge, a round whose chain turns"
  below.

**Hold edge, two edges at once (#1237).** The parts above leave the ball
resting on two edges at once to trim through: where `a`'s region turns
away at a vertex (a pocket's corner, or a chain's corner rounded less than
the balls stand behind `a`), the nearest point jumps from one edge to the
other and the balls near the jump reach past both edges. The public
documentation surveyed above adds that a round keeping its edges is broken
into separate surfaces, and that its top edge may dip below the face it
leaves. The rolling-ball papers [2] define the round as the boundary of
the balls' union. What follows is settled from those, with the nearest
point of `a`'s region as the rule.

- **Where the ball rests.** Unchanged: on `b`'s offset at the radius from
  the nearest point of `a`'s region. At the jump that point is two, one
  on each edge, at the same distance; the centre's path is continuous but
  turns a corner there.
- **The round at the jump.** The union of the balls takes, at a corner of
  the centres' path, the part of that corner's ball between the two
  characteristic circles, on the side the path turns away from: the lune
  between the planes through the centre square to the path's tangent on
  either side. Bounded by `a`'s plane, it is a patch of that ball's sphere
  between its arcs from the contact on `b` to the two feet and the circle
  where the sphere meets `a`'s plane. It meets the pieces either side G1,
  each along the characteristic circle they share with it. The jump is
  kept only where each foot lies outside the other side's next balls (the
  lune holds both feet), the path turns by more than a millionth of a
  radian, and the two balls agree within a millionth of the radius.
- **Trimmed by the faces past the edges.** The balls near the jump and
  that patch stand over the void past the two edges, so the round and the
  faces past the edges trim each other: the round is the boundary of the
  region cut away within the solid. The edges between the two feet (the
  corner of the region between them, and any edge joining them through
  vertices) are cut away, so the result's top edge dips there, as the
  documentation says. Each held edge is kept under every foot.
- **A foot that does not move.** An edge square to the spine (a square
  pocket's side) holds every foot of its piece on one point, and the
  band's section where the ball leaves the band lies in that side's own
  plane. The boolean resolves that tool (#1296). The piece is built
  exactly, as the part "Hold edge, steep ends and one point (#1296)"
  below settles.

**What is built.** The parts above, with an edge onto another that the
foot jumps to as a further seat change. The tool is the region between the
edge and the round, the jump's sphere patch among its faces, the arc where
that sphere meets `a`'s plane among the edges of its face there. It is
built only where nothing but the faces already counted, the faces past
every edge joining the two edges through the vertices where they stop, and
the faces at those vertices stands within the box it can take up, that
arc's points counted in the box. (The part "Hold edge, a shallow pocket" below
also lets a pocket's floor stand there, clear of the tool.) It passes over void, so the cut must take
the tool's volume within the solid (the common of the two), not its whole
volume. The result must check valid and keep the held edges under every
foot, as before.

**Oracle** (`tests/fillet/hold_edge_seats.rs`). As in the parts above, with the
material stated: the faces below the top's edges stand square to it,
deeper than any ball reaches, so each column of the cut is counted only as
far behind the front as the top runs before it first gives way, and the
column is split where the cut stops reaching past that. A convex pocket's
distance from a point inside it is that to its nearest side.

| case (r 4) | cut away (built) | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| pocket corners: block 30 long, pocket `(10, 2)`, `(20, 2.6)`, `(21.5, 10)`, `(8.5, 10)` sunk 8, two jumps | 92.927741790 | 92.927741349 | 4.4e-7 | 1.2e-6 | 3.2e-6 rad |
| a chain's corner rounded r 1.5: cliff edge `(0, 7)`, `(9, 2.5)`, `(20, 1.5)`, one jump, held to the end | 52.131868295 | 52.131868360 | 6.5e-8 | 3.4e-9 | 9.9e-7 rad |

- Each result is valid and closed, holds one sphere patch per jump, and
  every fitted piece meets its neighbours, the sphere patches, the band
  and the front within 1e-5 rad of tangent.
- The held edges are kept on their lines within 1e-9 (measured 4e-15),
  each from its first foot to its last; the pocket's rims between the feet
  at each corner are gone, and so is the chain's arc.
- On the chain, between each foot and the arc the sphere meets the cliff's
  face just under the top, touching it at the foot. The result holds that
  stretch (0.006 long) as a piece of the line, its edge's tolerance (5.2e-6)
  covering how far the sphere's curve dips below it (5.1e-6), within a
  confusion.
- Hold edge off: trim through, which notches the pocket's part (cutting
  more) and refuses the chain's by name as before; with trim through off
  too, either is refused naming hold edge.
- The square pocket is held; its oracle is in the part "Hold edge, steep
  ends and one point (#1296)" below.

**Hold edge, curved faces and general held edges (#1237).** The parts
above hold a round between two planes, its held edges lines or circles
in `a`'s plane. The public documentation surveyed above states the rule
by the ball alone (it touches one face and rests on the kept edge) and
names no restriction on the kind of face or edge; the rolling-ball
papers [2] define the round as the envelope of a ball kept on the
boundary, whatever the boundary's curves. What follows is settled from
those, with the nearest point of `a`'s region as the rule.

- **A cylinder beside the edge.** Where `b` is a cylinder whose axis
  runs along the edge (the edge one of its rulings), `b`'s offset is the
  coaxial cylinder at the radius inside the material, and it meets the
  offset of `a`'s plane in a line along the edge: the band is still a
  cylinder, its contact on `b` a ruling. Off the band the ball keeps to
  `b`'s offset: its centre rises from the band's centre round the axis,
  on the circle of that offset in its plane square to the edge, until it
  stands the radius from its seat (or the circle turns back from `a`'s
  plane, and the seat is not reached). Everything else is the parts
  above: the seat changes, the pieces, the joins.
- **The end faces there.** A leaning end face cuts that cylinder in an
  ellipse, so the tool's edge on `b` at an end would be an ellipse's arc;
  on a cylinder the end faces stand square to the edge, and the tool's
  edges across `b` at the ends are arcs about the axis. A leaning one
  goes on to trim through. (The part "Hold edge, end faces" below builds
  it.)
- **Other curved faces beside the edge.** On a cone whose ruling is the
  edge, or any other curved `b`, the offsets of `a` and `b` meet in a
  curve, not a line along the edge: the band is not straight, and the
  pieces above do not apply. A held edge on a curved `a` (a rim on a
  drum) has no plane to rest the ball over. Both go on to trim through,
  unchanged. (The part "Hold edge, a held edge on a drum" below builds
  the rim on a drum.)
- **A held edge of any curve.** A held edge may be any curve lying in
  `a`'s plane (an ellipse, a B-spline). The ball's foot on it is the
  curve's nearest point to the centre, found from the nearest of 256
  points along it by Newton's step kept between its neighbours, to
  rounding. Where an open held edge runs to an end face, it is carried
  on past the face along its tangent there, as a line runs on along
  itself, the ball's feet past the face cut off with the round
  (amendment "M5f"): a curve's own continuation past its range is not
  part of the solid, and the tangent is the extension that keeps the
  centres' path C1 at the end face.

**What is built.** The parts above, with `b` a plane or a cylinder whose
axis runs along the edge (its end faces then square to the edge), and
every edge of `a`'s region within reach any curve in `a`'s plane. The
tool's edges across `b` from the edge to the contact are segments on a
plane and arcs on the cylinder, their points counted in the box it can
take up. The tool, its proofs and the options are those of the parts
above.

**Oracle** (`tests/fillet/hold_edge_curved.rs`). As in the parts above. On the
drum the reference's centre rises on the circle 6 from the drum's axis,
by bisection, until `sqrt(h^2 + z^2) = r`, `h` the distance in the top's
plane from the point over it to the top's region; a point counts as cut
away between its nearest ball's arcs to its contact on the drum and to
its touch on the top or its foot. On the drum's band far from the pocket
the reference gives the section's closed form (the triangle from the
edge to the ball's contacts, less the ball's segment, plus the drum's)
to 1e-9. The ellipse's and the B-spline's distances are by Newton on
their own formulas.

| case (r 4) | cut away (built) | reference | error | bound | worst G1 | held edge off its curve |
|---|---|---|---|---|---|---|
| drum: part 30 long, front a drum r 10 about `(y, z) = (8, -6)`, pocket r 5 at `(15, 6.5)` sunk 8, held from `x = 12.22` to `17.78` | 30.869925920 | 30.869925919 | 1e-9 | 1.2e-9 | 5.2e-7 rad | 2.7e-15 |
| ellipse: part 20 long, cliff edge the lower half of the ellipse about `(10, 9)`, semi-axes 14 and 6, held from `x = 2.26` to `17.74` | 65.012388433 | 65.012388498 | 6.5e-8 | 6.6e-9 | 9.4e-7 rad | 4.4e-15 |
| B-spline: part 20 long, cliff edge the cubic Bezier `(-1, 5.6)`, `(6, 0.6)`, `(14, 1.6)`, `(21, 5.2)`, held from `x = 1.67` to `18.39` | 57.261089158 | 57.261089157 | 1e-9 | 2.2e-9 | 1.0e-6 rad | 3.7e-15 |

The volume comparisons are in the heavy tier (several minutes each, the
reference's nearest-ball search on the drum and the curves' Newton steps
dominating); the builds, joins and kept edges are in the default one.

- Each result is valid and closed, every fitted piece meets the band
  and the front within 1e-5 rad of tangent, and the held edge is kept
  on its curve within 1e-9 over every foot.
- Hold edge off: trim through, as before. The drum part's rim is notched
  (cutting more); the ellipse's and the B-spline's parts are refused by
  trim through by name. With trim through off too, each is refused
  naming hold edge.
- A cone beside the edge, and a bore's rim on the drum, gave the same
  as hold edge off. The parts "Hold edge, a held edge on a drum" and
  "Hold edge, beside a cone" below build them; their tests are in
  `tests/fillet/hold_edge_on_drum.rs` and `tests/fillet/hold_edge_beside_cone.rs`.

**Hold edge, end faces (#1237).** The parts above cut the round at an
end face by one piece's section: the band's ellipse, or a fitted piece's
section by planes turning to the end face's plane. That assumes the balls
past the end face (amendment "M5f": the centres run on as they are, each
held edge carried on along its tangent) that still reach inside the face
rest on the same seat as the piece at the end. It fails where they do
not: a vertex piece reaching the end face, whose feet all stand on the
vertex and never on the face; a held edge whose feet trail the balls,
reached on the face only by balls past it on another seat; and a leaning
end face on a cylinder beside the edge, which cuts `b` in an ellipse. No
new source was needed: M5f's rule is the definition, the round is the
envelope of the balls past the face as well, and the end face trims it.

- **Which ends run on.** Past each end the balls are read, a 64th of the
  radius apart, out to where a ball's arc and the region between it and
  the edge lie wholly past the end face's plane, and stay so for the rest
  of the scan (far enough for any centre to stand a radius past the
  face). An end is cut as before where every ball read that still
  reaches inside the face has the end piece's seat and that piece does
  not rest on one point. Otherwise, and on a cylinder under a leaning end
  face, the round runs on.
- **How a round runs on.** The spine is read into pieces out to the
  first station past which nothing reaches back, plus up to a quarter
  radius more as far as balls stand there. On the band it ends square to
  the edge; elsewhere in its last ball's plane, square to the path of
  the centres, so its end is that ball's arc and the region between it
  and the edge one planar face (on a plane `b` only: on a cylinder that
  plane would cut `b` in an ellipse). That end must lie wholly past the
  end face, lean no more than 60 degrees from square, and have one seat
  from the ball to where its plane meets the edge. The tool so made
  passes over the end face; the cut trims the round by it, and the volume
  proof takes the tool's volume within the solid, as where the ball
  jumps.
- **A seat change past the face is a seat change.** Each change read on
  the way is one the parts above accept. The band onto a held edge is
  accepted only where the band's contact lies on that edge there: past an
  end face a carried edge can cross the round's own edge, where the
  nearest point jumps back to the band without the contact crossing
  anything.
- **Feet that never reach the end face: not held.** Where no ball stands
  past the face (the carried edge falls away faster than a ball touching
  `b` can follow), or the carried edge crosses the round's own edge,
  before the round clears the face, the round past the face is not
  defined: the request goes on to trim through.
- **A vertex piece cut by an end face: built (#1296).** The round runs
  on past the face and the end face trims the vertex piece and the piece
  past it. A piece resting on one point is built at an end only where the
  round runs on; ended in the end piece's section planes, it is not.

**What is built.** The leaning end face on a cylinder beside the edge
(within 60 degrees of square), the band run on past it and trimmed. The
ends the parts above built keep their construction.

**Oracle** (`tests/fillet/hold_edge_ends.rs`). On the drum part's band, far
from the pocket, every section is the same: the corner between the top,
the drum and the ball's arc. Leaning the far end plane to `x = 30 + k z`
changes the volume cut away by `k` times that section's first moment
`∫ z dA`, leaning the near one to `x = k z` by `-k` times it. The moment
is integrated in polar coordinates about the ball's centre, each ray's
reach to the top or the drum in closed form, Gauss-Legendre either side
of the direction to the edge; its bound is the change from 24 to 48
points. The square part's volume is the one "Hold edge, curved faces"
checks against the sampled reference.

| case (r 4, drum part, `∫ z dA` = -0.565316979670, bound 7e-16) | cut away (built) | square plus moment | error | worst G1 |
|---|---|---|---|---|
| far end `x = 30 + z / 4` | 30.728596675 | 30.728596675 | 5.5e-13 | 5.2e-7 rad |
| far end `x = 30 - z / 4` | 31.011255165 | 31.011255165 | 2.2e-12 | 5.2e-7 rad |
| near end `x = -z / 5`, far end `x = 30 + z / 4` | 30.615533279 | 30.615533279 | 1.0e-12 | 5.2e-7 rad |

- Each result is valid and closed, the fitted piece meets the band and
  the drum within 1e-5 rad of tangent, and the pocket's rim is kept on
  its circle within 1e-9 over every foot. The test tolerance is 1e-9.
- Hold edge at the end off holds it the same (the held stretch lies
  inside the band). Hold edge off goes on to trim through, which builds
  the band run on over the pocket's mouth (amendment "a ruled seat carried
  out over an opening"); with trim through off too, it is refused naming
  hold edge.
- Still with trim through, each pinned to give the same as hold edge
  off: feet that never reach the end face (a top's edge bending at
  `(18, 2.5)` down to 0.4 behind the front at the end); a held edge
  crossing the round's edge past a leaning end face (a top narrowing from
  9 to 0.5, the end `x = 20 - z / 2`).
- A vertex piece cut by the end face (a top's edge bending at
  `(19.3, 1.8)` down to 1.45 at the end, #1296) is checked in
  `tests/fillet/hold_edge_seats.rs` against that suite's sampled reference: cut
  away 58.208017878 against 58.208017917 (bound 8.3e-8), worst G1 5.5e-6
  rad, both cliff edges kept. Hold edge at the end off, or hold edge off,
  goes on to trim through, which refuses it by name; with trim through
  off too, it is refused naming hold edge at the end.

**Hold edge, steep ends and one point (#1296).** Two constructions of the
parts above fell short of the definition; both are settled from the
geometry alone.

- **Sections at a steep end.** A piece reaching an end face was fitted
  through its sections by planes whose normal was blended from the
  piece's start plane to the end face's, each through its own station.
  Where the end face leans past about 45 degrees, those planes turn
  faster than they move along the edge at the front's depth, so
  neighbouring sections cross. The contact on `b` then runs forward and
  back (on the canal with its end at `x = 20 + 1.3 z`, out to
  `x = 15.28` and back to `14.96`, where the end plane meets the
  contact), and the surface fitted through those rows folds. The tool's
  face on `b` carried that folded rail, and the boolean found no piece of
  the solid's front. Now the sections are the planes turning about the
  line where the start plane and the end face's plane meet (moved along
  the normal where the two are parallel). Two of them meet only on that
  line, which stands clear of the piece, so the sections never cross.
  Each section must lie wholly ahead of the one before; where one does
  not (the line passing through the piece), the piece is not built and
  the request goes on to trim through.
- **A piece on one point beside a plane.** Where every foot of a piece
  rests on one point `P` (a vertex, or an edge square to the spine) and
  `b` is a plane, each centre lies on `b`'s offset at the radius from
  `P`: a circle about the line through `P` square to `b`. Each ball's
  arc lies in the plane through that line and its centre, so the piece is
  one arc revolved about the line: a torus whose tube reaches the line at
  `P` (a horn torus where `P` lies on the offset, as on a square pocket's
  side). It touches each ball along that ball's arc, so it meets the band
  and the jump's sphere exactly G1 along the arcs it shares with them;
  only `P` itself, where the tube closes, is singular. The 8.6e-5 rad
  measured before came from fitting a B-spline through the arcs near that
  singular point, not from the geometry. The piece is now the revolved
  arc as an exact rational patch. A piece reaching an end face, and any
  piece beside a cylinder (where the centres do not turn about one line),
  is still fitted.

**What is built.** The parts above with both constructions: the steep
ends hold through hold edge, and so does the square pocket. A piece is
revolved only where its first, middle and last balls stand on one circle
about the line within a billionth of the radius, its feet on `P`, and the
patch's corners are their contacts on `b` and `P`.

**Oracle** (`tests/fillet/hold_edge_seats.rs`). The sampled reference of the
parts above. On a steep canal end the columns are integrated up to the end
plane in `q` with `x = 20 - k q^2`, split where the seat changes (the
cliff line meets `y = 4`). Built with trim through off.

| case (r 4) | cut away (built) | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| canal, end `x = 20 + 1.3 z`, 15 deep, cliff 6 to 2 | 61.051423316 | 61.051423391 | 7.5e-8 | 4.5e-9 | 1.4e-6 rad |
| canal, end `x = 20 + 1.5 z`, 12 deep, cliff 6 to 2 | 60.613598489 | 60.613598556 | 6.8e-8 | 4.4e-9 | 1.4e-6 rad |
| canal, end `x = 20 + 1.5 z`, 10 deep, cliff 6 to 2 | 60.613598489 | 60.613598556 | 6.8e-8 | 4.4e-9 | 1.4e-6 rad |
| canal, end `x = 20 + z`, 15 deep, cliff 6 to 2 | 61.681524336 | 61.681524423 | 8.6e-8 | 4.5e-9 | 1.3e-6 rad |
| canal, end `x = 20 + z`, 15 deep, cliff 6 to 1 | 55.888975789 | 55.888975843 | 5.4e-8 | 3.7e-9 | 1.1e-6 rad |
| canal, end `x = 20 + z`, 15 deep, cliff 6 to 0.5 | 52.322566703 | 52.322566731 | 2.8e-8 | 3.3e-9 | 8.6e-7 rad |
| square pocket `(10, 2)` to `(20, 10)` sunk 8, block 30 long | 90.790969752 | 90.790971893 | 2.1e-6 | 1.9e-5 | 2.7e-7 rad |

- Each result is valid and closed, and every fitted or revolved piece
  meets its neighbours, the band, the jump's spheres and the front within
  1e-5 rad of tangent.
- On the square pocket the side rims are kept at their feet `(10, 4)`
  and `(20, 4)`, the front rim from `x = 12` to `18` (the jumps), each on
  its line within 1e-9, and the result holds the two jumps' spheres.
- The canal's quarter-leaning end (`x = 20 + z / 4`) now also builds with
  trim through off: 63.109947457 against 63.109947560.

**Hold edge, a held edge on a drum (#1237).** The parts above rest the
ball over `a`'s plane: the walk that tells `a`'s region from the edge,
the feet's drop onto `a`, and the arc where the foot jumps all lie in
it. A held edge on a curved `a` has no such plane. The first curved `a`
taken is the one that keeps the band straight: a drum, a cylinder whose
axis runs along the edge with the solid inside it, beside a plane `b`.
The rule is the rolling-ball definition of the parts above [2], the
ball touching `b` and resting on the nearest point of `a`'s region.

- **The band.** `a`'s offset is the coaxial cylinder the radius inside
  the drum, and `b`'s the plane the radius inside: they meet in a line
  along the edge, so the band is a cylinder, as with the two the other
  way round (the part "Hold edge, curved faces and general held edges").
- **The ball off the band.** Its centre stays on `b`'s offset, in the
  plane square to the edge through the band's centre, and moves along
  that offset toward the drum until it stands the radius from its seat,
  or leaves the drum (the seat is then not reached, and the request is
  not held). The ball's arc runs from its contact on `b` to its foot, as
  above.
- **The region.** A point of the drum lies on `a` where the walk to it
  from the edge, round the axis at its station along the edge, crosses
  the held edges an even number of times; a drop onto `a` is along the
  drum's radius. From inside the drum the nearest point of its surface
  is the drop along the radius, and the distance grows away from it both
  ways, so where that point lies off `a` the nearest point of the region
  lies on its edges.
- **Fitted held edges.** Where two curved faces meet (a bore into the
  drum) the edge's curve is fitted, off the drum by up to the edge's own
  tolerance. A held edge on the drum is one whose curve lies on it within
  that tolerance, and it is read projected onto the drum along its radii,
  with its derivatives carried through the projection. The feet then lie
  on `a`, and where the band's contact crosses the edge it is the foot,
  so the band and the piece share that ball's arc exactly. Read raw, the
  nearest point slides along the edge by the fit's slope times the
  radius (1.2e-5 on the bore below) and the pieces part there. Where a
  fitted edge stands nearer the band's centre than the radius, by its
  fit, the ball there is the band's.
- **Not held on the drum**, the request going on to trim through: a foot
  on a vertex, a foot jumping between edges (its arc lies in `a`'s
  plane), a circle across the drum (it is read as a seat by neither
  rule), a held stretch reaching an end face, a leaning end face (it cuts
  the drum in an ellipse), a cylinder for `b`, and a drum with the solid
  outside it. A cone beside the edge, whose offset meets `a`'s in a
  conic, is the part "Hold edge, beside a cone".

**What is built.** The parts above with `a` a drum and `b` a plane, the
end faces square to the edge, every edge of the drum within reach a
ruling or any curve on it but a circle, the ball resting on the band and
on held edges only, each held stretch short of the band's ends. The
tool's edges across `a` at the ends are arcs about the drum's axis, its
face on `a` the drum, and the drum's bulge between the edge and each foot
is counted in the box it can take up. The tool, its proofs and the
options are those of the parts above.

**Oracle** (`tests/fillet/hold_edge_on_drum.rs`). Independent of the
construction. Every centre lies on `b`'s offset, the plane `z = -r`, so
over a point of it at distance `s` from the path of the centres the
balls' upper envelope stands at `z = -r + sqrt(r^2 - s^2)`, from the
nearest centre. The cut is the solid between that envelope and the top
of the solid (the top over `y >= 0`, the drum's front over `y < 0`),
less the bore, over the strip from the path out to the feet, the
normals' strip stretched by `1 + s y'' / L^3`. The centre at `x` is
found by bisection along the offset until the exact rim (the circle of
the bore on the drum, by its own formula, nearest point by Newton) stands
`r` off; the path's slope is `-(c - f).x / (c - f).y` at the foot `f`,
and `y''` its central difference. The band's sections are the closed
form of the part "Hold edge, curved faces and general held edges"; the
held stretch is integrated by Gauss-Legendre on 24 and 48 points in `x`
and `s`, split at the bore's middle and where the top of the solid turns,
the bound their difference. Self-checks: the sampled band section matches
its closed form to 1e-12, and the two halves of the held stretch match
to 1e-10 (the part is symmetric).

| case (r 4) | cut away (built) | reference | error | bound | worst G1 | rim off its curve |
|---|---|---|---|---|---|---|
| part 30 long, front a drum r 10 about `(y, z) = (8, -6)`, a bore r 2 along `y` about `(x, z) = (15, -4.5)`, held from `x = 14.2007` to `15.7993` | 31.532301962 | 31.532301965 | 3.2e-9 | 3.2e-12 | 4.8e-7 rad | 2.0e-7 |

- The result is valid and closed, the fitted piece meets the band, the
  top and the drum within 1e-5 rad of tangent, and the rim is kept over
  every foot, within its fit (2.0e-7) of the exact circle on the drum.
- With hold edge and trim through off it is refused naming hold edge.
- A bore whose rim the balls rest on up to an end face, the same part
  between ends leaning to `x = 0.3 z` and `x = 30 + 0.3 z`, and a slot
  across the drum whose sides cut it in circles give the same as hold
  edge off.

**Hold edge, a round whose chain turns (#1237).** The parts above hold a
round of a straight edge, or of edges along one line; the part "Hold
edge, chains that turn" lets the held edges turn, not the round. A round
of a tangent chain that turns (a line, an arc and a line) whose contact
runs past a sharp edge of `a` beside one of its lines was not held. The
rule is the rolling-ball definition of the parts above [2]: along the
whole chain the ball touches `b` and rests on the nearest point of `a`'s
region.

- **The first case.** The chain lies in `a`'s plane (a top), the arc's
  axis square to it, and `b` is the wall below the chain: a plane square
  to `a` along each line and, about the arc, a cylinder on the arc's
  axis, so the walls meet the cylinder tangentially at the joins. The
  held edges lie on `a`, and every held stretch lies on one line, short
  of both its ends.
- **Past the join.** Where the line meets the arc the ball is the band's.
  A turn about the arc's axis carries `a`'s plane and the wall's cylinder
  onto themselves, so the band's ball at the join, turned, stays tangent
  to both: the round over the arc is the torus its section sweeps about
  the axis, exactly, and over the other line the band's cylinder. Each
  shares the band's section with the next at the join, and the walls are
  tangent there, so the pieces meet G1.
- **Construction.** The held line is read as a straight round, its end
  at the arc left open; the tool goes on round the torus and along the
  other line's band to that line's end face, one closed tool, cut as in
  the parts above. The box the band past the join takes up, station by
  station, must meet no face of the solid but the band's own, its end
  face and the held line's faces, and no edge of theirs but the chain's
  and those between them.
- **Not held**, the request going on to trim through, as with hold edge
  off: a held stretch over the arc (the round there is not a torus); held
  stretches beside both lines (the band past either join passes the
  other's rim); a held stretch reaching the join or the held line's end
  face; an end face of either line that leans from square; held edges on
  the wall rather than on `a`; a convex corner whose radius is no more
  than twice the round's (the section would sweep a torus that is not a
  ring); and any other chain, as before.

**What is built.** A round of a line, an arc and a line, tangent at both
joins, between a plane `a` holding the chain and a wall square to it
(planes along the lines, a cylinder on the arc's axis about the arc),
either way round: the solid inside the arc's cylinder (a convex corner)
or outside it (a concave one). The end faces stand square to the lines.
The held line is read as the parts above read a straight round; past
its join the round is the band's torus and cylinder, exact.

**Oracle** (`tests/fillet/hold_edge_turning.rs`). Independent of the
construction. Along the held line the reference is the definition
sampled, as in `tests/fillet/hold_edge.rs`: the ball's centre stands `r` behind
the front, at depth `sqrt(r^2 - h^2)`, `h` the distance from its contact
to the pocket's rim; the cut is integrated by Gauss-Legendre on 24 and
48 points, split at the seat changes, the bound their difference. Round
the arc the band's section, of area `r^2 (1 - pi/4)` with its centroid
`r (10 - 3 pi) / (12 - 3 pi)` from each face, sweeps a quarter turn
about the axis, and Pappus gives its volume; along the other line it is
that area times the line's length. Self-check: the area and centroid
match the section integrated directly to 1e-12. The reading matches the
closed form on the plain chain to 6e-13.

| case (r 4, pocket r 5 sunk 8, arc r 12) | cut away (built) | reference | error | bound | worst G1 | rim off its circle |
|---|---|---|---|---|---|---|
| convex turn, pocket at `(15, 7)` beside the first line | 190.683536495 | 190.683536364 | 1.3e-7 | 6.5e-9 | 1.7e-6 rad | 2.7e-15 |
| convex turn, pocket at `(33, 18)` beside the second line | 190.683536495 | 190.683536364 | 1.3e-7 | 6.5e-9 | 1.7e-6 rad | 3.6e-15 |
| concave turn, pocket at `(15, 7)` | 220.923250583 | 220.923250452 | 1.3e-7 | 6.5e-9 | 1.7e-6 rad | 2.7e-15 |

The volume tolerance is 1e-6 plus the bound: the fitted piece over the
rim stands within its fit's chordal tolerance of the balls' envelope.

- Each result is valid and closed, every round face meets its
  neighbours, the top and the wall within 1e-5 rad of tangent, the rim
  is kept over the held stretch, and every edge of the chain is rounded.
- With hold edge and trim through off it is refused naming hold edge.
- A pocket beside the arc, pockets beside both lines, a held stretch
  reaching the join or the held line's end face, a leaning end face, a
  hole through the wall within the band's contact on it, and a convex
  corner of radius 6 give the same as hold edge off.

**Hold edge, a shallow pocket (#1237).** The parts above build the tool
only where nothing but the faces they count stands within the box it can
take up. That box runs down to the balls' centres, so a pocket whose
floor lies above them was not held, though the region cut away at its
corners dips well short of the floor: on the pocket of the part "Hold
edge, two edges at once", 0.43 below the top at its front left corner.
The rolling-ball papers [2] define the round by the balls alone; a face
the region cut away never meets does not change it.

- **A floor in the box (decision).** A plane facing as `a` does, wholly
  behind `a`'s plane by more than the box's margin, may stand in the box
  with its edges on the faces counted. Once the tool is built, it must
  stand more than that margin from each such floor, and a vertex of the
  floor must lie outside it. Then the cut is the one the deep pocket
  gives.
- **A floor the cut reaches (decision).** Where the tool meets the floor,
  the ball would rest on it too, a seat these parts do not read. The
  round is not held and the request goes on to trim through, as with
  hold edge off.

**What is built.** The parts above, with such floors in the box. Nothing
else changes: the walls still trim the round at each jump, and the cut
takes the tool's volume within the solid.

**Oracle** (`tests/fillet/hold_edge_shallow_pocket.rs`). The definition sampled
as in the part "Hold edge, two edges at once", the solid now the block
less the pocket with its floor: each column of the cut is counted as far
behind the front as the solid runs at its depth, and the columns are
split where the floor stands. Self-check: the cut's depth at each of the
pocket's front corners, read from the same definition, stands short of
the floor.

| case (r 4, block 30 long) | cut away (built) | reference | error | bound | worst G1 |
|---|---|---|---|---|---|
| pocket `(10, 2)`, `(20, 2.6)`, `(21.5, 10)`, `(8.5, 10)` sunk 1, two jumps | 92.927741790 | 92.927741752 | 3.8e-8 | 3.1e-7 | 3.2e-6 rad |
| pocket r 5 about `(15, 7)` sunk 0.3, no jump | 96.443822407 | 96.443822276 | 1.3e-7 | 1.4e-11 | 1.7e-6 rad |

The volume tolerance is 1e-6 plus the bound, as in the parts above.

- Each result is valid and closed and holds the round in its history.
  On the slanted pocket it holds one sphere patch per jump, and each rim
  is kept on its line within 1e-9 from its first foot to its last.
- The cut dips 0.43 and 0.18 below the top at the slanted pocket's front
  corners. Sunk 0.3, that pocket's floor is reached, so it is not held:
  with trim through on the result is the one hold edge off gives, and
  with trim through off it is refused by name.
- With hold edge and trim through off, the shallow pocket is refused
  naming hold edge.

**Hold edge, beside a cone (#1237).** The parts above keep the band's
centres on a line along the edge. A cone `b` the edge is a ruling of
breaks that: its tangent plane is the same all along the ruling, but its
offset curves away from it, and the offset meets `a`'s plane in a conic.
The first case taken is a plane `a` and a cone `b` with the solid inside
it. The rule is the rolling-ball definition of the parts above [2]: the
ball touches the cone and rests on the nearest point of `a`'s region.

- **The band.** The offset of a cone the solid lies inside is the cone
  of the same half angle about the same axis, its apex moved on along
  the axis by the radius over the half angle's sine. The band's ball at
  a station along the edge has its centre where that offset and `a`'s
  offset meet in the plane square to the edge there, the point nearer
  the edge. The centres run on the conic; the ball's arc runs from its
  contact on the cone to its touch on `a`, square to the conic.
- **The band is fitted (decision).** A ball of fixed radius swept along a
  conic is none of the exact surfaces, so the band is fitted through its
  sections like the pieces off it, within the same tolerance.
- **The ball off the band.** Its centre stays on the cone's offset and
  turns about the cone's axis, on the circle through the band's centre,
  toward `a`, until it first stands the radius from its seat. The first
  seat is the one the ball meets (decision): round the axis the circle
  can pass a held edge and come over the far side of a pocket before it
  reaches `a`'s plane, so the circle is read in 64 steps and the first
  step that reaches a seat is solved.
- **Where the seat changes.** The band and the piece off it share the
  ball's arc there, in the plane square to the conic, not to the edge,
  and the end pieces' sections turn from the end face's plane to that
  plane. Past an end face the centres run on as they are and the end
  face's plane cuts the band (amendment "M5f").
- **Not held beside a cone**, the request going on to trim through as
  with hold edge off: an end face leaning from square to the edge, a
  held stretch reaching an end face, a foot on a vertex, a foot jumping
  between edges, a cone with the solid outside it, a cone for `a`, and a
  chain that turns. Each is a further case with its own oracle.

**What is built.** A straight edge between a plane `a` and a cone `b` the
edge is a ruling of, the solid inside the cone, the end faces square to
the edge, every edge of `a` within reach any curve in its plane, the ball
resting on the band and on held edges only, each held stretch short of
the band's ends. The tool's edges across the cone at the ends are curves
on the cone in the end planes, interpolated through 65 points of the
cone's rulings there; the cone's bulge between the edge and the contact
is counted in the box the tool can take up. The tool, its proofs and the
options are those of the parts above.

**Oracle** (`tests/fillet/hold_edge_beside_cone.rs`). Independent of the
construction. A ball's centre is found in the plane `x` along the edge:
on the offset cone's section by that plane, walked down from under the
edge (the offset's ruling parallel to it) to the first point the radius
from its seat, the top or the pocket's rim by its own formula, by
bisection. The volume cut away is the divergence theorem about the
cone's apex: the top and the cone both pass through it, so they count
nothing, and the volume is a third of the round's flux
`(p - apex) . n` plus that of the two end planes, each its distance from
the apex times the area the cut takes from it. The round is the balls'
arcs, each station's derivative a fourth-order central difference; each
end area is Green's theorem round the top, the arc cut by the plane and
the cone. Gauss-Legendre on 24 and 48 points, the stations split where
the seat changes; the bound is their difference. Self-checks: on the part
with no pocket the reference matches the plain round the engine builds
its own way to 6.2e-6, and at the seat changes the two seats' balls
coincide to 1e-9.

| case (r 4, part 30 long) | cut away (built) | reference | error | bound | worst G1 | rim off its circle |
|---|---|---|---|---|---|---|
| front the cone with apex `(-40, 0, 0)`, slope 0.25, axis leaning toward `(0, 0.8, -0.6)`; pocket r 5 about `(15, 6.5)` sunk 8, held from `x = 12.383627` to `17.572393` | 25.997700577 | 25.997700650 | 7.3e-8 | 9.8e-12 | 1.7e-6 rad | 2.7e-15 |

The volume tolerance is 1e-6 plus the bound, as in the parts above. The
tests are in the default tier but the leaning ends' (about 15 s, trim
through built twice), which is in the heavy one.

- The result is valid and closed and holds the round in its history;
  its three fitted pieces meet each other, the cone and the top within
  1e-5 rad of tangent, and the rim is kept over every foot.
- With hold edge and trim through off it is refused naming hold edge.
- A pocket the balls rest on up to an end face, the same part between
  ends leaning to `x = 0.3 z`, a square pocket the foot jumps across, a
  pocket whose front notch puts the foot on a vertex, and a cone with the
  solid outside it give the same as hold edge off.

### Amendment: largest-size readings confirmed by the build (#1173)

Apps clamp a size slider with `largest_fillet_radius`,
`largest_fillet_radius_all`, `largest_fillet_distances` and
`largest_chamfer_distance`, and show the limit before the user tries a
size. Until now each read only the seat: where a contact first leaves
its face. §3.5 had them become the predicates' exact boundary, but the
predicates are not all the refusals. Below the seat a request can be
refused by a corner that does not close, a bevel reaching a concave
floor, an overflow the engine does not build, or a result failing its
check. Above it a request can build: a bevel rolls over a convex far
side as a notch (amendment "M5b"), and a contact can run off a face
between the stations the check reads. So the reading offered sizes the
call refused, and hid sizes it built.

**Rule.** A reading answers what its blend call does.

1. **The seat starts the search.** The closed-form seat reading stays,
   unchanged, and gives the first size probed. Where the seat is not read
   (a marched chamfer's crease, a walk whose side depends on the size),
   the search starts from the bound asked.
2. **The build confirms it.** The call the request makes, with the same
   options, is asked on a copy of the model: at the start, then a
   relative `LIMIT_TOLERANCE` (1e-4) past it if that built, then doubling
   up or halving down until one size builds and one is refused, then
   bisecting between the largest size that built and the smallest refused
   until they are within the tolerance. The answer is the size that
   built. The probes are `fillet_edges_corner` with the corner asked,
   `fillet_edge_distances` with the section asked, and
   `chamfer_edges_cornered` with the corner asked: the public calls
   themselves, so no refusal is left out.
3. **A range that is not one interval is reported, not hidden.**
   `LIMIT_SAMPLES` (3) sizes evenly below the answer, and as many spread
   geometrically from its refusal to the bound, are probed too. A refusal
   below moves the answer down to the boundary under that refusal. A
   build above is reported. Either way the answer is where the sizes that
   build first break, with the size that builds again beside it.
4. **The cost has a cap.** At most `LIMIT_PROBES` (64) builds. A bracket
   and bisection from any start in a range of a billion take about 45.
   Where the seat is the limit the reading takes `2 + 2 · LIMIT_SAMPLES`
   builds (8); where it is bisected from a factor of two, about 14 more.
   The cap keeps a reading's cost bounded on a seat the bracket does not
   find. If it stops the search, the answer is still a size that built,
   and the report's refused size shows the wider gap.

**API.** The four readings keep their signatures and change their
contract: each answers the confirmed size, `None` where nothing above the
confusion distance builds. Beside them, `blend_limit` takes a
`BlendSizing` (rounds with their `FilletCorner`, an asymmetric round
with its `RoundProfile`, a chamfer with its `ChamferCorner`) and returns
a `BlendLimit`: the size, the smallest size refused, a size found
building again, the seat reading and the probe count.

- The readings change in place rather than gaining `_exact` twins. An app
  clamping a slider needs the number that builds, and four seat-only
  readings left beside exact ones would be the wrong call for every
  caller.
- The report is one function, not four `_report` variants. Its request
  enum is `#[non_exhaustive]`, so a request of several bevels (a chamfer
  reading over many edges) joins as a variant without breaking callers.
  It is also the only place the call's options reach the probes.
- Errors: a usable bound and distances are still checked first. A seat
  the reading refuses (a seam, a seat no measure fits) no longer ends the
  reading: the search runs from the bound, and the seat's refusal is
  returned only where no size builds.

No reading is kept from one call to the next. A `Model` carries no
revision, so a kept answer cannot tell that its solid changed. An app
reads once per selection.

**What the search found.** Pinned in `tests/fillet/exact_limits.rs`:

- A 2 mm plate's edge bevels as a notch until its setbacks cross on the
  end faces. That happens where the bevel's plane passes the plate's far
  bottom edge, at 22 for the symmetric bevel and 20/3 + 2 for a scale of
  3 along the top and 1 down the side. `tests/fillet/largest.rs` pinned the
  seat's 2 for both. Those tests now pin the new answers, since the notch
  is what the call builds.
- The cone rim's round fails to build within 2e-4 of the exact seat
  (3.6178 against 3.6180). `tests/fillet/largest.rs` had stepped under it by
  hand; the reading now answers it.
- Three rounds at a 2 mm plate's corner, radius 2, made the one-boolean
  fallback recurse without end. The polytope it rounds handed its own
  rounds to a polytope again, the same one. A polytope's rounds are no
  longer handed on. Those rounds now build up to the seat.

**Oracles** (`tests/fillet/exact_limits.rs`). For every case the answer builds
valid a tolerance under it and is refused a tolerance over it. The cases
are boxes square and oblique (one edge, all edges, a chamfer), a drum's
rims, a bore's rim, a cone's rim, the corpus's L and U channels and
stepped block, a chopped cube's corner, and a boss's foot. At least one
case per refusal:

- setback: the plate's edge rounds to its 2 mm;
- a corner: the plate's rolling corner, refused below the setback; and
  the chopped cube's corner, stopped at 2.366, short of what any of its
  edges rounds to alone;
- a concave floor: the step's riser top bevels to its 10 mm height;
- self-intersection: the plate's bevel at 22 and 20/3 + 2, as above;
- validity: both rims of a drum 3 high, to 1.5, where the bands meet;
- overflow: the foot of a boss of radius 2 standing 2 from the block's
  edge rounds to 2, where its contact runs over that edge.

**Cost** (`tools/ogeom-bench`, one thread, release):

- `limit_box_all`: all twelve edges of a 10 mm box, where the seat is
  the limit. 131 ms for 8 builds, against 17 ms for the one build of
  `fillet_box_all`.
- `limit_drum_rim`: a drum's rim. The round meets the cap's axis below
  the seat, so the limit is bisected: 56 ms for 21 builds.

The test profile is optimised less. There the cases above take 20 to
400 ms on planes and 0.1 to 4 s on curved faces.

### Amendment: mixed rolling corners on curved faces (#1145)

Amendment "rolling corners on curved faces" left a vertex mixing convex
and concave rounds refused by name wherever a face there is curved: a
D-shaped boss's foot with its uprights, a D-shaped pocket's rim with its
uprights. Mainstream CAD closes these corners with the ball, as it does
between planes.

**What the ball does there.** Take the D-shaped boss: at a foot corner
the upright's round is convex, the foot's two rounds (along the chord's
plane and round the boss's cylinder) concave, all of radius `r`. The
upright's edge is a line square to the plate, and its faces (the chord's
plane and the cylinder) are ruled along it, so its band is a cylinder of
radius `r` about an axis square to the plate.

- The ball touching the plate and that band has its centre `r` above
  the plate and `2 r` from the band's axis: the torus of amendment
  "rolling corners", major radius `2 r`, minor `r`.
- It meets the chord's foot band where the centre circle touches that
  band's centre line, on the meridian square to the chord's plane.
- It meets the cylinder's foot band (a torus about the boss's axis) where
  the two centre circles touch. The band's axis stands `R - r` from the
  boss's (`R` the boss's radius), so the circle of radius `2 r` about it
  touches the circle of radius `R + r` about the boss's axis from inside,
  on the meridian through both axes. Where centre curves touch, the two
  sweeps share the ball's circle there, so the joint is G1.
- The corner face thus spans more than a quarter turn of the torus
  (`π/2 + asin(r / (R - r))` on the half disc), but it is still the ball's
  sweep, and every new face is a plane, a cylinder or a torus.

**How it is built.** That torus is exactly the round of the upright
band's foot on the plate: a concave edge between the band (a convex
cylinder of radius `r`) and the plate, rounded `r`. And the foot's other
two rounds run on tangent into it: the band's foot arc is tangent to
each of their edges where the band touches the face beside it. So the
lone bands are built first, then the rest of the request as tangent
chains through each lone band's foot. Between planes the same order
gives the torus of amendment "rolling corners", which the engine still
builds there directly.

**Rule.** With `FilletCorner::Rolling`, where a vertex mixing convex and
concave rounds touches a curved face:

- it must join three edges, all three in the request (the lone round
  and the two of the other sense);
- the face across from the lone round (the cap) is a plane;
- the lone round's edge is a line square to the cap;
- each face beside it is a plane containing its direction or a cylinder
  whose axis is parallel to it.

Then the lone bands go first, with every round reached from them
through vertices of one sense (whose corners are the default's: a D
boss's top loop with its uprights closes on spheres), and the rest
after, each lone band's foot on its cap added to the second pass. Any
other mixed vertex on a curved face is refused by name, naming the
vertex and the condition that fails, as is a round meeting a lone round
that is itself reached from another lone band first. The order of the
edges changes nothing: both passes are order independent. `Setback`
still refuses these corners.

Not built: a lone round whose edge is an arc or a line not square to the
cap (the sweep round its end is then a canal surface on an ellipse, not
analytic), and a lone round beside a cone.

**Oracle** (`tests/fillet/rolling_curved.rs`), sound in three orders, no patch
face, every edge between two curved faces G1 within 1e-6 rad, volume
within 1e-6:

- At `t` from the plate within the foot round, the boss's section is the
  rounded D (the D with each corner rounded `r` in plan) grown by the
  round's offset `w = r - sqrt(r² - (r - t)²)`, since the torus's section
  there is the circle of radius `r + w` about the band's axis. The rounded
  D is convex, so by Steiner's formula its area grows by `P w + π w²`.
  With `∫w dt = r²(1 - π/4)` and `∫w² dt = r³(5/3 - π/2)`, the D boss
  (radius 4, 6 high, on a 20 × 20 × 4 plate, `r = 1`) comes to
  `1600 + 6 A + P r²(1 - π/4) + π r³(5/3 - π/2)`, with `A` and `P` the
  rounded D's area and perimeter in closed form.
- With the top loop too, the top's sphere corners shrink the section the
  same way: less `P r²(1 - π/4) - π r³(5/3 - π/2)`.
- The D pocket (radius 5, 5 deep in a 30 × 30 × 10 block) with its rim
  and uprights: the void's section grows the same way within the rim
  round, `9000 - 5 A - P r²(1 - π/4) - π r³(5/3 - π/2)`.
- The foot line and one upright without the foot arc: refused by name,
  naming the vertex ("beside an edge left sharp").

### Amendment: a rim's bevel stops at a concave floor (#1145)

Amendment "a bevel stops at a concave floor" read straight edges between
planes only. A rim's bevel running down a curved wall past a concave
foot still went to M5b's tools and cut a groove into the floor: a boss
on a plate, its top rim chamfered farther down the wall than the wall is
high.

**Rule.** The same rule, on a rim's seat. A convex rim bevel (a planar
cap and a coaxial cylinder, cone or sphere wall) is refused by name,
naming its spec, where a concave edge bounding its wall or its cap has a
point strictly inside that leg's strip, within the rim's turn:

- on a cylinder or cone wall, the strip between the rim's plane and the
  contact's depth along the axis (the leg read along the wall's ruling);
- on a sphere wall, between the rim's latitude and the contact's (the
  leg read along the great circle);
- on the cap, between the rim's circle and the contact's.

The wall's outer ring is read, and on a wall in one piece round its axis
any ring of circles about the axis (its foot has a ring of its own). A
ring standing within a face is a feature the bevel reaches under, the
non-local case of amendment "M5a", as before. A leg that reaches the
concave edge exactly builds. A convex far side still rolls over (M5b): a
drum's rim chamfered past its short wall is a notch.

**Oracle** (`tests/fillet/curved_chamfer.rs`): a boss of radius 6, 1 high, on a
plate, its top rim chamfered 1.5 is refused by name; at 0.8 it builds
the boss less the bevel's triangle turned about the axis by Pappus,
within 1e-6; with 1 on the wall exactly it builds to its Pappus volume.
A dome (a ball of radius 5 standing out of a block, cut flat at 4.5)
chamfered 0.5 across the top and 4 down the sphere, past its foot on the
block, is refused by name; symmetric at 1 it builds, sound. The
quarter-disc block on a slab now refuses its rim alone as well as its
side.

### Amendment: largest-size readings for laws (#1175)

An app editing a variable round's law (its start radius, its end radius,
an interior point, or the whole law at once) needs the same limit a
constant round gets: the largest value that builds. The amendment above
gives that for one size. A law has several values, and only one is free
at a time.

**Rule.** The law reading is the constant reading with the free value as
the size. Everything else in the amendment above holds: the contract
(the size builds, a relative `LIMIT_TOLERANCE` above it is refused), the
search, the cap, and the report of a range that is not one interval.

1. **What is free.** One value of the law, the rest held as given: its
   first point, its last, or the point at an index (a linear law's points
   are its start and its end). Or the scale `k` of the whole law, every
   value times `k`. A two-distance round frees one value of either law,
   or the scale of both.
2. **The probe is the whole call.** Each size is built under the whole
   law so set: `fillet_edges_variable`, `fillet_edge_variable` or
   `fillet_edge_distances_variable`. The law is interpolated smoothly
   between its points, so the free value moves the radius along the whole
   stretch either side of it, and on a curved seat the march checks the
   chain everywhere. Building the whole call covers that; a reading of
   the free station alone would not.
3. **The seat is read along the chain.** The walks the constant seat
   reads, at both ends of the edge and every sixteenth between, give each
   station's reach: how far its contact can go before it leaves the face.
   The seat is the largest size at which the law's measure at every
   station stays within reach, bisected on the law itself without
   building. The ends are read too, since a linear law's free end is
   bound at the end. On a chain of several edges, where the stations'
   places along the chain are not read, the constant round's seat is held
   at every sixteenth of the chain.
4. **A closed chain's start is its end.** On a closed chain a law with a
   point at fraction 0 and one at fraction 1 states one point twice, and
   the build refuses the two apart. Freeing either moves both.

**API.** `BlendSizing` gains three variants, so `blend_limit` reads laws
and returns the same `BlendLimit`: `RoundLaw` (a chain, a law and a
`LawSize`), `RoundLinear` (one edge, start, end and a `LawSize`) and
`DistanceLaws` (an edge, a face, two laws, the section and a
`DistanceLawSize`). `LawSize` is `At(LawStation)` or `Scale`;
`DistanceLawSize` is `OnFace(LawStation)`, `OnOther(LawStation)` or
`Scale`; `LawStation` is `Start`, `End` or `Point(index)`. Three thin
readings return the size alone: `largest_law_radius` (a point),
`largest_law_scale` and `largest_law_distances`.

- Variants rather than a second report function. `BlendSizing` is
  `#[non_exhaustive]`, so the variants break no caller, and the search,
  the report and the cap stay in one place.
- One `LawStation` for every law, rather than start and end arguments:
  a law of points has as many values as points, and a linear law is the
  two-point case of it.
- `fillet_edge_variable` has its own variant. It is its own call, which
  falls back to the linear round, so a reading of it probes that call.
- A station the law lacks is refused before any build, and so is a law
  that states no usable radius at the bound.

**What the search found.** `fillet_edge_distances_variable` checks its
contacts at the interior sixteenths of the edge only, leaving the ends
to a face that may overhang the corner. On a cap whose depth at the
edge's end is 6, a distance law along the cap freed at that end builds,
valid, up to 6.2: where the contact at the last interior station, 15/16
of the way, leaves the cap. The reading answers 6.2, since that is what
the call builds. The round radius law on the same edge is refused at 6.
That check is the engine's; this amendment does not change it.

**Oracles** (`tests/fillet/law_limits.rs`). Each answer builds valid a tolerance
under it, is refused a tolerance over it, and stands at the closed form:

- a linear law on a straight edge between planes, the end radius free,
  on a cap whose depth runs from 4 to 6 along the edge: the depth at the
  edge's end, through `fillet_edges_variable` and `fillet_edge_variable`;
- a law of three points over a cap notched to a depth of 2 under its
  middle, the middle point free: 2, and the same for a distance law
  along the cap;
- a drum's top rim, 3 high, under a closed law whose start and end are
  one point, the start free: 3, the wall's height;
- a law of 0.5 on a 2 mm plate's edge, scaled: 4, the constant round's
  limit over 0.5; two constant distance laws of 3 and 1 scale to the
  constant pair's limit.

Every case's seat is the limit, so each reading takes 8 builds.

### Amendment: a concave band ends against its end face (#1145)

A concave straight crease between planes whose ends meet a curved wall
at a sharp corner was refused: a D pocket's floor line rounded alone,
its band ending at each end against the pocket's cylinder. The arcs
alone and every rim edge alone already built. Amendment "M5e" ends a
convex crease's band flush on the face it meets at a free end, whatever
that face's surface; nothing ended a concave one.

**Survey.** The practice already recorded for free ends (amendment
"M5e": the end face extended out to the fillet surface; section 13,
question 8: a contact that runs off its face onto the face the crease
ends at ends there) is the same for both senses in mainstream CAD's
public documentation: a fillet whose end meets a face left unrounded at
a sharp corner runs on along its spine and that face trims it. No source
caps a concave fillet in a plane square to its edge, or stops it at its
contact's end, where the wall is curved.

**Rule.** Where every asked edge is a straight concave crease between
planes, no two meeting or sharing a face, and each end meets exactly one
face past the crease's own (a wall across its way, or the solid's side
it runs out to), each fill runs on a few radii past both ends and the
end face's surface, carried on past the face, trims it, the crease's
side kept (`engine/meeting.rs`, `concave_ends`). The fill is the void's
spandrel of the crease: the wedge of its faces' planes, turned to the
void, less that wedge rounded. Its contacts must seat on both faces
between the ends; a contact running off its face past the end face is
the end face's to trim. The fill must meet the void in one piece. The
band meets the end face along their intersection, a sharp edge, as it
does where the wall is a plane.

**Crossing bands.** Concave creases meeting at a vertex of three edges
whose third is left sharp, across a turn convex in the void on the face
they share (a pocket floor's corner, its upright not asked), are each
rounded as they are alone, and the fills take their union
(`engine/alone.rs`, which did this for convex creases). This is the
crossing of amendment "rolling corners on curved faces" (a square
pocket's floor) where a band is a torus: the D pocket's line band
crosses its arc's torus band along their intersection. `Rolling` and
`Setback` agree there, as the rounds at the vertex share their sense.

**Oracle** (`tests/fillet/rolling_curved.rs`), sound, alike in three orders and
under `Setback`, no patch face:

- The D pocket (radius 5 on its chord, 5 deep in a 30 × 30 × 10 block),
  its floor line rounded 1 alone: at `s` in from the chord the fill's
  section is `h(s) = 1 - sqrt(2s - s²)` high and runs across the D,
  `2 sqrt(25 - s²)` long, integrated after `s = u²` (2e-16 relative).
- Its whole floor loop, the line and the arc: the line's fill, plus the
  arc's half torus fill by Pappus (`π (5 - x̄) (1 - π/4)`, `x̄` the
  section's centroid from the wall), less what both fill at each corner:
  in `(s, t)`, `t` in from the cylinder, both fill up to `h(max(s, t))`
  over the plan's area element `(5 - t) / sqrt((5 - t)² - s²)` (2e-16
  relative).

### Amendment: a marched seat's bevel stops at a concave floor (#1145)

Amendments "a bevel stops at a concave floor" and "a rim's bevel stops
at a concave floor" read straight edges between planes and rims. A
crease on a marched seat (a straight edge between a plane and a
cylinder along it, a spline's crease along its wall) still went to M5b's
tools: a step whose riser is a cylinder, its top edge chamfered past the
riser's foot, cut a groove into the ledge.

**Rule.** The same rule, on a marched seat. A convex bevel there is
refused by name, naming its spec, where a concave edge bounding either
face's outer ring has a point strictly inside that face's strip: between
the crease's ends, and in its section nearer the crease than the leg's
contact. Each leg is walked as the marched bevel walks it, along the
face's section square to the crease, read at 64 stations and along the
chords between them. A leg that runs off its face's surface (a swept
wall that ends at its face's edge) takes in the face's whole section:
the longest leg that still seats is read, and the rest of the leg is
added to its reach. A spec whose contacts do not read at all is passed
to the build, which reports it.

**Oracle** (`tests/fillet/curved_chamfer.rs`, `tests/fillet/chamfer_marched_open.rs`):
the cylinder step (an arc about (9, 3) of radius `sqrt(10)` from the
ledge at y = 4 up to the top at y = 6, 20 long) chamfered 3.5 is refused
by name, the foot being `sqrt(10) acos(3/5)`, about 2.93, down the arc;
at 2 it builds the section less the triangle to the riser's contact
`2 / sqrt(10)` round the arc and the arc's segment beyond that chord,
within 1e-6. The open spline slab with a block fused behind it, its wall
ending 2 from the crease at a concave foot, chamfered 2.5 is refused by
name; at 1.5 the rule passes it to the build.

### Amendment: rolling corners on arcs, and concave corners from the void's side (#1145)

Amendment "mixed rolling corners on curved faces" built the torus round
a lone band's end where the lone edge is a line square to the cap. What
it left was read again in this order: corners on outlines with arcs,
a lone edge not square to its cap, cones, curved caps.

**Corners on outlines with arcs.** Bosses and pockets whose outlines
mix lines and arcs that are not full circles, or are arcs alone, have
their mixed corners at the uprights. There the lone round is the upright:
a line square to the cap, its faces planes or cylinders along it. So the
existing rule already covers a line meeting an arc in a convex or a
concave bow, two arcs meeting (a lens), and reflex corners (two discs
fused into a figure eight, at its waist), on bosses and pockets. Tests
now pin each one.

One case did not build: a D pocket rounded all over. Its floor corners
join three concave rounds on the pocket's cylinder, the floor's line and
arc and the upright. The lone-band rule rounds those first, and the
engine had no route for three concave rounds meeting on a curved face,
though it closes the convex case (the boss's top) on the ball's sphere.
`Setback` refused them too, so this was a gap in the engine, not in the
rolling rule.

**Rule: concave rounds from the void's side.** Rounding a concave edge
with a ball is rounding the same edge of the void, where it is convex:
the closing of a solid is the complement of its void's opening. Where
every edge of a `fillet_edges` request is concave and the engine's own
routes decline, the request is taken from the void's side
(`engine/void_side.rs`):

- A box stands about the asked edges, `8.371 r` clear of each, and the
  solid is cut from it. What is left is the void beside the edges, where
  each asked edge is convex.
- The void's images of the edges are rounded by the engine. What that
  takes off the void is the fill, which is fused onto the solid.
- It is refused, and the request declined as before, where any of these
  holds: a fill reaches a face the box made (a band running that far
  would be the box's round, not the solid's), the void's rounds do not
  build, or the result is not one sound solid with one shell.
- Each asked edge's band faces are recorded as generated from it, so a
  later pass (the lone-band rule's second) finds them.

Named refusals of the request stand before this route is tried. Every
corner it builds has rounds of one sense, so `Setback` and `Rolling` build
the same solid. With it the D pocket's floor and uprights close on the
ball's sphere, and the pocket rounded all over rolls.

**A lone edge not square to its cap, cones, curved caps: still refused.**

- A lone round whose edge is an arc (a half cylinder lying on a plate,
  its end arcs convex over a concave foot) has a torus band. The ball
  rolling round that band's end keeps its centre a radius off the cap
  and twice the radius off the torus's centre circle. That path is a
  section of a torus, not a circle.
- A lone edge leaning to its cap (a frustum halved through its axis, its
  uprights along the cone's rulings) gives an ellipse.
- A curved cap (a rib below the top of a drum it is fused to) bends the
  path in turn.

In every one of these the sweep is a pipe of the ball's radius about a
non-circular centre curve. It is a canal surface, generally not rational
and not analytic.

**Survey.** Mainstream CAD's public documentation describes the
rolling-ball corner by the ball, rolled along each edge and round the
corner, and offers setbacks (one patch over the opening) as the other
corner type. Nothing restricts the ball's corner to analytic surfaces.
The literature agrees that a constant-radius rolling-ball blend is in
general irrational and is approximated where its spine is not a conic
[S2, S3]. So the corner these cases ask for is the fitted pipe about
the centre curve, G1 to the bands, not a patch. A setback patch would
be a different corner, so it is not substituted.

The engine cannot build that pipe in the lone-band order yet. The
second pass would round a tangent chain whose middle link is marched
(a plane against an inclined cylinder or a torus, with the two lines
beside it). The engine declines that chain from either side, and on a
leaning block it even declines some of the lone marched links alone.
Until that chain builds, these corners stay refused by name, naming the
vertex and the condition. `Rolling`'s promise that every new face is a
plane, a cylinder, a cone, a sphere or a torus holds for everything it
builds today. Admitting the fitted pipe will relax it for these corners
only.

**Oracle** (`tests/fillet/rolling_curved.rs`), in three orders, `check` clean,
no patch face, every edge between two curved faces G1 within 1e-6 rad.
At `t` within a round, the section of the boss or of the pocket's void
is the outline rounded `r` in plan, grown or shrunk by the round's
offset `w`. Steiner gives `A ± P w + π w²` for it, with `A` and `P`
computed independently in the test: each corner's circle is centred
where the two pieces' carriers, offset `r`, meet, and the area follows
by Green's theorem piece by piece (checked against the rounded D's
closed form to 1e-12). Measured relative errors:

- lens boss foot and uprights 5e-16, all round 5e-13;
- boss with an inward arc, foot and uprights 3e-16;
- lens pocket rim and uprights 2e-16, all over 2e-14;
- pocket with an inward arc, rim and uprights 2e-16;
- figure-eight boss top and waist 4e-16, figure-eight pocket floor and
  waist 7e-16;
- D pocket floor and uprights 1e-13, the same under `Setback`;
- D pocket all over 1e-13.

The half cylinder's foot, the half frustum's foot and uprights, and the
rib on the drum are refused by name. `Setback` refuses them too.

- [S2] Vilnius University, blending natural quadrics by a rational
  variable rolling ball (the general rolling-ball blend is not rational,
  so a rational one is built instead):
  https://epublications.vu.lt/object/elaba:3210101/3210101.pdf
- [S3] SINTEF, SAGA WP3, Improved blends between primitive surfaces
  (approximate fixed-radius rolling-ball blends where the spine is
  irrational):
  https://sintef.no/projectweb/computational-geometry/pro/saga/wp3-algebraic-geometry-for-cad-applications/improved-blends-between-primitive-surfaces

### Amendment: a marched band leaning into its end face (#1145)

Amendment "rolling corners on arcs" left a lone edge leaning to its cap
refused. Read again from the lone band's own round: a half frustum on a
plate, its uprights on the cone's rulings, rounded alone, was declined.
The upright is a marched seat (a plane and a cone along a ruling, the
ball's centre on a hyperbola), and its band stopped at the foot vertex:
the plate continues past it, the crease runs on into the material, and
the band caps in its section's own plane there. That plane leans off the
plate as the ruling does, so the cut would notch the plate on one side
of the ruling and leave a sliver standing on the other. A domain error
(the march reading the bounded ruling and cone past their ends) was all
that stopped it.

**Rule.** Where the engine's marched routes decline a request of
straight creases, it is tried once more with the bands carried past
their ends (`marched::carried_past_ends`):

- the crease is read on its whole line, and a cylinder or cone host on
  past its height range by two radii, a cone short of its apex (further,
  a cone's spine runs over the top of its hyperbola onto the next
  ruling);
- at an end where the crease's continuation runs into the material
  across one planar face, the band runs on until the ball's centre
  stands one and a half radii past the vertex, and its wedge is clipped
  by that face's plane, so the face trims the band and keeps all it
  holds;
- the end section must lie wholly past the face before the clip, or the
  request is declined as before;
- the wedge's face on the clipping plane is credited to the end face,
  not to the round: the band is the round's only face.

**Oracle** (`tests/fillet/leaning_end.rs`). The half frustum run on below the
plate is convex, so rounding its uprights is its opening: the balls of
radius `r` inside it, whose centres fill `E = {y ≥ 10 + r, ρ ≤ R(z) −
r / cos α}`. A point is kept where it lies within `r` of `E`, the
distance read in closed form to `E`'s plane, its cone and the two
hyperbolas where they meet. The volume taken off is integrated section
by section in polar form, 4096 rays by 8 Gauss panels (2048 rays agree
within 3e-8). Measured: relative error 1.8e-6, both orders alike to
1e-9, `Rolling` the same, `check` clean, the plate whole below its top,
the band G1 to the plane and the cone within 5.3e-4 rad along its rails
(the march holds its fit in distance, the bands' fit target of 2e-4).

**The rolling corner beside it stays refused.** With the uprights
built, the lone-band order rounds the foot chain next: the plate meeting
the cut face, the band and the cone. It builds, `check` clean, and the
volume is wrong, by 0.016 of fill at the two corners against a sampled
reference (the closing of the rounded frustum by balls clear of it and
the plate). The concave ball changes walls where its contact crosses the
band's rail, not where the creases meet: the rail leans, so at the
height of the contact it stands 0.35 from the crease's vertex. The chain
caps its straight and marched links at the vertex's section, and the
straight band's end face is left exposed beside a gap. For an upright
square to its cap the two places are one, which is why the D boss
closes. The corner here is the pipe of radius `r` about the curve `{z
= cap + r, dist(c, spine) = 2r}` between the sections where the contact
crosses each rail, with the straight and rim rounds ending on those
sections. Until that is built, the mixed vertex is refused by name as
before ("does not stand square"). The lone arc (a half cylinder lying on
a plate) and the curved cap (a rib under a drum's top) meet the same
transition and stay refused too.

### Amendment: a ball changing walls off the vertex (#1145)

Amendment "a marched band leaning into its end face" left the half
frustum's foot, rounded once its uprights are, 0.016 of fill short with
`check` clean: a wrong solid reachable in two calls. The cause is
general. Where two rounds of a request meet tangent at a vertex on one
shared face (the cap) and their other faces (the walls) meet G1 along a
seam there, the ball rolling along the chain changes walls where its
contact crosses the seam at its own height, at the radius from the cap.
The chain's rounds are joined in the section square to the chain at the
vertex, so where the crossing stands off that section they leave a gap
or a step beside the seam. An upright seam (the D boss's) crosses in the
section; a leaning one (a band's rail on the frustum's cut face, 0.35
off) or a curved one upright at its foot (an arc's torus band meeting
the end disc along a circle, 0.17 off) does not.

**Detection** (`engine::switch_over`). For each two rounds of one sense
and radius meeting tangent at a vertex on one shared face, with an edge
of their two walls at the vertex: walk the seam from the vertex to where
the ball off the walls' mean normal stands the radius from the cap (on
the material's side for convex rounds), and measure how far along the
chain that centre stands from the vertex's section. Beyond ten times
the bands' fit target the crossing is off the vertex. `fillet_edges`
and `fillet_edges_with` read this before any route, so no route joins
such a chain at the vertex: the request is built as below or refused by
name, naming the vertex and the distance.

**The pipe** (`engine::pipe_corner`, through the contour route). Where a
concave link's crossings at both its ends stand past their vertices over
its neighbours, the ball between them touches the cap and the link's
wall alone, its centre on the curve at the radius from both. The round
there is the pipe of the radius about that curve:

- each end's ball is solved again off the neighbour's own wall at the
  seam's point, so it stands the radius from the cap and from the seam
  exactly; its section is the plane square to both contacts, which is
  the neighbour's own section there;
- the centre is marched between the two sections in steps of a
  two-hundredth of the radius on the cap's and the wall's offsets, then
  64 stations are settled on it, closer toward the ends, each the ball's
  exact arc from its cap contact to its wall contact;
- the sections are fitted within half the confusion, and the fit is
  held to the bands' fit target of the ball about the centre's run
  halfway between them;
- the tool is the fill itself: the pipe, legs on the cap and on the
  link's wall bounded by the link's foot, the seams and the pipe's rails,
  a leg on each neighbour's wall past its vertex, and the two section
  planes;
- each neighbour's band (a straight round, a rim's torus) is trimmed
  back to its section and joined to the pipe there, the whole loop one
  fill.

A joined pair of wedges keeps its bands' sense (fill or cut): the flush
join had always made a cut, which no fill reached before.

**Rolling.** `Rolling`'s lone-band order now takes a lone line leaning
to its plane cap, beside planes, cylinders along it or cones it is a
ruling of: the lone bands go first, and the foot then rolls round them,
through the pipe.

**Oracle** (`tests/fillet/switch_over.rs`). Run on below the plate, the solid
is a plate under the opening `S = E ⊕ B_r` of a convex body. The free
centres are `F = {z ≥ cap + r} ∖ int D`, `D = E ⊕ B_2r`, and a point
outside `S` below `cap + r` is filled exactly where none of three holds:
its lift to `cap + r` lies outside `D`; it moved `2r − d` along the
normal from its nearest point of `E` reaches `cap + r`; it lies within
`r` of `∂D ∩ {z = cap + r}`. For `E` convex every other candidate
nearest point of `F` is farther than `r`. The fill is integrated in
polar sections, `z = cap + r s²`, the panels split where the cone's
contact stands. On an upright D (no slope) it gives the closed form
`p r²(1 − π/4) + π r³(5/3 − π/2)` within 2.9e-6. Measured on the half
frustum: fill within 2.3e-6 of the reference (3.438297, converged to
3e-8), the same in either order, `check` clean, every join G1 within
2.4e-4 rad, and `Rolling` in one request the same solid in either
order.

**Still refused, by name.** A convex chain (the half frustum's top loop
once its uprights are rounded, 0.19 off), and a link with one crossing
off and one in its vertex's section (a half cylinder lying on a plate,
its end arcs rounded: the arc band's foot hands over in the section on
the cylinder's side and 0.17 off it on the end disc's). The curved cap
(a rib under a drum's top) is declined by every route as before.

### Amendment: the pipe's other corners (#1145)

Amendment "a ball changing walls off the vertex" built the concave pipe
on a plane cap with both crossings off their vertices, and refused the
rest by name. Three more cases now build on the same pipe.

**Convex chains.** The ball stands inside the material, a radius under
the cap and off the link's wall. The half frustum's top loop, once its
uprights are rounded, crosses each band's rail 0.19 past the vertex on
the line and 0.08 on the arc, both over the band. So the line and the
arc are the links: each runs on as a pipe (a straight cylinder, a torus
piece), and the band's top round is trimmed at both ends. The pipe's
tool is the cut, with each face's outward normal turned.

Two things differ from the concave case:

- **The end's ball.** The band is fitted, so it is G1 with the plane it
  rounds only within its fit, about 5e-4 rad. The end's ball is therefore
  solved off whichever wall is not a fitted band (here the link's),
  rather than always off the neighbour's.
- **The legs and the band's march.** A section cuts the band in a curve,
  so a section's legs on a curved wall or cap are fitted through the
  exact cut, where a straight leg will not do. A band whose crease ends
  on a convex pipe's sections has its fitted guide held to a quarter of
  the crease's length past each end. Run on farther, its ball rolled
  over the band's continuation and the march stalled.

**A crossing in the vertex's section.** A half cylinder lying on a plate,
with its end arcs rounded, crosses 0.17 off its vertex on the end disc's
side and in the section on the cylinder's. The pipe ends in that section
there: its foot is the vertex, its leg on the neighbour's wall is the
seam (checked to lie in the section), and no neighbour face is needed.
The plate-to-cylinder round beside it read its contact's angle on the
drum one turn off the face's chart, where the face crosses the drum's
seam, and was refused as "touches outside its face". The angle is now
read a turn either way.

**A curved cap.** A rib fused under a drum's top, its top edges rounded,
has the concave chain where it meets the drum: two uprights (a plane
against the drum along a line), two band feet, two top arcs. Each foot
crosses 0.05 off its vertex over the arc (at radius 0.5) and in its
section on the upright's side: the same pipe, on a cylinder cap. Three
changes reach it:

- the contour route admits a pipe's chain on a curved cap;
- the ball-fit guard reads a pipe's neighbour only over the stretch it
  keeps, its reach probes held there too, since past the section the
  pipe takes the ball;
- the uprights are rounded by the ruled seat's exact prism (the ball's
  cylinder about its fixed centre line, legs on the plane and the drum,
  ended in the vertices' sections). The march held its fit in distance
  only: at 0.3 the fill was 8e-5 short and the band met the drum 3.5e-3
  rad off tangent.

`Rolling`'s lone-band order now takes a curved cap. The lone top edges
are rounded first, their feet found on the cap's surface, and the chain
then rolls round them, which is the two calls.

**Oracles** (`tests/fillet/switch_over.rs`), each independent of the kernel:

- Convex: the opening of `(E ⊕ B_R) ∩ {z ≤ top}` by balls of `r`, which
  is `C ⊕ B_r` with `C = (E ⊕ B_{R−r}) ∩ {z ≤ top − r}`, convex. Its
  nearest point to a point is `E ⊕ B_{R−r}`'s where that stands at or
  below `top − r`, and otherwise lies in the slice there. On an upright
  D it gives `p r²(1 − π/4) − π r³(5/3 − π/2)` within 3e-6.
- The half cylinder: amendment "a ball changing walls off the vertex"'s
  closing reference, on the capped cylinder `E`.
- The curved cap: the closing of drum ∪ rounded rib. A point is filled
  where it stands more than `r` from the free centres. Their nearest
  point is the drum offset's radially, the rib offset's along the rib's
  nearest point, or on the curve where the two offsets meet, sampled.
  Integrated on rays from the drum's axis, adaptive in angle and height,
  above the plate's reach. Below that, the fill is the uprights' plane
  section, whose area is read by Green's theorem, and the reference
  reproduces it within 1e-7.

| Case | Error | G1, widest | Also |
|---|---|---|---|
| half frustum, top loop (0.5) | 4.6e-6 | pipes 5.7e-4 rad; the band tops, marched on the fitted bands, 1.05e-3 | |
| half cylinder, foot (1) | 3.9e-7 | 2.8e-5 rad | |
| rib under a drum (0.5, 0.3) | 4.0e-7, 2.8e-7 | 2.8e-5 rad | `Rolling` in one request (0.5): the same solid |

Every case is `check` clean and the same in either edge order.

**Still refused, by name.** A chain whose off-vertex crossing no pipe
takes, such as the rib's chain short of one upright. There, the foot's
other end hands over in its section to an edge the request leaves sharp.

### Amendment: largest-size readings for several bevels (#1223)

Amendment "largest-size readings confirmed by the build" left
`largest_chamfer_distance_all` with the seat promise only. It confirmed
each edge alone, then read the overlap from the seats, and never built
the request as a whole. Past its answer the request often still built:
two bevels across a narrow face meet along their ridge, and a bevel
rolls over its face's far side as a notch. Where three bevels meet at a
corner the answer could be refused.

**Rule.** The reading is confirmed like the others. `BlendSizing` gains
`Chamfers { specs, corner, overflow }`: every bevel scaled by one measure, as
`largest_chamfer_distance` scales one. Its seat is the old reading made
from the seats alone: each bevel's seat, then the overlap across faces
two bevels share, corner mates not held apart. `blend_limit` starts
there and probes `chamfer_edges_overflow` with all the bevels, the
corner and the overflow options asked. `largest_chamfer_distance_all` returns that size under
`ChamferCorner::Facet`.

**What the search found** (`tests/fillet/limit_chamfers.rs`, the same under
both corners):

| Request | Seat | Confirmed | Probes |
|---|---|---|---|
| 20 x 20 x 10 box, the four top edges | 10.0 | 19.9947 | 22 |
| 20 x 20 x 2 plate, top and bottom front | 1.0 | 20.9982 | 26 |
| 20 x 4 x 20 box, the two top edges | 2.0 | 21.9983 | 25 |
| 20 x 20 x 2 plate, every edge, `Point` | 1.0 | 1.0 | 8 |

The old reading gave 9.9615, 1.0, 2.0 and 1.0. The slot's floor and the
post's corner (`tests/fillet/largest_chamfer_all.rs`) keep their closed forms,
since the request is refused just past them. A bar's narrow top keeps its
closed form as the seat, and its answer is now where the ridge's build
is refused.

### Amendment: largest-size readings under overflow options (#1221)

The readings confirmed their answer with every `Overflow` behaviour on:
`Rounds` probed `fillet_edges_corner`, `Chamfer` probed
`chamfer_edges_cornered`. A request built with some behaviours off has
another largest size, and no reading answered it.

**Rule.** The sizing carries the request's `Overflow`, and each probe
builds with it. `Chamfers` carries `overflow` and probes
`chamfer_edges_overflow`; one spec is the single bevel. A new
`RoundsOverflow { edges, overflow }` probes `fillet_edges_overflow`,
whose corners are the setback's. `Rounds` and `Chamfer` keep their fields
and their default options: a field added to them would break every caller
that builds them. The readings `largest_fillet_radius_overflow`,
`largest_chamfer_distance_overflow` and
`largest_chamfer_distance_all_overflow` take the options; with
`Overflow::default()` each answers what its plain reading does.

**What the search found** (`tests/fillet/limit_overflow.rs`). The block
40 x 30 x 15, its top front edge rounded 5, with a boss of radius 6 fused
on its top about `(20, 12)`:

- The foot round reads 8.6195 by default. With blend into round off it
  reads 1.00999, against 1.0100 by bisecting the call; the default
  reading is refused there.
- The foot bevel reads 1.0 either way, its seat, where its leg reaches
  the round's tangent line. It is refused a tolerance above, and builds
  again by 2.71, which the report gives as `builds_again`.
- A 2 mm plate's edge bevel reads 22 by default, notching over the
  front's foot. With trim through off the notch is refused and it reads
  2, the seat.

### Amendment: overflow options on the other round calls (#1222)

Amendment "overflow handling" gave the option set to `fillet_edges` (setback
corners, one radius) and to chamfers. The rolling corner, the variable
radius and the round of two distances had no options, so an app offering
them on its fillet feature had to leave them inert there.

**The survey.** The public documentation surveyed for that amendment
[P24, P25, P26, P30, P52], read in general terms:

- The overflow setting and the corner type are separate settings of one
  fillet feature. The corner type says how rounds meeting at a vertex close
  it; the overflow setting says what a round does where it reaches other
  geometry. Choosing one does not restrict the other.
- The overflow setting is offered for variable-size rounds with the same
  behaviours as for constant ones. The documentation gives no geometry for a
  smooth overflow whose size changes along the edge.
- Where a feature's behaviour is not available for a kind of round, the
  documentation says that kind takes the one construction that is
  available. For example, a round of two distances takes the setback corner
  alone.

**Rule.** Each round call takes the option set in a form ending
`_overflow`: `fillet_edges_corner_overflow`, `fillet_edges_variable_overflow`,
`fillet_edge_distances_overflow` and `blend_edges_overflow`. Each existing
call is that form with `Overflow::default()`. The order of the behaviours and
the effect of switching one off are amendment "overflow handling"'s. A
behaviour not built for a call changes nothing when it is on and refuses
nothing when it is off: there is nothing it would take. Trim through off
still refuses by name any result that changes a face other than the edges'
own and those at their ends.

- **Rolling corners.** The rolling corner is a corner type, so a rolling
  request takes the overflow options as a setback request does. Every pass
  of rounds the rolling corner makes is `fillet_edges_overflow` with the
  set. That covers a request with no vertex where rounds meet (a boss's
  foot), a request whose vertices are all of one sense, and the lone-band
  passes on a curved face. The sphere or torus that closes a mixed vertex
  between planes is trim through's construction.
- **Variable radii.** A law that holds one radius all along is the constant
  round of that radius. The papers define a constant round by the rolling
  ball [2, 3], and so does this ADR, so the law takes every behaviour of
  that round in order: narrow passage, blend into round, hold edge. Trim
  through is the variable round's own construction. A boss's foot under
  such a law now blends into the edge round it reaches, where it used to be
  refused.

  A law that varies takes trim through alone. A ball whose radius changes
  along the edge has no closing to define its fill, so neither the survey
  nor the papers settle how such a ball rolls over the round it reaches.
  Blend into round is therefore not built for it. Such a foot keeps the
  refusal it had: the round sets back across a face that does not reach
  so far.
- **Two distances.** Two equal distances of the elliptical profile are the
  circular round (as `fillet_edge_distances` builds them), so they take blend into round as that
  round does, where the edges are a boss's whole foot rim. So does a
  `blend_edges` request made only of rounds of one radius. The bevels of a
  `blend_edges` request take the chamfer's set. Two different distances, or
  a conic profile, take trim through alone: their section is no ball's.
- Hold edge and the narrow passages apply only to the rounds that pass
  through `fillet_edges_overflow` (rolling corners, and laws holding one
  radius). `fillet_edge_distances` and `blend_edges` build their rounds with
  the engine directly, as before, so for those calls these behaviours are
  not built.

**Oracle** (`tests/fillet/overflow.rs`, `tests/fillet/rolling_corner.rs`). These cases
use the block and boss of amendment "overflow handling": a foot round of
radius 3 reaching the edge round.

- The newly built rounds are a linear and a points law holding 3, two equal
  distances of 3 in `blend_edges`, and `Blend::Round(3)` in `blend_edges`.
  Each is valid and closed, its volume is the constant round's within 1e-9,
  and its fitted piece meets its neighbours within 1e-5 rad of tangent.
  Each fill matches the morphological closing reference within that
  reference's bound plus 1e-6: fill 78.026703316 against 78.026702763,
  error 5.5e-7, bound 6.2e-6, worst G1 9.7e-7 rad.
- With blend into round off, the rolling corner, the level law and the
  equal distances get trim through's refusal, as `fillet_edges_overflow`
  does. With every behaviour off they are refused naming blend into round.
  With trim through off alone they still blend.
- A varying law on the foot, and two different distances, keep their
  refusals with every behaviour on and with every behaviour off.
- A rim beside a pocket, rounded by a varying law, a level law, two
  distances and `blend_edges`, trims through by default as before. With
  trim through off it is refused by name.
- A local round of each call builds the same solid with every behaviour
  off as with every behaviour on. The rolled stairs with every behaviour off
  are the default's spheres and tori, at the exact volume.

### Amendment: readings under overflow for every round call (#1236)

Amendment "overflow options on the other round calls" gave the rolling
corner, the variable radius and the round of two distances their option
set, but their readings still probed with every behaviour on:
`RoundsOverflow` takes the setback corner only, and `RoundLaw` and
`RoundDistances` probe the plain calls. An app stopping a size drag on a
request with some behaviours off was given a size its request refuses.

**The survey.** The documentation surveyed there [P24, P25, P26, P30,
P52] keeps the overflow setting and the corner type as two settings of
one feature, and does not describe a size limit read apart from the
feature's settings. Amendment "largest-size readings confirmed by the
build" makes a reading the boundary of the call the request makes, with
the same options, so a limit is read under the request's own settings.

**Rule.** Every round call that takes `Overflow` has a sizing that probes
it under the request's options, as amendment "largest-size readings
under overflow options" did for the setback round and the bevels:

- `RoundsCornerOverflow { edges, corner, overflow }` probes
  `fillet_edges_corner_overflow`. With `FilletCorner::Setback` it is
  `RoundsOverflow`.
- `RoundLawOverflow { chain, law, size, overflow }` probes
  `fillet_edges_variable_overflow`, the law freed as `RoundLaw` frees
  it: on a closed chain a point at the start and one at the end move as
  one, so a law holding one radius stays level and takes every behaviour.
- `RoundDistancesOverflow { .., overflow }` probes
  `fillet_edge_distances_overflow`.

These are new variants: a field added to `Rounds`, `RoundLaw` or
`RoundDistances` would break every caller that builds them. With
`Overflow::default()` each probes the same build as its plain sizing, so
it reads the same size. The options decide what is built where a
contact reaches other geometry, not where it does, so the seat is the
plain sizing's. `fillet_edge_distances_variable` takes no options, so
`DistanceLaws` has no form under them and reads with every behaviour on.

**Oracle** (`tests/fillet/limit_overflow.rs`). Each reading builds under its
options, and a `LIMIT_TOLERANCE` and 1% above it are refused. With
`Overflow::default()` each `BlendLimit` equals its plain sizing's, probe
for probe.

| Case | Default | Option off | Bound |
|---|---|---|---|
| block and boss of amendment "largest-size readings under overflow options", foot round, `Rolling`, blend into round off | 8.61951 (refused off) | 1.009989 | 1.0100 by bisecting the setback call; seat 1.0 |
| same, `Linear { r, r }` with the start freed (the end with it) | 8.61938 (refused off) | 1.009973 | 1.0100, as above |
| boss of radius 5 with a pocket 0.5 square, far wall 4.8 from the axis; rim round of `k` and `0.7 k`, trim through off | 4.0, the bound | 0.193481, refused at 0.193497 | `5 - hypot(4.8, 0.25)` = 0.193494, where the top contact reaches the pocket's far corner |

### Amendment: a lone arc in one rolling request (#1216)

The half cylinder lying on a plate built its corner in two calls (the end
arcs, then the foot) but was refused in one `Rolling` request, because
the lone-band order took only a straight lone edge.

**Rule.** At a mixed vertex on a curved face, the lone round's edge may
also be a rim between its plane and a coaxial cylinder or cone (the seat
the revolved rounds read). Its band is then a torus about their axis,
and its foot runs into the cap as a straight band's does. So the lone
bands go first, and the foot then rolls round each band's foot through
the pipes, the same two passes as for a straight lone edge. Any other
curved lone edge is still refused by name.

| Case | Check |
|---|---|
| half cylinder, end arcs and foot (1), one request | the two calls' solid within 1e-9 in volume, either order, `check` clean |
| one quarter arc per end and the foot | the two calls' solid within 1e-9 |

### Amendment: marched bands hold their fit in angle (#1216)

The march held its fitted band to the ball's arcs in distance (the band
fit target, 2e-4) but not in angle. Its across fit took 17 points of each
arc and then dropped knots until the distance held, so the band's normal
at its rails stood off the ball's by 5e-4 to 1.3e-3 rad, evenly along the
band. A pipe corner's ends are solved off those bands, so its joins held
no better: 5.2e-4 rad on the half frustum's uprights, 1.1e-3 where its
top loop's bands, marched on the fitted uprights, met them.

**The fit.** An open band is fitted as before, then its normal is read
against the exact ball's at every station point, across the arc and along
the band apart. Where either tilts past 5e-5 rad, that direction is fitted
again a tenth as tight, and across with each arc sampled twice as finely,
up to 65 points, at most four fits. The grid fit's two passes take a
tolerance each (`fit_surface_grid_chordal_by`), so tightening across
leaves the rails, the fit's end rows, as they were. No distance bound is
loosened.

**The boolean.** A band so close to tangent to the face it was built
against made the boolean walk their contact along the rail, the band's
own border, and two changes keep that cheap.

- The contact walk took a step's point that crossed a surface's bound
  only by landing on the bound as the contact leaving the domain. A
  contact running along the border nicks it at nearly every step, so it
  halved down to its shortest step: 5 s a walk. A point that, held on the
  bound, is still a contact a full step on is now taken.
- The band notes to the boolean that it meets each face it was built
  against only along its rail (`ogeom_bool::note_meeting_along_edge`),
  and the general fuse reads that pair as apart. The wedge's leg on the
  face splits it along the rail, as before, where the pair already read
  apart. The note is made only where the rail lies on the face's surface
  within the fit wherever that surface reaches it, over most of the band,
  and no point of the band stands past the surface from the ball's side.

| Case | Error | G1, widest |
|---|---|---|
| half frustum, uprights (1) | | 3.8e-5 rad |
| half frustum, foot (1) | 2.2e-6 | 2.8e-5 rad |
| half frustum, top loop (0.5) | 4.2e-6 | 3.5e-5 rad |
| half cylinder, foot (1) | 3.9e-7 | 2.8e-5 rad |
| rib under a drum (0.5, 0.3) | 4.0e-7, 2.8e-7 | 2.8e-5 rad |

### Amendment: checked blends under overflow (#1240)

`fillet_edges_checked`, `fillet_edges_corner_checked` and
`chamfer_edges_checked` name the edges of a refused request, but each
builds with every `Overflow` behaviour on, and the chamfer's names specs
only for the facet corner. A request refused because a behaviour is off,
or one using the point corner, said nothing of which edges failed: an app
had to rebuild the request edge by edge on copies to find out.

**Rule.** `fillet_edges_corner_overflow_checked` and
`chamfer_edges_overflow_checked` first make the unchecked call. If it
builds, that result is returned unchanged. If it is refused, the request
is read in order, each set built on a copy of the model with the same
corner and the same options: an edge joins the accepted edges where they
build with it, and is refused where they do not. `BlendRefusal::edges`
lists every refused edge, by its index in the request, in request order.
`BlendRefusal::error` is the unchecked call's error. Nothing in the model
changes past what the unchecked call leaves.

**Why every refused edge, not the first failing prefix.** The plain
checked calls name the first edge whose prefix of the request fails, then
the earlier edges it meets. That names one culprit, but taking it out
need not make the request build. A boss's foot rim is two arcs, and each
arc's round reaches an edge round. The prefix reading names one arc, and
the request without it is still refused for the other. Applications that
report a failed blend list every edge that did not build, so the user can
drop them all at once or change their sizes. They then rebuild with the
rest, which must build. The in-order reading gives exactly that set: the
last accepted set is the request without the named edges, and it was
built. Every named edge is refused together with the accepted edges
before it.

**No check of the default reading.** The plain calls first ask the
request's check (`request_fits`: a ball that does not seat, two bands
overlapping across a face), which reads the request with the default
options. Under other options a request that check refuses may build with
another behaviour, and one it passes may be refused by a behaviour that is
off. So every reading here is a build.

**Order.** Where two edges are refused only together (two concave rounds
across a floor too narrow for both bands), the later in the request is
named. Moving an edge earlier in the request keeps it.

**Cost.** One build per edge on a refused request, each of the accepted
set and one more edge, as `fillet_edges_partial` builds. A request that
builds costs nothing more than the unchecked call.

**Seen, not changed here.**

- A rolling corner is built by the engine only where the solid holds
  planes alone. On a solid with a curved face or a face with a hole,
  `Rolling` refuses even a corner of three convex rounds of one sense, by
  name. Its checked call names those edges as refused.
- Trim through off reads the faces a result may change as the faces of
  every edge of the request, and those at their ends. A notch trimming
  through the floor is let through when another edge of the same request
  owns the floor, for instance an edge along the floor's rim (#1305).
  Nor does that check see a foot bevel left as a flat ledge over an edge
  round: the ledge overhangs the round without changing its faces. It is
  refused only by the pre-check of a whole rim reaching one round, so a
  rim reaching two rounds, or one arc of it, builds the ledge with every
  option off (#1305). The checked call reads what the unchecked call
  builds, so it is exactly as sound as that check. The tests keep clear
  edges off the faces a refused feature trims, and bevel the one-round
  foot.

**What the tests found** (`tests/fillet/checked_overflow.rs`). Each part holds a
feature some options refuse, and edges well clear of it whose blends have
a closed form. The request puts the feature's edges second. The expected
set is written from the construction. The request without the named edges
builds, and its volume is compared with the closed form. The named edges
alone are refused.

| Part, feature, blend | Options | Corner | Named | Taken | Closed form | Error |
|---|---|---|---|---|---|---|
| boss foot between two edge rounds, two arcs, round 3; box corner 40, 22, 10 | blend into round off; also trim through off; all off | setback | both arcs | 134.542074412 | 134.542074412 | 3.4e-13 |
| boss foot by one edge round, two arcs, bevel 3; box corner 40, 30, 15, bevel 2 | all off; blend into round and trim through off | point | both arcs | 164.000000000 | 164 | 0 |
| same | same | facet | both arcs | 164.666666667 | 164 2/3 | 4.9e-12 |
| pocket rim beside the front edge, round 4; box corner 30, 20, 15 | hold edge and trim through off; all off | setback | front edge | 212.472035801 | 212.472035801 | 2.5e-12 |
| cliff past the band's end, round 4; corner 20, 12, 9 | hold edge at the end and trim through off; hold edge and trim through off; all off | setback, rolling | front edge | 130.064930545 | 130.064930545 | 2.6e-12 |
| boss rim beside a pocket, two arcs, round 1; box corner 40, 40, 4 | trim through off; all off | setback | both arcs | 17.859149989 | 17.859149989 | 2.3e-13 |
| slot 6 wide, rim of two concave edges, round 4; two bottom edges 20 | narrow passages off; all off | setback | the later rim edge | 68.672587713 | 68.672587713 | 3.7e-12 |
| notch through a 2 mm plate's floor, bevel 1 x 3; top back edge, bevel 0.5 | trim through off; all off | point, facet | notch | 1.25 | 1.25 | 1.4e-13 |

The closed forms: a round `r` on a square convex edge takes `r²(1 - pi/4)`
per length; three meeting at a box's corner close on the ball's sphere,
`sum (l - r) r²(1 - pi/4) + r³(1 - pi/6)`. Bevels `d` at a box's corner
take `sum l d²/2 - d³ + d³/4` with the point (inclusion and exclusion of
the three prisms), and `d³/12` more with the facet (the simplex under
`x + y + z = 2d`). On the slot the first rim edge's concave fill,
`20 r²(1 - pi/4)`, is added back. The bound is `1e-9` of the solid's
volume; the worst error is 4.9e-12. Each request that builds returns the
unchecked call's result, face for face and to 1e-9 in volume.

### Amendment: trim through holds per blend (#1305)

Amendment "overflow handling" refused a result, with trim through off,
where it changed a face other than the edges' own and those at their
ends. The own faces were taken over the whole request, so a blend that
trimmed through a face was let through whenever another edge of the same
request was seated on that face: a notch trimming a plate's floor built
once a corner's bottom edges joined the request. And a foot bevel whose
floor ring trim through carries flat over an edge round as a ledge
changed no face at all, so it built with every behaviour off.

**The survey.** The documentation surveyed in amendment "overflow
handling" [P27, P28, P29, P30] describes the overflow behaviours per
blend: each round, where its own ball reaches other geometry, rolls on,
holds the edge, or keeps its surface and trims or extends what it meets.
None makes one blend's resolution depend on which other edges share the
feature. Keeping the surface is described as trimming or extending the
faces met, so a face laid on past its side is that behaviour as much as a
face cut back.

**Rule.** With trim through off, a built result is refused by name where
either holds:

- **A blend reaches a face it is not seated on.** As before, a face that
  is no edge's own and changed refuses the request. Then each point where
  an edge of the result runs along a face of the solid, away from the
  solid's own edges, is attributed to the blend whose reach holds it most
  tightly: the request edge nearest it, the distance read in that blend's
  size (a round's largest radius, a bevel's longer leg). The face must be
  one the attributed blend is seated on, one of its edge's faces or a face
  at its ends. Read in sizes, a large round's contact is not taken by a
  small round's edge that happens to stand nearer it.
- **A face is carried on past its side.** An edge of the result runs
  along a face's surface at a point no face of the solid holds: the face
  is laid on over nothing, as the ledge is. Only trim through extends a
  face, so this is refused even where no face changed. The one exception
  is a face at the ends of the attributed blend's edge, other than its
  two faces: a concave band's end closes its fill there, extending the
  end face as every blend does, with or without trim through.

Each is read at seven points along each edge of the result. A request
that does not reach other geometry builds as before with every option
off.

**Not covered.** The attribution reads which blend's reach holds a point
most tightly, not which band was built there: where two blends' reaches
overlap on a face, the nearer in size takes the point. A band's size is
read as its distance from the edge, which holds for a square edge; on a
sharp or open dihedral the contact stands nearer or farther, and the
reading may give a point to a neighbour.

**Oracle.**

| Case | Options | Before | Now |
|---|---|---|---|
| plate 10 × 10 × 2, top front edge bevelled 1 on the top and 3 down the front (the notch), with the three edges at `(10, 10, 0)` bevelled 0.5, point and facet corners | trim through off | built, notch included | refused naming trim through |
| block 20 × 10 × 6, groove 0.4 × 0.5 sunk 0.8 behind the top front edge; front edge round 2 with the groove's floor edges round 0.1 | trim through off; all off | built | refused naming trim through |
| same, the groove's floor rounds with the top back edge round 2 | all off | built | built, the volume all on builds |
| block 40 × 22 × 15, both long top edges round 5, boss r 6 at `(20, 11)`, foot bevel 3, point and facet corners | trim through off; all off | built, the ledge over both rounds | refused naming trim through |
| block 40 × 30 × 15 of amendment "overflow handling", one arc of the foot alone, bevel 3 | all off | built, the ledge spread to the whole rim | refused |
| L section 20 long, inner concave edge 10 up and 15 across, round 4 ending on both end faces | all off | built | built, fill `20 · 16 (1 - π/4)` within 1e-9 |

### Amendment: the public request (#1265)

The edge blends had grown to 43 public functions whose names spell their
options (`fillet_edges_corner_overflow_checked`), over 23 bodies, and
`BlendSizing` repeated the pattern for the readings. The design note
`docs/design/1265-fillet-request.md` decides one public request instead:
section 3's set of `(edge, section)` pairs, with the options of this ADR's
amendments as methods. This amendment records the rule, the audit the note
asks of its first pull request, and what that pull request decided where
the note left it open.

**Rule.** `BlendRequest` holds the edges with their `BlendSection`
(`Round`, `RoundLaw`, `RoundDistances`, `DistanceLaws`, `Chamfer`) and the
options: `round_corner` (default `Setback`), `chamfer_corner` (default
`Facet`, so `ChamferCorner` now implements `Default`), `setback` per
vertex (none by default, question 2 of section 13) and `overflow` (every
behaviour on, amendment "overflow handling"). `build`, `build_checked`,
`build_partial`, `limit`, `largest` and `seat` each pick the existing call
that builds the request and pass it the arguments it takes today. The
request validates nothing itself, so every result and every refusal text
is that call's own. A combination no call builds is refused by name with
`OgeomError::Construction`, never mapped to the nearest one that builds.
Lifting such a refusal later is a change with its own tests and no API
change. `BlendRefusal::edges` indexes the request's edges in the order they
were added, chains flattened.

**Readings are a scale.** `Vary::Scale` reads the largest factor at which
the request, every length times the factor, builds; `Vary::Law`,
`Vary::OnFace` and `Vary::OnOther` free one station of a law. A request at
unit sizes reads exactly what the old `largest_*` call reads, bit for bit.

**Left open by the note, decided here.**

- A request with no blends at all reads as rounds of no edges and takes
  that call's refusal ("a chain of no edges rounds nothing"). An empty
  `round`, `chamfer` or `chain` call routes by its own kind. An empty chain
  of two distances has no call taking it (that call takes one edge) and is
  refused by name.
- A corner option naming no blend of the request is not read: the round
  corner of bevels alone, the chamfer corner of rounds alone. This is how
  `blend_edges` already reads its corner on rounds alone.
- Several rounds of two distances, or one with other sections, are a mixed
  request (`blend_edges_overflow`); only one alone is
  `fillet_edge_distances_overflow`.
- A scale reading at a measure `m` other than one (rounds of radius 2, a
  bevel of 3) reads the old sizing up to `m` times the bound and divides
  what it finds by `m`. At `m = 1` both steps are exact. Bevels whose
  symmetric or angle distances differ share no measure the old readings
  scale, and a measure that is not a positive finite length scales
  nothing: both are refused by name.
- The partial reading takes the defaults only, as `fillet_edges_partial`
  and `chamfer_edges_partial` do: under other options, rolling corners,
  point corners or setbacks it is refused by name. The checked reading
  refuses setbacks by name, and its by-name refusals name no edge.
- Setback corners are built only on rounds of one radius under the default
  overflow and corner, as `fillet_edges_cornered` takes them.

**The audit of calls that lower to one request.** A request always lowers
to the general call, the multi-edge one at the default options. Where
another public function lowers to the same request through a body of its
own, it becomes a wrapper over the request only if its own tests pass
through the general body; otherwise it stays a verbatim function over its
own body until it is removed.

| Pair | Outcome | Decided by |
|---|---|---|
| (a) `fillet_edge(e, r)` and `fillet_edges(&[e], r)` | stays verbatim | the note: the one-edge straight family section 10 retires; `fillet_edge` stops flush against a neighbouring blend |
| (b) `chamfer_edge`, `chamfer_edge_angle`, `chamfer_edge_distances` and `chamfer_edges_with(&[(e, spec)])` | stay verbatim | the note: the same family, with their own refusal texts |
| (c) `fillet_edge_variable(e, a, b)` and `fillet_edges_variable(&[e], Linear)` | stays verbatim | the note: the same family |
| (d) `chamfer_edges_cornered(Facet)` and `chamfer_edges_with` | becomes a wrapper | the audit: with `chamfer_edges_cornered(Facet)` routed through `chamfer_edges_with`, its ten test files (`blend_edges.rs`, `cell_guard.rs`, `chamfer_corner.rs`, `chamfer_point_and_pockets.rs`, `compound_blend.rs`, `curved_chamfer.rs`, `exact_limits.rs`, `largest_chamfer_all.rs`, `limit_chamfers.rs`, `polyhedral_chamfer.rs`, 128 tests with the ignored ones) pass |
| (e) `fillet_edges_checked`, `fillet_edges_corner_checked`, `chamfer_edges_checked` and the in-order checked calls | stay verbatim | the note: `build_checked` is the in-order reading of amendment "checked blends under overflow" |

**The wrappers.** The other edge-blend calls build their request and
call it, and the bodies they had are the request's own. The request
lowers to them with the arguments they took, so each wrapper gives what
its call gave. `chamfer_edges_overflow` under the facet corner and the
default overflow is `chamfer_edges_cornered(Facet)`, and follows (d).
Inside the crate, the calls between bodies and the probes of the readings
call the bodies, not the wrappers, so none of them moves to another body.

Four more calls lower, for some arguments, to another body than their
own, and stay verbatim by the rule above:

| Call | Arguments the request builds elsewhere | There |
|---|---|---|
| `fillet_edges_with` | every radius the same; an edge asked twice at one radius | `fillet_edges_overflow`, which tries the narrow passages, blend into round and hold edge |
| `fillet_edges_cornered` | no setback corner | `fillet_edges_overflow`; the call itself builds by the engine alone |
| `blend_edges`, `blend_edges_overflow` | blends of one kind alone; no blends; an edge asked twice | the rounds', the bevels' or the distances' own call, with that call's refusals |

The readings: `blend_limit` and `blend_seat` read each sizing through
the request whose reading lowers to it again, at unit sizes, except two.
`BlendSizing::RoundLinear` is `fillet_edge_variable`'s, of (c), and
`BlendSizing::Chamfers` of one bevel under the default overflow, which a
request reads as `BlendSizing::Chamfer` (its seat and smallest probe are
another's), reads its own body. A request of rounds whose one radius is
not a number is still read as rounds of one radius, so the in-order
checked calls and the partial readings refuse it with their bodies' text.

**Tests** (`tests/fillet/blend_request.rs`). For each dispatch row the request and
the old call run on their own copies of one part (the block 20 by 20 by 10
and its corner's three edges, and the pocketed block of amendment
"checked blends under overflow", whose front round of 4 hold edge builds
and, with hold edge and trim through off, is refused).
They give the same faces, area and volume to the bit, or the same refusal
text; the checked and partial readings the same edges named; the readings
the same `BlendLimit`. Each refused combination is pinned by its text.

### Amendment: marched conic bands hold their fit in angle (#1237)

The marched band of an asymmetric round, fitted through each station's
conic section, was held to the band fit target in distance alone. The
ball's band also holds its normal to the exact ball's (amendment
"marched bands hold their fit in angle"), but the conic's did not, and
its normal stood off the sections' by 3.6e-4 to 7.7e-4 rad evenly along
the band. At a junction of a tangent chain the straight band is exact,
so the two bands parted by that much past the gap the sections
themselves leave there: 6e-4 rad over a 3.8e-4 rad gap on the rounded
corner's chain with the conic of rho 0.65.

**The fit.** An open conic band is fitted as before. Its slope across
each station is then read against the exact conic's at every sample.
Where it leans past 5e-5 rad, the band is fitted again with each conic
sampled twice as finely and both grid passes held a tenth as tight, up
to 129 samples across, at most three fits. Along a station the exact
slope is not read off one conic, and the end rows' slope along the band
is the fit's own: tightening across alone left the band's end sections
2e-4 to 3.7e-4 rad off near the wall's contact, so both passes tighten
together. A refit is kept only while the lean falls; a fit fine enough
to ring between samples ends the search. A band already within the lean
is not refitted, so it is unchanged. No distance bound is loosened. A
closed conic band is fitted as before.

| Rounded corner's chain (laws 0.6 to 1.2 and 0.4 to 1.0) | elliptical | conic (rho 0.65) |
|---|---|---|
| band normal off its sections, widest, before | 4.8e-4 rad | 7.7e-4 rad |
| band normal off its sections, widest, after (asserted 1e-4) | 7.4e-5 rad | 8.9e-5 rad |
| junction gap over the sections' own, before | 1.3e-4 rad | 6.0e-4 rad |
| junction gap over the sections' own, after (asserted 1e-4) | 2.4e-5 rad | 1.8e-5 rad |
| band against its faces, widest, before | 6.6e-4 rad | not read |
| band against its faces, widest, after (asserted 1e-4) | 7.5e-5 rad | 7.1e-5 rad |
| volume against Pappus, relative, before | 4.2e-7 | 2.3e-6 |
| volume against Pappus, relative, after (asserted 1e-6) | 1.7e-7 | 4.3e-7 |

### Amendment: a convex ruling past a quarter turn (#1237)

The amendment "asymmetric rounds' last leftovers" read the convex
ruling's limit on the half drum alone, where the flat meets the drum
square and the shoulder goes to infinity at a quarter turn. The exact
ruled section stopped at a quarter turn of a drum's leg on every drum,
and the round went on to the marched band, which does not seat there
and refused ("sections do not seat all along the edge").
`largest_fillet_distances` then answered the quarter turn. On a drum cut
beyond its axis the faces meet at more than a right angle inside the
solid, and their tangents still meet in front of the crease past a
quarter turn. The geometry's limit lies further on.

- **The rule.** The ruled section takes a drum's leg at any turn short
  of half way round. It is bounded by its own tests: the shoulder must
  stand in front of the crease, the conic must not cross the drum, and
  each contact must stay on its face. Each refuses by name. On a convex
  ruling the shoulder gives out where the drum's tangent at its contact
  runs parallel to the flat. That is a quarter turn on a half drum. On a
  drum cut at `x = c`, keeping `x > c`, it is `r` times the crease's
  angle about the axis from the direction `+x` square to the flat:
  `5 atan2(4, -3) = 11.0715` for radius 5 cut at `x = -3`.
- **No boolean change.** The band's tool and its cut are as before, an
  exact prism of the section. The refusal came from routing, not from
  the boolean.
- **Concave rulings** are unchanged in practice. Their shoulder gives
  out where the drum's tangent crosses the other face's line, which
  comes before a quarter turn on the drums measured (slab side 2 and 3.5
  below the axis).

**Oracles** (`tests/fillet/asymmetric.rs`): the drum of radius 5 and height 4
cut at `x = -3`, legs 0.5 and 1 per unit of scale, elliptical.

| measure | value | asserted |
|---|---|---|
| volume against Green's theorem over the section, scales 5, 9, 10.5, 11 | 5.7e-14, 3.7e-13, 4.2e-12, 9.3e-12 | 1e-8 |
| band against its faces along its contacts | 0 rad | 1e-7 rad |
| largest scale against `5 atan2(4, -3)`, relative | 5.4e-5 | 1e-4 |
| refusal at 1.001 times the shoulder | "do not meet in front of the crease" | by name |

### Amendment: a ruled seat carried out over an opening (#1377)

A straight edge between a plane and a drum along it (a cylinder whose
axis runs along the edge) was built where its end faces stood square to
it, and refused where they leaned, the routes for a ruled seat ending its
band in the sections square to the edge. Where the ball's contact fell in
an opening of its face (a bore's mouth in the drum), the ruled seat's own
check refused it as "touches outside its face", while the general check
lets a band run on over an opening and refuses only a contact in the
material.

- **Rule: carried out.** Where no other route builds such an edge and
  both its ends run out of the solid (a point half a radius past the end,
  a tenth of a radius into the corner, stands outside it), its band is
  carried on past both ends and the faces it meets there trim it, as
  amendment "M5e" carries a straight crease between planes out. The
  band's section is the same all along, so the tool is the spandrel's
  prism (`engine/ruling_out.rs`), cut from the solid as it stands. It
  must meet the solid in one piece, and its section's side off the drum
  must clear the drum.
- **Rule: over an opening.** Along the edge, every way from the edge to a
  contact across its face runs on the solid's boundary or in air. A way
  in air is a contact in an opening: the band runs on over it, and the
  cut keeps what lies in the solid. This is trim through's construction
  (amendment "overflow handling"), so with trim through off a band
  changing the bore's face is refused by name as amendment "trim through
  holds per blend" reads it. A way in the material (a boss standing on
  the face) would cut under it, and the route declines; so does a seat
  where no station holds both ways whole.
- **The ruled seat's check.** The station check of a ruled seat follows
  the general one: a contact off its face on the solid's boundary stands
  on the face it ran on to, one in air cuts that station off, one in the
  material is refused, and a seat no station holds is refused.
- **Order.** The route is tried after the routes that build a ruled seat
  between square end faces, so those keep their construction.

**Oracle** (`tests/fillet/hold_edge_on_drum.rs`, `tests/fillet/hold_edge_ends.rs`).
Independent of the construction: the cut is the spandrel's section
between the top, the drum and the ball's arc, each height's width (or
each section's area and first moment) times its run between the end
planes, less the opening's chord over the section, which the opening had
already taken. Integrated by Gauss-Legendre of 24 and 48 points in
substitutions that take each square root's end, the bound their
difference. Self-checks: the sampled band matches its closed form, and on
square ends the bored reference matches the square part's.

| case (r 4, hold edge off) | cut away (built) | reference | error | bound |
|---|---|---|---|---|
| drum part 30 long of amendment "hold edge, a held edge on a drum", ends `x = 0.3 z` and `x = 30 + 0.3 z` | 31.537901423 | 31.537901423 | 3.1e-12 | 2.5e-14 |
| the same, bored r 2 along `y` about `(x, z) = (15, -4.5)`, the contact in the bore's mouth over `x = 14.20 .. 15.80` | 31.537797486 | 31.537797486 | 7.4e-13 | 2.5e-14 |
| drum part with a pocket r 5 about `(x, y) = (15, 6.5)` in its top, ends `x = 0` and `x = 30 + 0.25 z`, the contact on the top in the pocket's mouth | 31.330851995 | 31.330851995 | 6.7e-12 | 7.1e-15 |

- Each result is valid and closed and holds the band's exact cylinder.
- Hold edge on gives the same solid as hold edge off on the leaning bored
  part. With trim through off, the bored one is refused naming trim
  through; the unbored one builds.
- A boss on the drum under the contact is refused, not built.
- Each test holds the error within 1e-9 plus the bound.

### Amendment: a signed corner beside a concave edge left sharp (#1625)

Question 6 settled a convex and a concave round sharing a face at a vertex
of three faces, the third edge left sharp, as one patch between the two
strips' natural ends. Only a convex sharp edge was built (the L-bracket's
upright front edge); a concave one (a block standing on a plate, its
vertical edge and one foot rounded, the other foot left sharp) was refused
by name.

**Survey.** The permissively licensed fillet code read for question 6
[14] builds this corner, whatever the sharp edge's convexity, as one
three-sided patch: one round's rail ends on the sharp edge, the other's on
the sharp edge's line carried past the vertex, and the patch's third side
runs along that line through the vertex, on the face carrying the line.
Its port fixes which round takes which role: beside a convex sharp edge
the concave round's rail crosses the edge, beside a concave one the convex
round's does ("the corner patch's boundary ran off to the far side of the
boss" before). The vertex-blending papers [5, 6, 7] treat mixed corners
next to an unblended edge only as setback patches, which question 2 keeps
opt-in.

**Rule.**

- The corner closes on the signed patch of question 6 for either
  convexity of the sharp edge. Each face's setback corner already says
  which role a round takes: beside a concave sharp edge the convex round's
  other face has its corner on the sharp edge past the vertex, and the
  concave round's other face (the carrier) has its corner on the line
  carried back past the vertex. The patch's sides are the convex strip's
  end, the sharp line from the convex face's corner to the vertex
  (tangent to that face), on to the carrier's corner (tangent to the
  carrier), and the concave strip's end. The sharp edge stays sharp up to
  the vertex.
- A patch that misses the bands' fit target there is refused by name as a
  convex and a concave round beside a concave edge left sharp.
- The request check (`setback::signed_corners`) no longer refuses the
  sharp edge's convexity: where the planar engine does not build such a
  request, what is named is what does not fit (a setback across a face
  too short, bands overlapping, a round of a kind not built).
- A conic round beside a concave sharp edge still declines.

**Oracle** (`tests/fillet/mixed_vertex.rs`). A plate 20 x 20 x 5 and a
block 6 x 6 x 10 on it, its vertical edge rounded `rv` and one foot `rf`,
the other foot left sharp, at (1, 1), (1.5, 1) and (1, 1.5), both request
orders. Independent of the construction:

- valid, and the same solid to the bit in either order;
- every mesh point within 6 of the corner lies within the plate, the
  block and the foot round's fill (the region of question 7), and
  outside what certainly stays: the plate below its top and the block
  farther than `rv` from both sides at the corner, each within 2e-4;
- the patches tangent to their neighbours within 2e-4 rad but along the
  sharp foot;
- the volume moved within the two rounds' prisms, `(1 - pi/4)` times
  `6 rf^2 - 10 rv^2`, less `(pi/4) rv^2 rf + (1 - pi/4) rf^2 rv`, plus
  `(1 - pi/4) rv^2 rf`: what the corner cell between the two rounds'
  reach can lose or keep.

**Blend scorecard, seeds 1 to 20.** Of the 26 `blend/boxes` cases refused
for a concave edge left sharp, 12 build. 3 more meet the corner and miss
the fit target: the patch stands 2e-3 rad off the concave strip at one
spot. The other 11 never reach it, because the planar engine declines a
face set back past one of its sides, or a contact off its face, on boxes
leaning far from square; they are named by what does not fit. No case
changed for the worse.

### Amendment: a rim's round at its wall's radius (#1661)

A loop of rounds over earlier rounds (a box's upright edges rounded at
`R`, then its bottom loop) asked at `R` again was refused. Over each
earlier round's quarter arc the ball's centre lies on that round's axis,
so the torus the strip route builds shrinks to a sphere and the floor
contact to one point, where the straight bands' floor contacts meet.
The solid asked is the one rounding the box's upright and bottom edges
in one request builds, each corner the eighth of a ball.

**Rule.**

- A convex open arc between a plane square to its axis and a coaxial
  cylinder of the round's radius, each end running on tangent into
  another edge of the request on the same cap at the same radius, is
  rounded by its section turned about the axis over its own arc: the
  other edges are rounded alone first, each ending square where the arc
  begins, and the arc's tool is cut from what they leave. Its band is the
  sphere about the point a radius up the axis.
- A whole rim at its own radius stays refused, as a rim's round as wide
  as its cap is; an arc that meets a face at an angle at either end is
  handed on.

**Oracle** (`tests/fillet/loop_over_rounds.rs`). The 40 x 30 x 20 box at
`R` = 2, 4 and 10, valid; its volume the box less the upright rounds'
`R^2 (1 - pi/4)` per unit height, the straight bands' as much per unit
length, and `pi R^3 / 12` per corner (the quarter cylinder of radius and
height `R` less the quarter of the lower half ball), within 1e-6; one
face per corner on the ball.

### Amendment: edges ending at a sphere's pole (#1655)

A box with a ball cut into its corner, about the corner, leaves three
quarter arcs. Two of them are meridians of the ball's chart and meet at
its pole, on the box's edge. Rounds on either meridian refused, even
alone, and two arcs meeting there read as a vertex of four edges, the
pole's edge with no length among them. Where the pole falls is a matter
of the chart, not of the solid.

**Rule.**

- Where no route takes a request and an end of an asked edge stands on a
  pole of a sphere the solid has faces on, that sphere's faces are
  charted again on the same sphere, with the pole on whichever of its
  frame's axes and diagonals stands farthest from the asked edges and
  the faces' own edges, and the seam through the widest gap between
  them. The routes are then tried once more. The solid is the same; only
  its chart changes.
- Arcs meeting at the box's edges meet across convex turns, so each band
  runs out as it does alone and the cuts take their union (amendment
  "M5e"). The volume taken is less than the single rounds' sum, by what
  each pair shares near its vertex.

**Oracle** (`tests/fillet/sphere_corner_arcs.rs`). A 30 mm cube less the
ball of radius 10 about its corner, arcs rounded at 1, valid in every
case. Each arc alone takes, by Pappus and Green over its section (the
face, the round's arc and the pocket's arc), the same volume within
1e-6. All three together, and every pair, take less than that many
single rounds, and more than that less what each pair can share: a round
reaches the other arc's face only within the turn `asin(r / rho)` of its
end, `rho` the section's least.

### Amendment: a torus round whose ball's centre runs within its radius of the axis

The closed-form seat between two faces of revolution (`sheet_curved`)
refused a round whose ball's centre runs closer to the axis than the
ball's radius, as a torus crossing its own axis. That is the condition for
the whole torus to be a spindle, not for the round: the round uses only
the short arc of the ball between its two contacts, and on a rim the
quarter from the wall to the top stays the ball's centre's distance from
the axis or more. A rim rounded at 0.6 of the drum's radius, a cup's inside
corner at 2 in a radius of 3, were refused though a ball rolls there.

**Rule.**

- The seat is refused as a torus crossing its own axis only where the
  arc between the contacts comes within confusion of the axis: an end of
  it, or the point straight at the axis where the arc passes that
  direction. The round is that arc turned about the axis, the part of a
  spindle torus off the axis, as the corner band of amendment "M5d"'s
  triangle already is.
- A ball wider than the drum, or than the cup, still reaches the axis and
  is refused by that name.

**Oracle.** `tests/fillet/rim_past_half_radius.rs`: a drum of radius 2 and
height 3 with its rim chamfered 0.3 down the wall and 0.4 across the top,
blended between wall and top at 1.2, 1.5 and 1.9, on the world frame and
on one turned off every axis, against Pappus: the drum less `2 pi (R - c)
r^2 (1 - pi/4)`, `c = r (10 - 3 pi) / (3 (4 - pi))`, within 1e-9.
`tests/facade/sheet_fillets.rs`: the cup of radius 3 rounded at 2 and 2.9
inside, the round's quarter of the spindle torus `2 pi r (pi/2 (3 - r) +
r)` by Pappus and the sheet's area changed by that less the floor's
annulus and the wall's band, within 1e-9.

**Blend scorecard, seeds 1 to 20.** The 5 `faceblend/rim` cases refused
this way, all a chamfered rim blended at 0.55 to 0.6 of the drum's
radius, build to the oracle.

### Amendment: a convex round carried round a rolled fill's end (#1237)

A concave edge whose ball rests on the far edge of the narrow face beside
it is filled by a cylinder or a fitted band tangent to its wide face `F1`.
A convex edge of `F1` and a side face `G`, ending where the concave edge
ends, then runs on tangent into the arc where the fill meets `G`. A request
of the two was refused, and rounding them in turn is wrong: the convex
band and the fill touch at one point only, both tangent to `F1` from
either side, so the band either runs on under the fill as a notch or
stops in a wall square to the edge with the fill's end arc left sharp.

**Rule.**

- The convex round is carried round the fill's end: the ball rolls
  between `G` and `F1` along the edge, then between `G` and the fill round
  the arc. Where the fill is a cylinder of radius `rs` about an axis square
  to `G`, that is the torus on the fill's axis, of major radius `rs + rc`
  and minor radius `rc`, tangent to `G` along its circle of radius
  `rs + rc` and to the fill along its circle of radius `rs` a distance
  `rc` in from `G`. Where the fill touches `F1` its section is the convex
  band's own, so the two join tangent there. Past the narrow face's far
  edge it runs on until the face beyond trims it, as a round ending at an
  edge left sharp does.
- It is built from three rounds the engine builds alone: the concave edge;
  the arc on what that built, which leaves a planar wall in the section
  square to the convex edge where the arc begins, the band's own section;
  and the convex edge on the solid, its band taken on the near side of
  that section and cut from the second. The edge's pieces are read by
  their faces' planes, not by history, and must be one piece from its far
  end to the arc. The history has the convex edge generate the band and
  the torus.
- Before any step is built, and again on what the concave round built,
  the ball must touch its faces all the way, read exactly: along the edge
  its contact lines lie in the faces on `F1`'s and `G`'s planes facing
  their way, round the arc its contact circles lie in those on `G`'s plane
  and in the fill. On `G` the circle is read past `q` to where it leaves
  through the plane of the face beyond the far edge, which trims the
  torus; the fill must touch `F1` at the arc's start. A contact lies in
  its faces, closed, when no stretch of it stands outside. The outline is
  carried onto the surface's chart (a plane's coordinates, a cylinder's
  arc length and height), each edge where it falls on the surface, and
  every meeting is solved there in closed form: a line against a line or
  an ellipse, a circle against a circle. The slack is the largest of the
  faces', edges' and vertices' tolerances over the confusion, on a
  cylinder stretched by `2 r asin(s / (2 (r - s))) / s`, the most arc
  length two points `s` apart within `s` of it span. An edge's end need
  only stand within its vertex's tolerance of the vertex, so the outline
  closes within the slack: every point of a gap or an overrun at a vertex
  stands within it of an edge's end. The contact is cut wherever an
  edge crosses it or an edge's end comes within the slack of it, so each
  stretch between cuts stands on one side of the outline. The middle of
  each stretch is read by the parity of a ray's crossings: a ray grazing
  an edge within the slack, or passing within it of an edge's end
  ahead, is cast again another way. A middle within the slack of an edge
  (or of an arc's end) is on the outline only where the stretch runs
  along that edge end to end within the edge's own tolerance (and the
  faces'), bounded in closed form: a segment along a segment, an arc
  along a segment, a segment along a circle, an arc along a circle about
  its centre, at an arc's end within the tolerance across and along it
  (so up to √2 times it off the arc). A stretch read neither inside nor
  out is refused as not read. Refused by name too: a vertex a hundred
  times looser than its edge, a cylinder narrower than twice its slack,
  and an outline the chart does not read (an edge neither a line, a
  circle nor an ellipse, a circle of contact against an ellipse, an
  ellipse on a cylinder, an edge with no curve or on a reversed trim, a
  face closed on itself along a seam).
- The result must be valid, with no face near the arc's start in that
  section's plane (the band and the arc's round met whole), and the
  corner's point outside it.
- Refused by name, the refusal saying which of these failed: a request of
  other edges or of an edge at two radii (the request refuses the latter
  first); faces that are not planes; a
  fill that is not a cylinder of the concave radius square to `G` (a
  fitted fill, or one oblique to `G`, whose round about the arc is not
  this torus); a contact leaving its face (a side face shorter than the
  radius); a step refused; a wall left in the section (a narrow face
  leaning into the convex band before it reaches the section); the corner
  left; and a reading that fails, with its cause.

**Oracle.** `tests/fillet/wrap_round_fill.rs`: a 10 by 10 by 2 block, a
slab leaning 15 degrees fused across it and flush with its side, its front
0.25 wide, the seam at 0.6 with the convex edge at 0.6 and at 0.4. Along
the edge the round takes `(1 - pi/4) rc^2` a unit length; in a wedge about
the fill's axis it takes `(1 - pi/4) rc^2 (rs + rc (10 - 3 pi) / (3 (4 -
pi))) phi` (Pappus), both within 1e-9 from closed-form volumes; no face
lies in the section's plane, no edge joins `G` and the fill, a face lies
on the torus of that axis and those radii, and the convex edge generates
the band and the torus. Leaning 30 degrees, the slab's front cuts into the
band 0.01 before the section and the request is refused for the wall.
Refused by name, each by its words: `G` reaching 0.05 short of the
contact a radius under `F1` all along the edge, parallel to its lower
edge; `G` notched under the circle round the fill's end; a pocket in `F1`
across the contact line there; a slab 0.05 shorter than the convex radius
along the block's top, so the fill ends short of its contact circle; `G`
turned 10 degrees from square to the fill; an edge besides the two. A
step's riser foot with its floor's side edge, the side 10 tall, is
refused at 10.01 as its contact leaves the side face, and
`tests/fillet/exact_limits.rs` reads its largest radius as 10, the side's
height.

### Amendment: features standing apart (#1898)

The polyhedral engine closes corners no other route closes (a convex and a
concave round meeting, bevels at such a corner, a round beside a bevel), but
only on a solid bounded by planes. A hole or a boss anywhere on the part,
however far from the corner, made those requests refuse, though every face
at the corner is a plane.

**Rule.**

- A request refused on a solid as given is built on a copy with every
  feature none of its edges stands on taken off: each face on a curved
  surface not beside a requested edge, with the faces joined to it along
  their outer rings and inner rings read as holes
  ([`ogeom_bool::remove_faces`], one feature at a time). The solid is
  first baked where it is placed. Only a single solid with one shell is
  read, and a solid with voids keeps its refusal. The rounds engine reads
  a compound solid by solid, so rounds set aside each solid's features;
  bevels and mixed requests on a compound keep their refusal.
- With `S` the solid, `C` the copy and `B` the blended copy, `D-` is `C - S`
  (what the features take) and `D+` is `S - C` (what they add). The result
  is `(B - D-) + D+`, cut and fused one feature solid at a time.
- That equals the solid less the blends' cut `C - B` with their fill
  `B - C` where neither comes within the confusion distance of `D-` or
  `D+`. The booleans between `C` and `B` refuse at the very corners this
  route is for, so the separation is read without them: each solid of `D-`
  and `D+` is boxed on guaranteed bounds, widened by 100 confusion
  distances, and `C` and `B` cut down to the box must be the same solid,
  face for face. Then the blends do not reach into the box.
- The blends' faces are read from the history of the build on the copy,
  never guessed from the result; a build that records none is refused.
  The result must be one solid with one shell. Every blend face comes
  through putting the features back as one image, the same face, and
  every face the features took off comes back matched one to one to a
  face of the result, the same surface and the same edges. The result is
  checked valid.
- Every reading of a request goes the same way: building; building with
  refusals named per blend, each set its probes build (rounds under either
  corner, bevels) set aside alike; building partly, each set likewise; the
  largest size, each probe; the seat reading, read on the copy where the
  solid as given refuses it and, like a seat read on the solid, kept only
  where the request builds at that seat or at it divided by
  `1 + LIMIT_TOLERANCE / 2`, the features put back (the largest size reports the same seat);
  setback corners at a vertex
  (`round_vertex_setback`, `round_vertex_setback_sharp`), set aside over
  the corner's edges; and the rounds engine's own last route (so a request
  whose rounds stand apart in groups, a corner's edges and a hole's rim,
  builds each group on its own copy). The features are set aside once per
  request, and once per seat or largest size: the copy depends on the
  solid and the edges alone, so the probes of one reading share it (a
  copy is shared only with a call naming the same model, solid and
  edges, while the model is held unchanged). A cancel met on the way is
  passed on, never read as a refusal.
- A vertex round (`round_vertex`) sets nothing aside. It cuts a cell at
  the corner (the block its one ball, an envelope's tip or ridge, or a
  curved corner's cone is cut from) and fills it, so it reads more than
  the faces at its vertex: it is refused by name where a face of the
  solid other than the corner's own, or the bands carried to it, may
  reach inside a cell it cuts, and where the result holds other than as
  many solids and shells as the solid did (a boss standing on a face the
  cut takes away would be left loose). A planar face is read
  from its own vertices, edges and trim: a vertex inside the cell, an
  edge entering it, or the cell's section by its plane inside its trim.
  A curved face can reach in through its interior with its whole
  boundary outside, so it is refused unless it is proved clear of the
  cell: its guaranteed bound wholly past one wall or apart from the box
  of a closed cell's corners, or a cylinder, cone, sphere or torus
  clear of the corners in closed form, a torus read only at the heights
  along its axis that the face's bound and the cell both span. Where one
  ball rounds the corner, its tool lies in the cell and one boolean cut
  takes it away, so a face on a sphere with the solid outside it (a
  pocket or a void) is let in: the cut takes from such a face only space
  already empty, and from the solid what the plain corner's cut takes.
  A sphere within 100 confusion distances of touching the tool's
  boundary is refused, as the cut would leave the solid's boundary
  meeting itself at a point. The sphere is a level set of the distance to
  its centre, and meets a piece of the boundary other than transversally
  only at a critical value of that distance on the piece; those values
  are read in closed form on every carrier of the boundary (each wall's
  plane, the ball's sphere, each wall's circle on it, each line of two
  walls, each point of three walls or of such a line on the sphere),
  which refuses a little more than what touches the tool itself.
  Setback corners, which sew their cell back, read the guard without
  that.
- Elsewhere the request keeps its own refusal.

**Not covered.** A feature beside a requested edge (a hole rim asked with
the corner's edges and no group apart from them), a feature the blends
reach or touch, a curved face the request stands on, solids with voids,
and bevels or mixed requests on a compound. Under facet bevel corners the
culprits a checked refusal names are read on the solid as given; only the
edges it removes are read with the features aside. The boxes are
axis-aligned, so on a turned part a feature the blends miss may still
refuse. Rounding every edge of a bracket with holes is still refused.

### Amendment: the ball stopped against both walls (#1962)

A pocket's floor loop asked wider than its corner rounds was refused by
name, however little wider, and a corner arc meeting its walls a hair off
tangent built the two bands mitred at the corner. That mitre leaves air
under the ball no ball reaches, and the result jumped as the arc passed
from a kink to tangent.

**Rule.**

- At a corner face of a planar floor's rim tighter than the radius all
  along, between two planar walls square to the floor that are neither
  parallel nor in line, the ball resting on the floor rolls along each
  wall until it touches the other wall's plane too, and stops there. Its
  centre `c` stands the radius `r` above the floor and from both planes;
  its feet on the walls lie past the corner face's ends.
- In plan, the kite `K` with corners at the walls' meeting point `V`, the
  two feet and `c`'s foot has square angles at the feet, the walls' angle
  `theta` at `V`, `pi - theta` at `c`, and area `r^2 cot(theta / 2)`. No
  ball resting on the floor reaches into `K` below `c`'s height but the
  stopped one, so the fill there is the prism `K x [floor, floor + r]`
  less the ball, in the air: the sphere about `c`, and a flat shelf at
  `c`'s height where the corner face stands back from the ball's equator.
  Above that height the walls and the corner face are kept, as each band
  keeps its wall above its contact.
- Each wall's band runs from its edge's end at the corner face, and the
  corner's piece fills past it. Inside `K` a band's fill lies in the
  piece, the ball's centre lying on the band's axis; outside `K`, past the
  plane through `c` square to the other wall, it lies in the other band's
  fill (it stands nearer the other wall than its own) or in the solid.
  The result is the bands and the corner pieces fused in turn.
- The ball is proved outside every face of the solid but the floor and
  its two walls, each by its surface's hull; a face may touch it (beside a
  tangent arc it passes the arc's ends `sqrt(r^2 + d^2) - r` off, `d` how
  far its feet stand past them). A ball standing in another wall of the
  passage stops nowhere: there a corner face meeting its walls at kinks
  or an elliptic one keeps the union of a narrow passage, and a circular
  one tangent to both walls is refused by name as a floor loop asked
  wider than its corners' rounds, whether or not the ball stops at
  another corner of the loop (an L whose narrow end is narrower than the
  ball). A ball meeting the corner face or any other face is refused by
  name, and so is one a face's hull cannot prove clear of it, giving how
  far off the corner face's ends it passes. A feature standing apart from
  the passage is set aside first and put back where the blends stay clear
  of it (amendment "features standing apart"); one in the corner's room
  is refused by name.
- A sharp corner keeps its two bands mitred. They leave air under the
  ball the stopped ball's fill holds: at a square corner they fill
  `r^3 (2/3 - pi/6)` less than the corner rounded at a radius closing on
  nothing, so the result jumps by that much per square corner as a corner
  round grows from nothing (36.63 over a rectangular pocket at `r` = 4).
- The piece is fused grown behind both walls and under the floor by a
  quarter or a twentieth of the radius, more than twice the band's fit,
  only where every face but the floor, the two walls and the corner face
  is proved by its hull to keep that fit clear of the grown piece and a
  point of it under the floor is in the solid; otherwise it is refused by
  name. Two balls stopped at one wall's ends whose feet meet or cross are
  refused by name.
- Feet within the confusion distance of a corner face's end make no stop.
  Near it the ball passes the end `sqrt(r^2 + d^2) - r` off, `d` how far
  its feet stand past it, and the flat at its centre's height pinches to
  that width there. Where the fill then does not build or prove, the
  request is refused by name, naming what failed and giving the width.
  Swept from a tenth to 1e-7 under the radius and 1e-7 and 1e-3 over it,
  at `r` = 4 and 2 square and at `r` = 4 between walls at 63.4 and 116.6
  degrees, every case builds to the closed form within 1e-6 of the
  block's volume, measured on its faces at the default chord and at 1e-3,
  or is refused by name: a tenth and a
  hundredth under build in every case; from about 5e-3 to 5e-6 under, the
  boolean fusing a band or a piece refuses at some corner radii (a
  contact over faces it does not read as coincident) and builds at the
  others; 1e-6 under, the ball passes the ends 1.25e-13 off and is not
  proved clear; 1e-7 under, the feet are within the confusion distance;
  1e-7 over, no round of this kind builds, as before. At a tangent arc's
  radius the closed form below gives
  `pi r^3 / 12` at a square corner, the fill under the eighth of a ball
  of amendment "a rim's round at its wall's radius", and as a kink closes
  on tangent it
  closes on the tangent corner's: the fill is continuous across both,
  and the builds on either side of that narrow band agree with it.
- The rooms of the passage's pieces are read square to the walls: a face
  or an edge whose box meets a room's box stands in it only where it is
  not proved by its hull outside the room's own box, so a turned part
  reads as it does unturned.
- The narrow-passage switches apply: a circular corner face tangent to
  both walls takes blend-made only, one meeting them at kinks or an
  elliptic one whole face.

**Oracle** (`tests/fillet/stopped_ball.rs`, `narrow_passage.rs`,
`loop_over_rounds.rs`). Each corner fills `r A - (pi - theta) r^3 / 3`,
`A` the kite's area in the air: `(r^2 - R^2) cot(theta / 2) + (pi -
theta) R^2 / 2` beside an arc of radius `R` tangent to both walls; `r^2
- (f m - phi R^2 / 2)` at a square corner beside an arc through both
walls `f` from the corner about the point `m` in from both, with `cos(phi)
= -2 m (f - m) / R^2`; `r^2 - a b (1 - pi / 4)` beside a quarter ellipse
of semi-axes `a` and `b`. Each band fills `r^2 (1 - pi / 4)` per unit
between the planes `r cot(theta / 2)` from each stopped corner's `V`; a
sharp square corner's two bands cross over `r^3 (5 / 3 - pi / 2)`, and
a reflex corner's pivot fills `pi / 2` times the spandrel's first moment
about the wall, `r^3 (5 / 6 - pi / 4)`. Square corners rounded from 0.01
to 3.99 under `r` = 4 and the sweep above, walls at 63.4 and 116.6
degrees, triangles with corners of 30, 60 and 90 and of 45, 45 and 90
degrees rounded at 1, four different corner radii, one corner rounded
beside three sharp ones, an L with a reflex corner, arcs 5e-5 and 5e-3
rad off tangent, an elliptic corner, two balls stopped at one short
wall's ends, islands beside a stopped ball, and the pocket mirrored,
moved 1e5 and turned a third of a turn about a slanted axis, its corners
tangent or kinked: valid, the volume within 1e-6 of the block's,
measured on the faces, one sphere about each `c`; the same pocket
through STEP; and a loop at 3.99, 4, 4.01 and 4.1 over corners rounded
at 4, the torus bands, the eighth of a ball and the stopped corner in
turn. Each floor edge's history names the faces made from it: a wall's
edge its band, a corner's arc the flat and the sphere.

**Not covered.** Rounds of several radii keep the refusal. Walls leaning
from square to the floor, a curved floor, and a corner face looser than
the radius somewhere along it are not read as stops. A boss's foot has
no stop: the ball rolls round its convex corner face.

## 12. Acceptance corpus

From #902:

- The stepped bracket, chamfer and fillet on every edge, matching the
  reference render.
- Every edge of a box, an L-bracket, a T and a U channel, a stepped block,
  and a plate with a boss (tangent and not), at several radii and distances.
- Mixed requests: rounds with bevels, asymmetric distances (#877), variable
  radii.

On every case:

- every permutation of the request gives the bit-identical solid;
- no refusal on planar polyhedral parts inside the §3.5 domain;
- exact oracles: polyhedral volume for planar chamfers, closed-form section
  areas for prismatic rounds, the morphological reference on pure-convex and
  pure-concave regions; plus the region and no-overhang guards;
- the §7 speed targets;
- the real-world check unchanged or better.

## 13. Settled by survey

Each behavioural question is settled by what mainstream applications and
kernels do. The evidence comes from three kinds of source:

- the public user documentation of SOLIDWORKS, Autodesk Fusion, Onshape,
  PTC Creo, CATIA V5, Siemens NX, FreeCAD and Blender [P1–P16];
- the Apache-2.0 SMLib sources in usd-brep and their solidcore port [14];
- the papers.

No kernel's implementation source other than SMLib's was read. Where a
document was not found, the table says so rather than guessing.

### Question 1: a chamfer corner where several bevels meet

| Source | What it does |
|---|---|
| Fusion [P1, P2] | **Default:** the "chamfer" corner type, "a small patch … created at the corner". **Options:** miter ("the chamfer surfaces extend and intersect one another"), and blend. |
| Creo [P3] | Picks a transition by context. **Corner Plane:** three pieces only. **Patch:** three or four. **Intersect:** a sharp boundary. |
| SMLib [14] | Linear sections at a fully chamfered corner (`MakeAnalyticCornerSurface`, `sm_CreatePlanarSurface`). **Three points:** an exact plane. **Four:** a bilinear patch through them, so not flat where they aren't coplanar. **Five or more:** a Coons or n-sided patch. It never builds several flat triangles. **Separately:** its chamfer API forces mitred corners (`SetBevel`) and refuses more than three edges. |
| Blender [P4, P5] | **Default:** "grid fill", where the profile continues through the intersection. **Option:** "cutoff", a flat cap at the end of each bevelled edge. |
| SOLIDWORKS [P6] | Vertex chamfer is a separate feature. What edge chamfers make at a vertex: not found. |
| Onshape [P7]; NX; CATIA; FreeCAD | Not found. |
| #902's reference render | A triangular facet at every vertex. |

**Practice agrees:**

- Where three bevels meet, every source closes the corner with a flat face
  (Fusion's default corner, Creo's Corner Plane, SMLib's plane, the
  reference render) rather than mitring the bevels to a point. The mitre is
  an option everywhere, never the default.
- Where four or more meet, or the corner points are not coplanar, the
  corner is a patch through them (Fusion, Creo Patch, SMLib). No source
  triangulates.

**Rule:**

- The default chamfer corner is the **facet** through the setback corners
  wherever they are coplanar, always so at three bevels.
- Otherwise it is **one patch** through them, built in M4: G0, the bilinear
  patch at four corners and their Wachspress blend at five or more (see the
  amendment in §11).
- The mitre stays available as an option (`ChamferCorner::Point`).
- **API change:** today `chamfer_edges` mitres; under this rule it takes the
  facet. M1 records the change in the changelog as a change of default.

### Question 2: the default round corner and its setback

| Source | What it does |
|---|---|
| SOLIDWORKS [P8, P9] | Setback parameters are an optional section with distances the user types. No default distance. FilletXpert: where all three edges are convex or concave, or have the same radius, "only one fillet corner type exists". |
| Fusion [P10, P11] | Corner type: rolling ball or setback. Asymmetric fillets support only setback. The dialog's default: not found. |
| Creo [P12, P13] | Default, context-sensitive transitions. **Corner Sphere** for three pieces, at the largest round's radius by default, with adjustable setbacks. **Patch** for three or four. |
| NX [P14] | Corner setback and stop-short options. No default documented in what could be read. |
| CATIA [P15] | Blend corners are an opt-in reshape. Created by vertex they take "default setback distance", its value not stated. |
| Onshape [P7] | No setback option. A tech tip fixes three-edge corners by hand with a fill surface. |
| SMLib [14] | **Equal radii:** the end arcs lie on one sphere, so a sphere. **Unequal radii:** a rolling-ball blend or a surface of revolution where it fits, otherwise a Coons patch. **Setback:** off by default (`m_dSetBackDist = 0`), opt-in, and not exposed by its public API. |
| Várady–Rockwood [5, 6] | Setbacks as a quality option for vertex patches, with distances chosen per corner. |

**Practice agrees:**

- The default corner needs no setback: a rolling-ball corner, which is the
  sphere where one ball fits, and a blend patch otherwise.
- A setback is opt-in, with distances the user gives. No source documents a
  default distance.

**Rule:**

- The default round corner is the **sphere** wherever one ball touches all
  three faces (equal radii at a convex or concave trihedral vertex), as
  SMLib and Creo's Corner Sphere build it.
- Elsewhere it is **one G1 patch** bounded by the bands' natural ends, with
  no setback.
- **Setbacks** are applied only when asked, with the request's distances,
  as SOLIDWORKS, NX, CATIA and Fusion offer them.
- Creo's sphere at the largest radius for unequal rounds is a minority
  default and is not adopted; SMLib and Fusion patch there.

**Built (M4, setbacks asked).** P2 (the chamfer side's, #1038) stops each
strip square to its edge at its setback and trims each face round the
vertex on the conic tangent to both rails. P3 (the round side's) takes
those as the vertex's sides: each strip ends on its section's arc at its
setback, its corners there its rails; each face's ring passes the vertex
along its conic trim; and one transfinite patch closes the `2 n`-sided
opening, the end arcs on their strips and the trims on their faces' planes,
G1 to both. Five or more sides blend with their distances to the fourth
power: a trim's ribbon is its face's plane running on past the corner's
other faces, and cubed it entered beside a neighbouring trim at second
order (the patch stood 2e-4 past its face).

### Question 3: a chamfer and a round meeting at one vertex

| Source | What it does |
|---|---|
| Fusion [P10] | Rule fillet: fillets only. No mixed feature. |
| Creo [P3, P13] | Transitions cover pieces of the same kind only. |
| Onshape [P16] | Sheet-metal corner break cannot combine both in one feature. A second feature can round a chamfered edge. |
| SMLib [14] | Its per-edge API lets section types mix. Such a corner falls through to a Coons patch, with no test covering it. |
| SOLIDWORKS; NX; CATIA; FreeCAD | No mixed feature documented. |

**Practice agrees:** mixing takes two features applied in turn. No mainstream
application closes a mixed corner in one feature.

**Rule:**

- A request holding both kinds is two features: **the chamfers first, as one
  set, then the rounds, as one set, on that result**.
- That is the order in which `blend_edges` applies them today ("bevels
  first, then rounds"), and the order users are advised to take [P23].
- The result is the same for every order of the request. A user wanting the
  other order makes two calls.

### Question 4: edges that don't fit

| Source | What it does |
|---|---|
| SOLIDWORKS [P17] | The whole feature fails. "What's Wrong" names why. FeatureXpert can split the feature on request. |
| Onshape [P7, P18] | An error and a visualisation. The feature is marked in the list. |
| FreeCAD [P19, P20] | The operation fails ("reduce its radius"). |
| Creo [P21, P22] | Ordinary round: not found. **Auto Round** builds the rest and lists the unrounded edges, which "does not indicate that the model has an error". |
| NX [P14] | Opt-in "limit blend to avoid failure areas". |
| SMLib [14] | The executive is all-or-nothing, with per-corner and per-edge diagnostics (`SmFilletErrorInfo`). Two convenience APIs silently skip edges that can't be blended. |

**Practice agrees:**

- The default is all-or-nothing, with the failing edges named (SOLIDWORKS,
  Onshape, FreeCAD, SMLib's executive).
- Building the rest and reporting the skipped edges is an explicit,
  separate mode (Creo Auto Round, NX's opt-in limit).

**Rule:**

- Every blend call is **all-or-nothing**, its refusal naming the edges and
  the predicate that failed (as `*_checked` does).
- `*_partial` is the **opt-in mode**: build every requested edge that the
  §3.5 predicates admit, and return the skipped edges with their reasons.
- **Which edges are skipped** depends on the request as a set, not its
  order:
  1. take the failing predicate whose edges come first by stable key;
  2. drop those edges;
  3. evaluate again, until the rest fit.

### Question 5: rounds running on into each other with different sections

Two rounded edges meeting tangent at a vertex (one straight edge split by a
third edge, or a straight edge running into a rim) whose sections differ
there: different radii, or the same radius set back differently by a third
edge's round on one face.

| Source | What it does |
|---|---|
| Creo [P13] | **Blend** between two collinear round pieces: a fillet surface between them, then a stop. **Continue:** the round geometry extended across. The default is chosen by context. |
| SOLIDWORKS [P24, P9] | Variable size fillets: a **smooth transition**, the fillet changing from one radius to the other matching its neighbour's tangency, or a straight one. Setbacks make "a smooth transition ... into the fillet corner". |
| SMLib [14] | The Nx2 tangent case "might have to put another fillet surface in between the two that are there now" (`AdjustTangentCorner`). |
| Fusion; NX; Onshape; CATIA | Not found. |

**Practice agrees:** two such rounds are joined by a transition surface
tangent to both, never left stepped or cut square.

**Rule:**

- Where the two sections agree at the vertex, one strip runs on through
  it (today's case).
- Otherwise the two strips end at their natural ends and **one G1 patch**
  joins them, bounded by their end sections and by each face's setback
  curves between the two contacts, through whatever the third edge's
  round or sharp edge leaves there.

### Question 6: a convex and a concave round beside an edge left sharp

| Source | What it does |
|---|---|
| SMLib [14] | `SmFillet3x2MixedConvexityCorner`: the two rails do not meet; a **three-sided patch** goes between them, its third side along the sharp edge's face. |
| SOLIDWORKS [P25, P26] | FilletXpert corners need three filleted edges; what two fillets beside a sharp edge make: not found. |
| Creo [P13] | Stop cases chosen by context; nothing specific to mixed convexity found. |
| Fusion; NX; Onshape; CATIA | Not found. |

**Rule:** the two strips end at their natural ends and **one G1 patch**
closes the corner between them, bounded by both ends and the sharp edge's
faces' setback curves, as SMLib builds it. It is proved against the
material set out under question 7. The sharp edge may be convex or
concave (amendment "a signed corner beside a concave edge left sharp").

### Question 7: mixed convexity where three or more rounds meet (saddle corners)

| Source | What it does |
|---|---|
| SOLIDWORKS [P25, P26] | Three fillets of one convexity, or of one radius: "only one fillet corner type exists". Mixed: alternatives, a **triangular patch**, a **quadrilateral patch**, or two triangles splitting a quadrilateral, chosen by which two edges share convexity and radius. |
| Creo [P13] | **Patch** for three or four round pieces, whatever their convexity. **Round Only 1 / 2** have variants for three pieces of mixed convexity. Corner Sphere only where three pieces overlap. |
| SMLib [14] | Every fully filleted vertex with a concave edge is a `SmFilletConcaveNxNCorner`: one patch through the rails, with an opt-in setback. |
| Fusion; NX; Onshape; CATIA | Not found. |

**Practice agrees:** no source puts a sphere at a mixed corner (no one ball
touches every face from one side). Each closes it with one patch through
the strips' ends; the split or quadrilateral layouts are options.

**Rule:**

- A vertex where rounds of mixed convexity meet closes on **one G1
  n-sided patch** through the strips' natural ends, as unequal radii do.
- No class of mixed convexity is refused by name: every source above
  builds them.

**The material a mixed corner is proved against (P5).** A corner's patch
may stand only where the solid was or where a concave round fills:

- the original solid's material at the vertex: around the vertex's cycle
  of faces, the half-spaces of faces joined by convex edges intersect and
  the runs joined by concave edges unite. Three faces give the table
  `corner_material` already proves against: all convex, every face; one
  concave edge, the opposite face and either of the edge's; two, the
  opposite face or both of the convex edge's; three, any face;
- or a concave round's fill: outside both of its faces, within its
  contacts.

Where a face is tangent to the next at the vertex (a boss running into a
plate's side, the cusp of #900), the two count as joined by an edge of
the convexity the faces either side give them, so the cusp is proved
within the plate's corner, the boss above the top, or the foot's fill.

### Question 8: a round whose contact runs off its face (roll-over)

| Source | What it does |
|---|---|
| Parasolid family: T-FLEX [P27], Solid Edge [P28], NX [P29] | Overflow is resolved in a fixed order, every option on by default: **smooth overflow** (the round rolls across a tangent edge onto the next face), then **retain cliff edge** (the round is "formed by rolling a ball that is tangent to one of the original faces and supported by the retained edge"), then **notch** (the round is kept and the element it overflows is trimmed or extended to meet it). Smooth edges are resolved before sharp ones. |
| SOLIDWORKS [P30] | Overflow type **Default** picks **Keep edge** (the model's edge stays, the fillet surface splits into pieces and its edge may dip) or **Keep surface** (the fillet stays smooth and the adjacent edge is changed) from the convexity of the edges met. |
| Onshape [P7] | **Allow edge overflow** (on by default) lets the fillet change the edges it meets; off, or with edges picked to keep, the edges stay and the fillet adapts. |
| SMLib [14, P31] | Its filleting framework's default rolls the fillet over onto the adjacent surface; a cliff rollover is trimmed by the cliff face's extension (`CreateCliffRollOverSideFG`). Its handler can instead cut the fillet, **roll a ball along the edge**, or quit. "The ball may actually roll onto an adjacent surface or onto adjacent edges." |
| Fusion; Creo; CATIA | Not found. |

**Practice agrees** that a round meeting an edge it was not seated on
either rolls on that edge (the ball resting on it, the edge kept) or keeps
its own surface and changes the neighbour. Every source offers the first;
the Parasolid family tries it before notching, and SOLIDWORKS picks it for
the convexities a boss's foot or a shelf's edge give. The second changes a
face the request did not name, which is the non-local family (§4.5).

**Rule: the rolling ball rests on whatever of the boundary it meets.** The
ball of a round touches the solid's boundary on each side at a *seat*: a
face, an edge of that face, or a vertex. Its centre lies where the two
seats' offsets meet (the face's offset surface, the pipe about the edge,
the sphere about the vertex), and the round is the envelope of those
balls, piece by piece. A seat changes where the ball touches three seats
at once, a point found by one intersection:

- the contact on a face reaching the face's boundary edge: the seat moves
  to the edge (a cliff edge, or a shelf's rim);
- the ball on an edge coming down on the face beyond: the seat moves to
  that face (the edge tangent, the piece on the edge has no length: smooth
  overflow);
- the contact on an edge reaching the edge's end: the seat moves to the
  vertex.

At each change the two offsets the centre leaves and joins are tangent, so
the pieces meet G1 on one section. This is the one end condition of §4.3
for a contact that leaves its face: P2 finds the crossing and labels it
`RollOver` (face, edge, point); the strip runs on, re-seated, instead of
ending.

**Proof (P5).** Each piece is proved as the strips are, within the material
it stands in or the fill a concave round makes, and the run is proved
**clear**: every ball of it touches the solid only at its seats (none
holds anything nearer than its radius), checked on the spine with the
distance's Lipschitz bound between stations. A run that fails is refused
by name, as is a seat change this milestone does not build (a vertex seat,
a ball holding an edge on both sides at once).

### Decided by the maintainer

- **Non-local blends** (a strip reaching a face that is not its neighbour)
  are refused by name until M5.
- **Special-case work on the current path** is limited to regressions until
  M2. #877 continues on it.

## References

1. J. Vida, R. R. Martin, T. Várady. "A survey of blending methods that use
   parametric surfaces." *Computer-Aided Design* 26(5):341–365, 1994.
   doi:10.1016/0010-4485(94)90023-X.
2. B. K. Choi, S. Y. Ju. "Constant-radius blending in surface modelling."
   *Computer-Aided Design* 21(4):213–220, 1989.
   doi:10.1016/0010-4485(89)90046-8.
3. J. R. Rossignac, A. A. G. Requicha. "Offsetting operations in solid
   modelling." *Computer Aided Geometric Design* 3:129–148, 1986. Rounding
   and filleting as compositions of offsets.
4. S. Y. Ju. *Construction of blend surfaces in surface modelling.*
   Doctoral thesis, KAIST, 1989. Constant- and variable-radius edge blends.
5. T. Várady, A. Rockwood. "Vertex blending based on the setback split." In
   *Mathematical Methods for Curves and Surfaces*, Vanderbilt University
   Press, 1995, pp. 1–16.
6. T. Várady, A. Rockwood. "Geometric construction for setback vertex
   blending." *Computer-Aided Design* 29(6):413–425, 1997.
7. T. Várady, C. M. Hoffmann. "Vertex blending: problems and solutions." In
   *Mathematical Methods for Curves and Surfaces II*, 1998, pp. 501–527.
8. P. Salvi, T. Várady, A. Rockwood. "Ribbon-based transfinite surfaces."
   *Computer Aided Geometric Design*, 2014.
9. P. Salvi, T. Várady. "A multi-sided generalization of the C⁰ Coons
   patch." arXiv:2002.11347, 2020. T. Várady, P. Salvi, Gy. Karikó. "A
   multi-sided Bézier patch with a simple control structure." *Computer
   Graphics Forum*, 2016, doi:10.1111/cgf.12833.
10. J. A. Gregory. "N-sided surface patches." In *The Mathematics of
    Surfaces*, Oxford University Press, 1986.
11. P. Charrot, J. A. Gregory. "A pentagonal surface patch for computer
    aided geometric design." *Computer Aided Geometric Design* 1(1), 1984.
12. I. C. Braid. "Non-local blending of boundary models." *Computer-Aided
    Design* 29(2):89–100, 1997.
13. I. Stroud. *Boundary Representation Modelling Techniques.* Springer,
    2006. Blending in b-rep modellers.
14. SMLib fillet design, read from the Apache-2.0 sources in `usd-brep`
    (`source/SMLib`: `SmFilletExecutive`, `SmFilletCorner`,
    `SmFilletSolver`, `SmFilletIntersector`) and their Rust port in
    `solidcore` (`crates/solidcore/src/blend/`). Concepts taken: a whole-model
    pseudo-topology built before geometry; phased corner and edge passes;
    the offset-surface intersection as the section solver; pluggable
    cross-section generators; N × M vertex classes with a bevel-or-blend
    choice; "way long" sheets trimmed by intersection; one merge at the end.
15. A. P. Rockwood, J. C. Owen. "Blending surfaces in solid modeling." In
    *Geometric Modeling: Algorithms and New Trends*, SIAM, 1987.
16. C. M. Hoffmann, J. Hopcroft. "The potential method for blending
    surfaces and corners." In *Geometric Modeling: Algorithms and New
    Trends*, SIAM, 1987.

### Practice sources (public user documentation)

- [P1] Autodesk Fusion, Chamfer reference:
  https://help.autodesk.com/cloudhelp/ENU/Fusion-Model/files/SLD-REF-CHAMFER.htm
- [P2] Autodesk Fusion API, ChamferCornerTypes:
  https://help.autodesk.com/cloudhelp/ENU/Fusion-360-API/files/fusion_ChamferCornerTypes.htm
- [P3] PTC Creo 9, About Chamfer Transitions:
  https://support.ptc.com/help/creo/creo_pma/r9.0/usascii/part_modeling/part_modeling/About_Chamfer_Transitions.html
- [P4] Blender manual, Bevel modifier:
  https://docs.blender.org/manual/en/latest/modeling/modifiers/generate/bevel.html
- [P5] Blender manual, Bevel edges:
  https://docs.blender.org/manual/en/latest/modeling/meshes/editing/edge/bevel.html
- [P6] SOLIDWORKS 2024, Chamfer PropertyManager:
  https://help.solidworks.com/2024/english/SolidWorks/sldworks/r_chamfer_pm.htm
- [P7] Onshape, Fillet: https://cad.onshape.com/help/Content/fillet.htm;
  Chamfer: https://cad.onshape.com/help/Content/chamfer.htm; tech tip on
  blending fillets with Fill Surface:
  https://www.onshape.com/en/resource-center/tech-tips/how-to-blend-fillets-using-the-fill-surface-feature
- [P8] SOLIDWORKS 2024, Constant Size Fillets (setback parameters):
  https://help.solidworks.com/2024/english/SolidWorks/sldworks/r_constant_size_fillets.htm
- [P9] SOLIDWORKS 2024, FilletXpert overview:
  https://help.solidworks.com/2024/english/SolidWorks/sldworks/c_FilletXpert_Overview.htm
- [P10] Autodesk Fusion, Fillet reference:
  https://help.autodesk.com/cloudhelp/ENU/Fusion-Model/files/SLD-REF-FILLET.htm
- [P11] Autodesk Fusion API, FilletFeatureInput.isRollingBallCorner:
  https://help.autodesk.com/cloudhelp/ENU/Fusion-360-API/files/fusion_FilletFeatureInput_isRollingBallCorner.htm
- [P12] PTC Creo 9, About Round Transitions:
  https://support.ptc.com/help/creo/creo_pma/r9.0/usascii/part_modeling/part_modeling/About_Round_Transitions.html
- [P13] PTC Creo 9, Round Transition Types:
  https://support.ptc.com/help/creo/creo_pma/r9.0/usascii/part_modeling/part_modeling/Round_Transition_Types.html
- [P14] Siemens NX, Edge Blend: help copy at
  http://www2.me.rochester.edu/courses/ME204/nx_help/en_US/tdocExt/content/a/create_features_feat_edgeblend_dia.xml
  (read through search snippets; the site is offline), and
  https://learnnx.com/lesson/siemens-nx-edge-blend-stop-short-corner-setback/
- [P15] CATIA V5, Corner reshape (help copy):
  https://catiahelp.azurewebsites.net/English/Fm1UserMap/pdg-c-CornerReshape.htm
- [P16] Onshape, Corner break (sheet metal):
  https://cad.onshape.com/help/Content/sheetmetalcornerbreak.htm
- [P17] SOLIDWORKS 2024, What's Wrong / FeatureXpert:
  https://help.solidworks.com/2024/english/SolidWorks/sldworks/HIDD_NEW_WHATS_WRONG_AUTOFIX.htm
- [P18] Onshape, Error indicators:
  https://cad.onshape.com/help/Content/errorindicators.htm
- [P19] FreeCAD wiki, PartDesign Fillet: https://wiki.freecad.org/PartDesign_Fillet
- [P20] FreeCAD wiki, Part Fillet: https://wiki.freecad.org/Part_Fillet
- [P21] PTC Creo 9, About the Auto Round Feature:
  https://support.ptc.com/help/creo/creo_pma/r9.0/usascii/part_modeling/part_modeling/About_the_Auto_Round_Feature.html
- [P22] PTC Creo 9, Using Troubleshooter to View Unrounded Edges:
  https://support.ptc.com/help/creo/creo_pma/r9.0/usascii/part_modeling/part_modeling/Using_Troubleshooter_to_View_Unrounded_Edges.html
- [P23] Onshape forum, chamfer before fillet (user advice, not
  documentation):
  https://forum.onshape.com/discussion/21699/how-can-i-put-a-fillet-tail-on-my-chamfer-edge-like-this

- [P24] SOLIDWORKS 2024, Variable Size Fillets:
  https://help.solidworks.com/2024/English/SolidWorks/Sldworks/r_Variable_Size_Fillet.htm
- [P25] SOLIDWORKS 2021, FilletXpert Corner PropertyManager:
  https://help.solidworks.com/2021/english/SolidWorks/sldworks/hidd_fillet_mgr_corner.htm
- [P26] SOLIDWORKS API, IFeatureManager::FilletXpertMakeCorner (the
  corner types):
  https://help.solidworks.com/2018/English/api/sldworksapi/SolidWorks.Interop.sldworks~SolidWorks.Interop.sldworks.IFeatureManager~FilletXpertMakeCorner.html
- [P27] T-FLEX CAD 17, Overflow Processing of Edge Blend:
  https://tflex.com/help/eng/T-FLEX%20CAD/17/blendedges_overflowprocessing.htm
- [P28] Solid Edge (Parasolid), rounding overflow processing order:
  https://soliddna.com/SEHelp/ST5/EN/i_v/roundingoverflow1a.htm
- [P29] Siemens NX Open, EdgeBlendBuilder (the overflow resolution
  options: roll over smooth edges, roll onto edges, maintain blend and move
  sharp edges):
  https://docs.plm.automation.siemens.com/data_services/resources/nx/12/nx_api/custom/en_US/nxopen_python_ref/NXOpen.Features.EdgeBlendBuilder.html
- [P30] SOLIDWORKS 2022, Example: Overflow Type:
  https://help.solidworks.com/2022/english/SolidWorks/sldworks/c_example_overflow_type.htm
- [P31] SMLib manual, Fillets: https://docs.nvidia.com/smlib/manual/smlib/fillets
- [P52] Vendor API reference, the fillet feature's rolling-ball corner
  setting (the setback corner alone for asymmetric rounds).
- [P46] CadQuery, class reference (`Workplane.clean`, the `clean`
  parameter of `union` and `cut`, and `occ_impl.shapes.clean`):
  https://cadquery.readthedocs.io/en/latest/classreference.html
- [P47] build123d, direct API reference (`Shape.clean`):
  https://build123d.readthedocs.io/en/latest/direct_api_reference.html

No implementation source of any other kernel was read for this record.
