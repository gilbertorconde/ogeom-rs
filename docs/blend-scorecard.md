# Blend scorecard

How the blend operations (`fillet_edges`, chamfers, `blend_faces`,
`fillet_faces`) fare on the stress tool's blend scenarios, and how fast.
Re-run it after each blend change and add a row set below.

## Target

- Every case gives a valid solid, or a refusal by name that has no answer
  to give: a ball that does not fit or cannot roll there.
- A typical case under 1 s, the 95th percentile under 5 s, none over 30 s,
  in a release build.

## How to run it

```sh
cargo build --release -p ogeom-stress
python3 tools/blend-scorecard.py run --seeds 1-20 --lanes 8 --first-core 4 \
    --bin target/release/ogeom-stress --out <dir>
python3 tools/blend-scorecard.py summary <dir>
```

To compare two builds, run both at once. On a processor whose cores
differ (some share a core with a second thread, some run slower), give
them alternate cores with `--core-step 2`, one from `--first-core 0` and
the other from `--first-core 1`, so each lane's seeds run on the same kind
of core in both.

Each seed runs the scenarios `blend`, `fillet`, `round`, `rounded` and
`faceblend` (`ogeom-stress --seed N --threads 1 --scenario ... --tsv ...`),
one thread pinned to one core, eight seeds at once. A time is one case's
wall time on that core. The run takes about 30 minutes.

The columns:

- **ok**: a valid solid the oracle accepts. `faceblend` also counts a
  refusal where its oracle finds that no ball rolls.
- **named, no fit**: "no ball of radius r rounds a corner", "no ball seats
  between these supports", "does not touch both faces", "lies wholly beyond
  the line the ball would touch". Where the `faceblend` oracle says a ball
  rolls there, the refusal counts as a gap instead.
- **named, gap**: a configuration the engine names and does not build yet
  ("builds no round of this kind", "a convex and a concave round ...",
  "the ball nearly fits the round already on this crease", and the like).
- **unnamed**: any other refusal, such as a boolean that does not close or
  a face cut that fails.
- **wrong or invalid**: a wrong solid, an invalid one, or a panic.

The patterns live in `tools/blend-scorecard.py`.

## Results

### 0.23.5 (a6a9eebc), seeds 1 to 20

| family | cases | ok | named, no fit | named, gap | unnamed | wrong or invalid | p50 s | p95 s | max s | over 5 s | over 30 s |
|---|---|---|---|---|---|---|---|---|---|---|---|
| blend | 1200 | 1138 | 0 | 62 | 0 | 0 | 0.02 | 0.43 | 11.8 | 1 | 0 |
| fillet | 2800 | 2790 | 0 | 10 | 0 | 0 | 0.04 | 3.35 | 39.9 | 88 | 1 |
| round | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.02 | 0.11 | 0.2 | 0 | 0 |
| rounded | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.19 | 0.89 | 2.2 | 0 | 0 |
| faceblend | 2400 | 2292 | 24 | 76 | 8 | 0 | 0.10 | 16.16 | 647.3 | 251 | 60 |
| all | 8800 | 8620 | 24 | 148 | 8 | 0 | 0.06 | 2.88 | 647.3 | 340 | 61 |

No wrong or invalid result. Speed is the gap: 61 `faceblend` and `fillet`
cases take over 30 s, the slowest 647 s (seed 5 `faceblend/slanted/38`).
Almost all of them round a slanted drum's rim or a pipe-and-branch crease.
The refusals still to close are the 148 gaps (62 convex and concave rounds
at one vertex on fused boxes, 33 near fits of an old round, 32 "builds no
round of this kind") and the 8 unnamed ones (7 `fillet_faces` face cuts, 1
boolean that does not close).

### With the sparse loop factor and sections shared across retries, seeds 1 to 20

| family | cases | ok | named, no fit | named, gap | unnamed | wrong or invalid | p50 s | p95 s | max s | over 5 s | over 30 s |
|---|---|---|---|---|---|---|---|---|---|---|---|
| blend | 1200 | 1138 | 0 | 62 | 0 | 0 | 0.02 | 0.43 | 11.5 | 1 | 0 |
| fillet | 2800 | 2790 | 0 | 10 | 0 | 0 | 0.04 | 3.09 | 29.2 | 89 | 0 |
| round | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.02 | 0.11 | 0.2 | 0 | 0 |
| rounded | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.18 | 0.87 | 2.2 | 0 | 0 |
| faceblend | 2400 | 2292 | 24 | 76 | 8 | 0 | 0.10 | 12.36 | 271.1 | 244 | 40 |
| all | 8800 | 8620 | 24 | 148 | 8 | 0 | 0.06 | 2.67 | 271.1 | 334 | 40 |

Every case has the same outcome as on 0.23.5. The cases' total time went
from 10230 s to 7766 s, the slowest case from 647 s to 271 s, and the
cases over 30 s from 61 to 40, all of them `faceblend`. What is left is
mostly the boolean that applies a round's marched band: its retries at a
confusion ten and a hundred times wider each march slower than the first
attempt (three times the walk, twenty times the touch solves), and a
pipe-and-branch band boolean that builds at once still spends 10 to 40 s
marching its sections.

### With arcs of one closed crease rounded as one band, seeds 1 to 20

Run against main at the same time, each on six cores of its own: main
first, then this change.

| family | cases | ok | named, no fit | named, gap | unnamed | wrong or invalid | p50 s | p95 s | max s | over 5 s | over 30 s |
|---|---|---|---|---|---|---|---|---|---|---|---|
| blend | 1200 | 1138 | 0 | 62 | 0 | 0 | 0.02 | 0.46 | 11.0 | 1 | 0 |
| fillet | 2800 | 2790 | 0 | 10 | 0 | 0 | 0.04 | 2.88 | 28.4 | 85 | 0 |
| round | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.02 | 0.11 | 0.2 | 0 | 0 |
| rounded | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.18 | 0.90 | 2.4 | 0 | 0 |
| faceblend | 2400 | 2292 | 24 | 76 | 8 | 0 | 0.10 | 12.01 | 218.3 | 239 | 37 |
| all | 8800 | 8620 | 24 | 148 | 8 | 0 | 0.06 | 2.51 | 218.3 | 325 | 37 |

| family | cases | ok | named, no fit | named, gap | unnamed | wrong or invalid | p50 s | p95 s | max s | over 5 s | over 30 s |
|---|---|---|---|---|---|---|---|---|---|---|---|
| blend | 1200 | 1138 | 0 | 62 | 0 | 0 | 0.02 | 0.47 | 11.1 | 1 | 0 |
| fillet | 2800 | 2796 | 0 | 4 | 0 | 0 | 0.04 | 2.76 | 28.9 | 79 | 0 |
| round | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.02 | 0.13 | 0.3 | 0 | 0 |
| rounded | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.20 | 0.93 | 2.4 | 0 | 0 |
| faceblend | 2400 | 2292 | 24 | 76 | 8 | 0 | 0.11 | 3.64 | 225.5 | 102 | 18 |
| all | 8800 | 8626 | 24 | 142 | 8 | 0 | 0.06 | 2.01 | 225.5 | 182 | 18 |

No case that built on main changes outcome. Six `fillet/cross-bores`
cases that main refused by name ("builds no round of this kind") now
build: they ask two or three arcs of one closed crease where the bores
cross. The cases' total time went from 7784 s to 5365 s, `faceblend` p95
from 12.0 s to 3.6 s, and the cases over 30 s from 37 to 18.

The round of a slanted drum's rim was the slow part: the wall's seam splits
the rim in two arcs, and a band per arc, each running the whole rim, left
the boolean slivers it never resolved. What is left over 30 s is mostly
`blend_faces` itself on leaning drums and pipe-and-branch creases: it asks
whether another face reaches into the rolling balls by projecting points
onto B-spline faces, station by station, which takes 70 to 80% of those
cases. The boolean's retries at a widened confusion cost about 270 s over
all 8800 cases. They are not removed: 108 of them build a result that is
kept.

### With the ball's clearance read from the last measured station, seeds 1 to 20

Run against main at the same time, eight lanes each on alternate cores:
main first, then this change.

| family | cases | ok | named, no fit | named, gap | unnamed | wrong or invalid | p50 s | p95 s | max s | over 5 s | over 30 s |
|---|---|---|---|---|---|---|---|---|---|---|---|
| blend | 1200 | 1138 | 0 | 62 | 0 | 0 | 0.02 | 0.46 | 12.5 | 1 | 0 |
| fillet | 2800 | 2796 | 0 | 4 | 0 | 0 | 0.04 | 2.87 | 31.2 | 79 | 1 |
| round | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.02 | 0.12 | 0.3 | 0 | 0 |
| rounded | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.20 | 0.93 | 2.4 | 0 | 0 |
| faceblend | 2400 | 2292 | 24 | 76 | 8 | 0 | 0.10 | 3.51 | 200.2 | 98 | 16 |
| all | 8800 | 8626 | 24 | 142 | 8 | 0 | 0.06 | 1.92 | 200.2 | 178 | 17 |

| family | cases | ok | named, no fit | named, gap | unnamed | wrong or invalid | p50 s | p95 s | max s | over 5 s | over 30 s |
|---|---|---|---|---|---|---|---|---|---|---|---|
| blend | 1200 | 1138 | 0 | 62 | 0 | 0 | 0.03 | 0.47 | 12.0 | 1 | 0 |
| fillet | 2800 | 2796 | 0 | 4 | 0 | 0 | 0.04 | 3.13 | 31.5 | 86 | 1 |
| round | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.02 | 0.15 | 0.3 | 0 | 0 |
| rounded | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.21 | 0.96 | 2.4 | 0 | 0 |
| faceblend | 2400 | 2292 | 24 | 76 | 8 | 0 | 0.11 | 3.46 | 165.2 | 86 | 6 |
| all | 8800 | 8626 | 24 | 142 | 8 | 0 | 0.07 | 2.10 | 165.2 | 173 | 7 |

No case changes outcome. The cases' total time went from 5167 s to
4267 s, the slowest case from 200 s to 165 s, and the `faceblend` cases
over 30 s from 16 to 6. The small rises in the other families do not hold
up: the twelve cases that lost most here took the same time on both
builds, to within 2%, when run in pairs with the cores swapped.

`blend_faces` asks whether another face of the solid reaches into the
rolling ball at each station of the round. A face's distance changes no
faster than the ball's centre moves, so a station whose clearance from the
last one measured, less the distance between their centres, already
clears the ball is not measured again. Where a face does stand close, a
measurement was spending half its time asking which of its 64 fixed seed
points lie inside the face; it now asks that once per face. What is left
over 30 s: a leaning drum's boolean that does not close (165 s, refused),
two leaning and tee rounds whose own faces stand close to the ball all
along, and slanted drums and tees whose band boolean seeds thousands of
touch solves along a band edge tangent to a face.

### With a touch solve's Jacobian measured only where it steps, seeds 1 to 20

Run against main at the same time, eight lanes each on alternate cores:
main first, then this change.

| family | cases | ok | named, no fit | named, gap | unnamed | wrong or invalid | p50 s | p95 s | max s | over 5 s | over 30 s |
|---|---|---|---|---|---|---|---|---|---|---|---|
| blend | 1200 | 1138 | 0 | 62 | 0 | 0 | 0.03 | 0.49 | 12.2 | 1 | 0 |
| fillet | 2800 | 2796 | 0 | 4 | 0 | 0 | 0.04 | 3.12 | 32.7 | 93 | 1 |
| round | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.02 | 0.14 | 0.3 | 0 | 0 |
| rounded | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.21 | 0.96 | 2.5 | 0 | 0 |
| faceblend | 2400 | 2292 | 24 | 76 | 8 | 0 | 0.10 | 3.31 | 165.6 | 80 | 6 |
| all | 8800 | 8626 | 24 | 142 | 8 | 0 | 0.07 | 2.08 | 165.6 | 174 | 7 |

| family | cases | ok | named, no fit | named, gap | unnamed | wrong or invalid | p50 s | p95 s | max s | over 5 s | over 30 s |
|---|---|---|---|---|---|---|---|---|---|---|---|
| blend | 1200 | 1138 | 0 | 62 | 0 | 0 | 0.03 | 0.48 | 12.3 | 1 | 0 |
| fillet | 2800 | 2796 | 0 | 4 | 0 | 0 | 0.04 | 3.10 | 29.7 | 87 | 0 |
| round | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.02 | 0.14 | 0.3 | 0 | 0 |
| rounded | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.21 | 0.95 | 2.5 | 0 | 0 |
| faceblend | 2400 | 2292 | 24 | 76 | 8 | 0 | 0.11 | 3.33 | 144.4 | 84 | 5 |
| all | 8800 | 8626 | 24 | 142 | 8 | 0 | 0.07 | 2.06 | 144.4 | 172 | 5 |

No case changes outcome. The cases' total time went from 4230 s to
4122 s, the slowest case from 166 s to 144 s, and the cases over 30 s from
7 to 5. In pairs on one core's two threads, a slanted drum's round went
from 30.9 s to 23.0 s and a pipe-and-branch round from 118.4 s to 101.2 s.

Where a band edge runs tangent to a face, the band boolean solves for a
touch from hundreds of samples along it. Each solve's line search measures
many trial points and steps onto few, and it measured the Jacobian, five
more evaluations of both surfaces, at every one. It now measures it only
where it steps. The iteration is the same, so every touch is the same to
the bit. What is left over 30 s: the leaning drum's boolean that does not
close (144 s, refused), leaning and tee rounds whose own faces stand close
to the ball all along, and a pipe-and-branch crease round. Along a tangent
band edge the solves themselves are still many: each sample's solve lands
on the same rejected point.

### With a signed corner closed beside a concave edge left sharp, seeds 1 to 20

| family | cases | ok | named, no fit | named, gap | unnamed | wrong or invalid | p50 s | p95 s | max s | over 5 s | over 30 s |
|---|---|---|---|---|---|---|---|---|---|---|---|
| blend | 1200 | 1150 | 0 | 50 | 0 | 0 | 0.03 | 0.79 | 14.6 | 6 | 0 |
| fillet | 2800 | 2796 | 0 | 4 | 0 | 0 | 0.04 | 3.36 | 28.6 | 94 | 0 |
| round | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.02 | 0.16 | 0.3 | 0 | 0 |
| rounded | 1200 | 1200 | 0 | 0 | 0 | 0 | 0.22 | 1.45 | 19.1 | 10 | 0 |
| faceblend | 2400 | 2336 | 24 | 40 | 0 | 0 | 0.10 | 3.78 | 75.6 | 90 | 3 |
| all | 8800 | 8682 | 24 | 94 | 0 | 0 | 0.07 | 2.30 | 75.6 | 200 | 3 |

Against main at 068f60ef, run beside it on the alternate cores: 12
`blend/boxes` cases go from a named gap to ok and no case changes for the
worse. They round a convex and a concave edge at a vertex whose third edge,
left sharp, is concave (#1625). Of that class 14 stay named gaps: 3 whose
corner patch misses the fit target, and 11 the planar engine declines
before the corner (a face set back past one of its sides on boxes leaning
far from square), now named by what does not fit.
