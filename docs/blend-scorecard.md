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
