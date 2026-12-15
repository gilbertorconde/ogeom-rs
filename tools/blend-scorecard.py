#!/usr/bin/env python3
"""The blend scorecard: the stress tool's blend scenarios over a range of
seeds, each case sorted by outcome and timed.

    python3 tools/blend-scorecard.py run [--seeds 1-20] [--lanes 8]
        [--first-core 4] [--core-step 1] [--bin target/release/ogeom-stress]
        [--out DIR]
    python3 tools/blend-scorecard.py summary DIR

`run` builds nothing: build the release binary first with
`cargo build --release -p ogeom-stress`. It runs one seed per lane, each
lane a single thread pinned to its own core (taskset), lane k on core
first-core + k * core-step, writes each seed's case table to
DIR/seedN.tsv and prints the summary. `summary` prints it again from the
tables.

A refusal is sorted by its message:
- named, no fit: the request has no answer (the ball does not fit or
  cannot roll there), which any kernel refuses; where the faceblend
  oracle says a ball rolls there, the refusal counts as a gap instead;
- named, gap: the engine names a configuration it does not build yet;
- unnamed: anything else (a solver or boolean failure, a check).
The faceblend scenario counts a refusal where its oracle says no ball rolls
as `ok`, so its `ok` column includes right refusals.
"""

import argparse
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

SCENARIOS = ["blend", "fillet", "round", "rounded", "faceblend"]

NO_FIT = [
    r"no ball of radius .* rounds a corner",
    r"no ball of radius .* seats between these supports",
    r"does not touch both faces",
    r"lies wholly beyond the line the ball",
    r"(smaller than|matches) the round already on this crease",
]

GAP = [
    r"builds no round of this kind",
    r"a convex and a concave round",
    r"across a face that does not reach so far",
    r"rests on the far edge of the narrow face",
    r"two blends of the chain overlap",
    r"nearly fits the round already",
    r"crosses the face's seam, so the face would be cut",
    r"does not stay on the face all the way round",
    r"reach the round over stretches of the corner that do not overlap",
    r"closes on itself on the face over less than the whole run",
    r"was cut into do not run end to end",
    r"is not an edge of the piece of the face kept beside it",
    r"kept beside it does not run on from one to the other",
]


def classify(outcome, note):
    """ok, no-fit, gap, unnamed or bad. A no-fit refusal where the
    faceblend oracle says a ball rolls there is a gap: the oracle finds the
    ball the engine says does not exist."""
    if outcome == "ok":
        return "ok"
    if outcome in ("wrong", "invalid", "panic"):
        return "bad"
    if any(re.search(p, note) for p in NO_FIT):
        return "gap" if "(a ball rolls there)" in note else "no-fit"
    if any(re.search(p, note) for p in GAP):
        return "gap"
    return "unnamed"


def pct(values, q):
    if not values:
        return 0.0
    values = sorted(values)
    k = min(len(values) - 1, max(0, round(q * (len(values) - 1))))
    return values[k]


def read_tables(out):
    rows = []
    for name in sorted(os.listdir(out)):
        m = re.fullmatch(r"seed(\d+)\.tsv", name)
        if not m:
            continue
        with open(os.path.join(out, name)) as f:
            next(f)
            for line in f:
                key, outcome, seconds, note = line.rstrip("\n").split("\t", 3)
                rows.append((int(m.group(1)), key, outcome, float(seconds), note))
    return rows


def summary(out):
    rows = read_tables(out)
    seeds = sorted({r[0] for r in rows})
    print(f"seeds {seeds[0]}..{seeds[-1]} ({len(seeds)}), {len(rows)} cases\n")
    head = "| family | cases | ok | named, no fit | named, gap | unnamed | wrong or invalid | p50 s | p95 s | max s | over 5 s | over 30 s |"
    print(head)
    print("|" + "---|" * 12)
    families = SCENARIOS + ["all"]
    for fam in families:
        sel = [r for r in rows if fam == "all" or r[1].split("/")[0] == fam]
        if not sel:
            continue
        cls = [classify(r[2], r[4]) for r in sel]
        t = [r[3] for r in sel]
        n = lambda c: cls.count(c)
        print(
            f"| {fam} | {len(sel)} | {n('ok')} | {n('no-fit')} | {n('gap')} | {n('unnamed')} "
            f"| {n('bad')} | {pct(t, 0.5):.2f} | {pct(t, 0.95):.2f} | {max(t):.1f} "
            f"| {sum(x > 5 for x in t)} | {sum(x > 30 for x in t)} |"
        )
    print("\nslowest cases:")
    for r in sorted(rows, key=lambda r: -r[3])[:15]:
        print(f"  seed {r[0]} {r[1]} {r[3]:.1f}s {r[2]} {classify(r[2], r[4])}")
    print("\nunnamed refusals and bad cases:")
    for r in rows:
        c = classify(r[2], r[4])
        if c in ("unnamed", "bad"):
            print(f"  seed {r[0]} {r[1]} {r[3]:.1f}s [{c}] {r[4][:200]}")


def run(args):
    lo, _, hi = args.seeds.partition("-")
    seeds = list(range(int(lo), int(hi or lo) + 1))
    os.makedirs(args.out, exist_ok=True)

    def lane(k):
        for seed in seeds[k :: args.lanes]:
            cmd = [
                "taskset", "-c", str(args.first_core + k * args.core_step), args.bin,
                "--seed", str(seed), "--threads", "1",
                "--scenario", ",".join(SCENARIOS),
                "--tsv", os.path.join(args.out, f"seed{seed}.tsv"),
            ]
            with open(os.path.join(args.out, f"seed{seed}.log"), "w") as log:
                subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=False)
            print(f"seed {seed} done", file=sys.stderr, flush=True)

    with ThreadPoolExecutor(args.lanes) as pool:
        list(pool.map(lane, range(args.lanes)))
    summary(args.out)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--seeds", default="1-20")
    r.add_argument("--lanes", type=int, default=8)
    r.add_argument("--first-core", type=int, default=4)
    r.add_argument("--core-step", type=int, default=1)
    r.add_argument("--bin", default="target/release/ogeom-stress")
    r.add_argument("--out", default="blend-scorecard")
    s = sub.add_parser("summary")
    s.add_argument("out")
    args = p.parse_args()
    if args.cmd == "run":
        run(args)
    else:
        summary(args.out)


if __name__ == "__main__":
    main()
