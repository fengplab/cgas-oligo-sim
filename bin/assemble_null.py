#!/usr/bin/env python3
"""Assemble one arm's null occupancy table from its shuffle simulations.

Shuffled oligos run through the same setup, simulation and extraction as the
observed panel, under the name <sequence_id>__sh<k> so their files never
collide with the oligo's own. extract_occupancy.py therefore writes that name
in its sequence_id column. This turns the per-replicate files back into the
long format CALL_SITES reads -

    sequence_id, shuffle_id, replicate, position, dwell_frac

- with sequence_id the ORIGINAL oligo, so each oligo is thresholded against
its own shuffles and nothing else.

Completeness is checked, not assumed. A null with a missing shuffle or a
missing replicate is still a perfectly readable table, and the percentile
taken from it would just be computed on less than was declared. So this
refuses unless every (oligo, shuffle) named in the null panel sheets has
exactly the declared replicates 1..R, every file belongs to this arm, nothing
outside the panel appears, and every replicate covers the same positions.
"""
from __future__ import annotations

import argparse
import os
import sys
from collections import defaultdict

import pandas as pd

OCC_COLS = ["sequence_id", "arm", "replicate", "position", "dwell_frac"]


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arm", required=True)
    ap.add_argument("--panel-sheets", nargs="+", required=True,
                    help="shuffle_panel.py sheets: sequence_id, shuffle, sim_id")
    ap.add_argument("--occupancy", nargs="+", required=True,
                    help="per-replicate occupancy files for this arm's shuffles")
    ap.add_argument("--replicates", type=int, required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    panel = pd.concat([pd.read_csv(p, sep="\t", dtype=str) for p in args.panel_sheets],
                      ignore_index=True)
    if panel["sim_id"].duplicated().any():
        die(f"null panel names a shuffle twice: "
            f"{panel.loc[panel['sim_id'].duplicated(), 'sim_id'].head().tolist()}")
    parent = dict(zip(panel["sim_id"], panel["sequence_id"]))
    shuffle = dict(zip(panel["sim_id"], panel["shuffle"].astype(int)))

    parts = []
    for f in args.occupancy:
        d = pd.read_csv(f, sep="\t")
        miss = [c for c in OCC_COLS if c not in d.columns]
        if miss:
            die(f"{f}: missing column(s) {miss}")
        parts.append(d[OCC_COLS])
    occ = pd.concat(parts, ignore_index=True)

    wrong_arm = sorted(set(occ["arm"]) - {args.arm})
    if wrong_arm:
        die(f"occupancy from arm(s) {wrong_arm} passed to the {args.arm!r} "
            "null; a threshold must come from its own arm's force field")
    stray = sorted(set(occ["sequence_id"]) - set(parent))
    if stray:
        die(f"occupancy for {len(stray)} id(s) not in the null panel, e.g. "
            f"{stray[:5]}")

    # A file passed twice duplicates every one of its rows; a replicate is
    # judged on unique (shuffle, replicate) pairs, not on row counts, since each
    # replicate carries one row per position.
    dup = occ.duplicated(["sequence_id", "replicate", "position"])
    if dup.any():
        d = occ.loc[dup, ["sequence_id", "replicate"]].drop_duplicates()
        die(f"{len(d)} (shuffle, replicate) pair(s) appear more than once, e.g. "
            f"{d.head(3).values.tolist()}: the same replicate was passed twice")

    want_reps = set(range(1, args.replicates + 1))
    reps = occ.groupby("sequence_id")["replicate"].apply(lambda s: set(s))
    problems = []
    for sim in sorted(parent):
        got = reps.get(sim, set())
        if got != want_reps:
            missing = sorted(want_reps - got)
            extra = sorted(got - want_reps)
            problems.append(f"{sim}: {len(got & want_reps)} of "
                            f"{args.replicates} replicates"
                            + (f", missing {missing[:5]}" if missing else "")
                            + (f", unexpected {extra[:5]}" if extra else ""))
    if problems:
        die(f"null for arm {args.arm!r} is incomplete - {len(problems)} "
            f"shuffle(s) do not have exactly replicates 1..{args.replicates}: "
            + "; ".join(problems[:5]) + (" ..." if len(problems) > 5 else ""))

    npos = occ.groupby(["sequence_id", "replicate"])["position"].nunique()
    by_oligo = defaultdict(set)
    for (sim, _rep), n in npos.items():
        by_oligo[parent[sim]].add(n)
    uneven = {o: sorted(v) for o, v in by_oligo.items() if len(v) > 1}
    if uneven:
        die(f"replicates of one oligo's shuffles cover different numbers of "
            f"positions: {dict(list(uneven.items())[:5])}")

    out = pd.DataFrame({
        "sequence_id": occ["sequence_id"].map(parent),
        "shuffle_id": occ["sequence_id"].map(shuffle),
        "replicate": occ["replicate"],
        "position": occ["position"],
        "dwell_frac": occ["dwell_frac"],
    }).sort_values(["sequence_id", "shuffle_id", "replicate", "position"])
    tmp = args.out + ".tmp"
    out.to_csv(tmp, sep="\t", index=False)
    os.replace(tmp, args.out)
    n_oligo = out["sequence_id"].nunique()
    print(f"[assemble_null] arm={args.arm}: {n_oligo} oligo(s) x "
          f"{out.groupby('sequence_id')['shuffle_id'].nunique().min()} "
          f"shuffle(s) x {args.replicates} replicate(s), {len(out):,} rows")


if __name__ == "__main__":
    main()
