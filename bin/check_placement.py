#!/usr/bin/env python3
"""Check that a run's starting positions are where they were meant to be.

GENESIS_CG_RUN publishes one <prefix>_placement.tsv per replicate recording the
seed, the orientation, the realised minimum-image protein-DNA gap and the window
it was drawn from. This script reads them back and answers three questions a
campaign should not be launched without:

  1. Did every start satisfy its own recorded window? A start outside it means
     the placement and the record disagree, which invalidates the provenance.
  2. Did the run use the shell that was intended? --expect-max catches a run
     whose cg_start_shell_max was silently unset - the symptom that cost the
     first pilot 1,172 CPU hours, where starts were uniform in a 550 A box and
     82% of replicates never reached the DNA.
  3. With --occ-dir, what fraction of replicates actually bound? That is the
     number a replicate budget is built from.

Exits non-zero if any start is outside its window, if the window is not the
expected one, or if there is nothing to check - an empty directory is a failure
here, not an empty result.

Standard library only, so it runs wherever the placement records land.
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import statistics as st
import sys


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def read_placements(directory):
    """[(name, row)] for every published placement record under `directory`."""
    out = []
    for f in sorted(glob.glob(os.path.join(directory, "**", "*_placement.tsv"),
                              recursive=True)):
        with open(f, newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        if len(rows) != 1:
            die(f"{f}: expected exactly one placement row, found {len(rows)}")
        out.append((os.path.basename(f)[: -len("_placement.tsv")], rows[0]))
    return out


def bound_by_replicate(occ_dir):
    """{(sequence_id, arm, replicate): bound} from the occupancy summaries."""
    out = {}
    for f in glob.glob(os.path.join(occ_dir, "**", "*_summary.json"), recursive=True):
        with open(f) as fh:
            s = json.load(fh)
        out[(str(s["sequence_id"]), str(s["arm"]), int(s["replicate"]))] = \
            not s["no_binding_events"]
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--placement-dir", required=True,
                    help="published genesis_cg_run/")
    ap.add_argument("--occ-dir", help="published extract_occupancy/, for the bound rate")
    ap.add_argument("--expect-min", type=float,
                    help="angstrom; assert every record was drawn with this floor")
    ap.add_argument("--expect-max", type=float,
                    help="angstrom; assert every record was drawn on this shell. "
                         "Pass it to prove the run used cg_start_shell_max.")
    ap.add_argument("--expect-free", action="store_true",
                    help="assert the opposite: no shell was in force")
    args = ap.parse_args()

    if args.expect_free and args.expect_max is not None:
        die("--expect-free and --expect-max contradict each other")
    if not os.path.isdir(args.placement_dir):
        die(f"{args.placement_dir}: no such directory")
    recs = read_placements(args.placement_dir)
    if not recs:
        die(f"no *_placement.tsv under {args.placement_dir}. GENESIS_CG_RUN "
            "publishes one per replicate; a run older than that change kept the "
            "record only inside <prefix>.log")

    problems, gaps, attempts = [], [], []
    for name, r in recs:
        try:
            gap = float(r["min_gap_angstrom"])
            lo = float(r["required_gap_angstrom"])
        except (KeyError, ValueError) as e:
            die(f"{name}: unreadable placement record ({e})")
        hi_raw = r.get("max_gap_angstrom", "")
        hi = float(hi_raw) if hi_raw not in (None, "") else None
        gaps.append(gap)
        attempts.append(int(r["attempt"]))
        # 1. the start must satisfy the window it says it was drawn from
        if gap < lo:
            problems.append(f"{name}: start gap {gap:.1f} A below its floor {lo:g} A")
        if hi is not None and gap > hi:
            problems.append(f"{name}: start gap {gap:.1f} A above its shell {hi:g} A")
        # 2. the window must be the intended one
        if args.expect_min is not None and abs(lo - args.expect_min) > 1e-6:
            problems.append(f"{name}: floor {lo:g} A, expected {args.expect_min:g} A")
        if args.expect_max is not None and (hi is None or abs(hi - args.expect_max) > 1e-6):
            problems.append(f"{name}: shell {hi if hi is not None else 'unset'}, "
                            f"expected {args.expect_max:g} A")
        if args.expect_free and hi is not None:
            problems.append(f"{name}: shell {hi:g} A in force, expected none")

    shells = {r.get("max_gap_angstrom", "") for _, r in recs}
    print(f"[check_placement] {len(recs)} replicate(s)")
    print(f"  start gap: min {min(gaps):.1f} A, median {st.median(gaps):.1f} A, "
          f"max {max(gaps):.1f} A")
    print(f"  draws to place: median {st.median(attempts):.0f}, worst {max(attempts)}")
    print(f"  shell recorded: "
          f"{', '.join(sorted(s if s else 'none' for s in shells))}")

    if args.occ_dir:
        bound = bound_by_replicate(args.occ_dir)
        if not bound:
            die(f"no *_summary.json under {args.occ_dir}")
        hit = [bound[k] for k in bound]
        print(f"  bound: {sum(hit)}/{len(hit)} replicates "
              f"({100 * sum(hit) / len(hit):.0f}%)")

    if problems:
        shown = problems[:20]
        sys.stderr.write("ERROR: %d placement problem(s):\n  %s\n"
                         % (len(problems), "\n  ".join(shown)))
        if len(problems) > len(shown):
            sys.stderr.write(f"  ... and {len(problems) - len(shown)} more\n")
        sys.exit(1)
    print("[check_placement] OK: every start satisfied its recorded window")


if __name__ == "__main__":
    main()
