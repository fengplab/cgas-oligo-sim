#!/usr/bin/env python3
"""Report disagreements between the blueprint and the loop definitions.

Stage 1 reads insert.blueprint; stage 2 reads loops/all.loop. They must
describe the same rebuilt region, so every observed residue inside a loop span
is mobile in the blueprint and every residue outside every span is fixed.

When they disagreed, --merge-short-runs merged the loop file and
provenance.json but not the blueprint, so Remodel still saw two loops with a
one-residue fixed anchor between them and hinged the fold about it.

Prints one line per disagreement and exits 1 if there are any.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-dir", required=True)
    args = ap.parse_args()
    work = Path(args.work_dir)

    full_of: dict[str, int] = {}
    with (work / "numbering.tsv").open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["input_pose"]:
                full_of[row["input_pose"]] = int(row["full_pose"])

    covered: set[int] = set()
    for line in (work / "loops" / "all.loop").read_text().splitlines():
        parts = line.split()
        if parts and parts[0] == "LOOP":
            covered.update(range(int(parts[1]), int(parts[2]) + 1))

    bad = []
    for line in (work / "insert.blueprint").read_text().splitlines():
        parts = line.split()
        if not parts or parts[0] == "0":          # insertion line
            continue
        pose, mark = parts[0], parts[2]
        fp = full_of.get(pose)
        if fp is None:
            bad.append(f"blueprint pose {pose} is not in numbering.tsv")
            continue
        mobile = mark != "."
        inside = fp in covered
        if mobile != inside:
            bad.append(
                f"input pose {pose} (full pose {fp}) is "
                f"{'mobile' if mobile else 'fixed'} in the blueprint but "
                f"{'inside' if inside else 'outside'} every loop span")

    for line in bad:
        print(line)
    print(f"{len(bad)} disagreement(s)")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
