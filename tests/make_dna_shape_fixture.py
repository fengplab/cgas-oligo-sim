#!/usr/bin/env python3
"""A CG duplex with a geometry we chose, so dna_shape.py can be checked against it.

Builds a .gro/.itp pair shaped like genesis_cg_tool's output but with the
helical axis laid out by hand: either perfectly straight, or bent by exactly
--bend-per-bp degrees at every base pair, all in one plane. The analysis must
recover 0 and --bend-per-bp respectively; a real build can only ever be
checked against itself.

Bead layout per nucleotide matches the real tool: DS and DB for the first
residue of a strand, then DP, DS, DB for the rest. Base beads sit ON the axis
(dna_shape.py takes base-bead midpoints as the axis), and sugar beads are
offset to either side so the base-pair frame is well defined.
"""
from __future__ import annotations

import argparse
import math

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seq", default="ACGT" * 8, help="top-strand sequence")
    ap.add_argument("--bend-per-bp", type=float, default=0.0,
                    help="degrees of axis bend at every base pair")
    ap.add_argument("--rise", type=float, default=3.4, help="angstrom per base pair")
    ap.add_argument("--k-axis", type=float, default=500.0,
                    help="force constant on every DS-DP-DS angle")
    ap.add_argument("--out-prefix", required=True, help="writes <prefix>_cg.gro/.itp")
    args = ap.parse_args()

    seq = args.seq.upper()
    n = len(seq)
    if n < 4:
        raise SystemExit("--seq needs at least 4 bases")
    if any(c not in COMP for c in seq):
        raise SystemExit("--seq must be ACGT only")

    # Axis in the xz plane, turning by bend-per-bp at each base pair.
    axis, ang, pos = [], 0.0, (0.0, 0.0)
    step = math.radians(args.bend_per_bp)
    for i in range(n):
        axis.append((pos[0], 0.0, pos[1]))
        pos = (pos[0] + args.rise * math.sin(ang), pos[1] + args.rise * math.cos(ang))
        ang += step
    # Sugars offset along y, so the base-pair frame has a defined direction.
    off = 5.0

    beads = []          # (chain, res, resname, bead, x, y, z)
    for i, b in enumerate(seq):
        x, _, z = axis[i]
        if i:
            beads.append((1, i + 1, "D" + b, "DP", x, -off - 1.0, z - args.rise / 2))
        beads.append((1, i + 1, "D" + b, "DS", x, -off, z))
        beads.append((1, i + 1, "D" + b, "DB", x, 0.0, z))
    for j in range(n):
        i = n - 1 - j                      # strand 2 runs antiparallel
        x, _, z = axis[i]
        b = COMP[seq[i]]
        if j:
            beads.append((2, j + 1, "D" + b, "DP", x, off + 1.0, z + args.rise / 2))
        beads.append((2, j + 1, "D" + b, "DS", x, off, z))
        beads.append((2, j + 1, "D" + b, "DB", x, 0.0, z))

    with open(f"{args.out_prefix}_cg.gro", "w") as fh:
        fh.write(f"dna_shape fixture bend={args.bend_per_bp}\n{len(beads)}\n")
        for k, (_c, res, resn, bead, x, y, z) in enumerate(beads, start=1):
            fh.write(f"{res:>5}{resn:>5}{bead:>5}{k:>5}"
                     f"{x / 10:8.3f}{y / 10:8.3f}{z / 10:8.3f}\n")
        fh.write("  50.000  50.000  50.000\n")

    idx = {}
    for k, (c, res, _rn, bead, *_r) in enumerate(beads, start=1):
        idx[(c, res, bead)] = k
    lines = ["[ moleculetype ]", "fixture 3", "", "[ atoms ]"]
    chain = 0
    for k, (c, res, resn, bead, *_r) in enumerate(beads, start=1):
        if c != chain:
            chain = c
            lines.append(f"; +INFO+ CHAIN:      {c}     SEGNAME:  DNA{c}")
        lines.append(f"{k:>10} {bead:>4} {res:>9} {resn:>4} {bead:>4} "
                     f"{1:>4} {0.0:>8.3f} {100.0:>8.3f}")
    lines += ["", "[ angles ]"]
    for c in (1, 2):
        for res in range(1, n):
            a, b, d = (c, res, "DS"), (c, res + 1, "DP"), (c, res + 1, "DS")
            lines.append(f"{idx[a]:>10}{idx[b]:>10}{idx[d]:>10}    1"
                         f"     1.1000E+02     {args.k_axis:.4E}")
        for res in range(1, n + 1):
            if (c, res, "DP") in idx:
                lines.append(f"{idx[(c, res, 'DP')]:>10}{idx[(c, res, 'DS')]:>10}"
                             f"{idx[(c, res, 'DB')]:>10}    1"
                             f"     1.0000E+02     6.0000E+02")
    lines.append("")
    open(f"{args.out_prefix}_cg.itp", "w").write("\n".join(lines) + "\n")
    print(f"[fixture] {n} bp, bend {args.bend_per_bp} deg/bp -> {args.out_prefix}_cg.*")


if __name__ == "__main__":
    main()
