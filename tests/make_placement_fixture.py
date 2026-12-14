#!/usr/bin/env python3
"""A merged .gro and bead map shaped like GENESIS_SETUP's output, overlapping.

DNA: a straight rod of --dna-beads beads along z, 3.3 A apart, from the
origin - where build_dna.jl puts it. Protein: a compact cluster of
--protein-beads beads around the origin, so it starts inside the DNA, as the
first real run did. The box line is --box (angstrom), written in nm.
"""
import argparse
import math

ap = argparse.ArgumentParser()
ap.add_argument("--dna-beads", type=int, default=120)
ap.add_argument("--protein-beads", type=int, default=60)
ap.add_argument("--protein-radius", type=float, default=20.0)
ap.add_argument("--box", type=float, required=True)
ap.add_argument("--out-gro", required=True)
ap.add_argument("--out-map", required=True)
a = ap.parse_args()

rows = []
for i in range(a.dna_beads):
    rows.append(("DA", "DS", 0.0, 2.0 * math.sin(i), 3.3 * i, "dna"))
golden = math.pi * (3 - math.sqrt(5))
for i in range(a.protein_beads):          # points spread through a ball
    r = a.protein_radius * ((i + 1) / a.protein_beads) ** (1 / 3)
    y = 1 - 2 * (i + 0.5) / a.protein_beads
    rr = math.sqrt(1 - y * y)
    t = golden * i
    rows.append(("ALA", "CA", r * rr * math.cos(t), r * y, r * rr * math.sin(t),
                 "protein"))

with open(a.out_gro, "w") as fh:
    fh.write("placement fixture\n%d\n" % len(rows))
    for k, (res, bead, x, y, z, _) in enumerate(rows, 1):
        fh.write("%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n" % (k, res, bead, k % 100000,
                                                      x / 10, y / 10, z / 10))
    b = a.box / 10
    fh.write("%10.5f%10.5f%10.5f\n" % (b, b, b))
with open(a.out_map, "w") as fh:
    fh.write("bead_index\trole\tnt_index\tstrand\tcopy\n")
    for k, row in enumerate(rows):
        fh.write("%d\t%s\t\t\t1\n" % (k, row[5]))
