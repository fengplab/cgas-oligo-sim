#!/usr/bin/env python3
"""Synthetic pilot tables with KNOWN variance components.

Every (shuffle, position) gets a true mean drawn with variance --between, and
every replicate adds noise with variance --within, so replicate_pilot.py's
estimates and its R-for-noise-share figures can be checked against the
values that generated the data: R_10% = within * 0.9 / (0.1 * between).
The observed oligo has --sites positions raised well above the null, so the
threshold calls have something stable to find.
"""
import argparse

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--replicates", type=int, default=50)
ap.add_argument("--shuffles", type=int, default=100)
ap.add_argument("--positions", type=int, default=60)
ap.add_argument("--within", type=float, default=0.01)
ap.add_argument("--between", type=float, default=0.0025)
ap.add_argument("--sites", type=int, default=4)
ap.add_argument("--seed", type=int, default=7)
ap.add_argument("--out-obs", required=True)
ap.add_argument("--out-null", required=True)
a = ap.parse_args()

rng = np.random.default_rng(a.seed)
sw, sb = np.sqrt(a.within), np.sqrt(a.between)

with open(a.out_null, "w") as fh:
    fh.write("sequence_id\tshuffle_id\treplicate\tposition\tdwell_frac\n")
    for s in range(1, a.shuffles + 1):
        mu = 0.3 + sb * rng.standard_normal(a.positions)
        for r in range(1, a.replicates + 1):
            x = mu + sw * rng.standard_normal(a.positions)
            for p in range(a.positions):
                fh.write(f"pilot\t{s}\t{r}\t{p + 1}\t{x[p]:.6f}\n")

with open(a.out_obs, "w") as fh:
    fh.write("sequence_id\tarm\treplicate\tposition\tdwell_frac\n")
    mu = 0.3 + sb * rng.standard_normal(a.positions)
    mu[10:10 + a.sites] += 8 * sb
    for r in range(1, a.replicates + 1):
        x = mu + sw * rng.standard_normal(a.positions)
        for p in range(a.positions):
            fh.write(f"pilot\tbaseline\t{r}\t{p + 1}\t{x[p]:.6f}\n")
