#!/usr/bin/env python3
"""Synthetic run directories for bin/check_run_health.py.

Each mode plants exactly one of the faults the checker is meant to catch, so a
test can assert it is caught and that the healthy mode is not flagged.
"""
import argparse
import json
import os

import numpy as np

RISE, HALF_WIDTH, PRO_R = 3.4, 5.0, 15.0


def duplex(n_bp):
    """(coords, rows) for a straight duplex: 3 beads per nucleotide, strand 2
    written with nt_index reversed, as merge_cg_system.py does."""
    xyz, rows = [], []
    for s in (1, 2):
        for n in range(1, n_bp + 1):
            z = (n - (n_bp + 1) / 2) * RISE
            y = HALF_WIDTH if s == 1 else -HALF_WIDTH
            for b in range(3):          # P, S, B stand-ins
                xyz.append([2.0 * b - 2.0, y, z])
                rows.append(("dna", n, s, 1))
    return np.array(xyz), rows


def protein(n_beads, seed):
    rng = np.random.default_rng(seed)
    v = rng.normal(size=(n_beads, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    return v * PRO_R * rng.random((n_beads, 1)) ** (1 / 3)


def build(mode, box, frames, n_bp, n_pro, seed):
    dna0, rows = duplex(n_bp)
    pro0 = protein(n_pro, seed)
    rows = rows + [("protein", "", "", 1)] * n_pro
    n = len(dna0) + n_pro
    coords = np.empty((frames, n, 3))
    nd = len(dna0)
    for f in range(frames):
        t = f / max(frames - 1, 1)
        dna = dna0.copy()
        if mode == "melting":
            # interior nucleotides of strand 2 pull away in y; the outermost
            # two pairs at each end are left alone so the terminal and interior
            # figures differ.
            for i, (role, ntv, s, _) in enumerate(rows[:nd]):
                if s == 2 and 3 <= ntv <= n_bp - 2:
                    dna[i, 1] -= 40.0 * t
        if mode == "across_boundary":
            # Bound, but on the far side of a periodic face: raw arithmetic puts
            # the protein most of a box away, minimum image puts it in contact.
            # The DNA sits at x ~ 0, so a protein just inside the far face is
            # a few angstrom from it across the boundary.
            centre = np.array([box - (HALF_WIDTH + 8.0), 0.0, 0.0])
        elif mode == "already_bound":
            centre = np.array([HALF_WIDTH + 8.0, 0.0, 0.0])
        elif mode == "bridging":
            # at the top end of the oligo, so the protein is within reach of
            # this copy and of the one a box-length up in z
            centre = np.array([0.0, 0.0, box / 2 - 1.0])
        else:
            # starts 70 A away, closes to touching at half-time, stays
            gap = 70.0 - 70.0 * min(t / 0.5, 1.0)
            centre = np.array([HALF_WIDTH + PRO_R + gap, 0.0, 0.0])
        coords[f, :nd, :] = dna
        coords[f, nd:, :] = pro0 + centre
    return coords, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--mode", required=True,
                    choices=["healthy", "melting", "bridging", "self_image",
                             "already_bound", "truncated", "dup_seed",
                             "dup_start", "no_traj", "across_boundary"])
    ap.add_argument("--box", type=float, default=550.0)
    ap.add_argument("--frames", type=int, default=50)
    ap.add_argument("--replicates", type=int, default=4)
    ap.add_argument("--n-bp", type=int, default=60)
    ap.add_argument("--n-protein", type=int, default=40)
    a = ap.parse_args()

    run = os.path.join(a.outdir, "genesis_cg_run")
    occ = os.path.join(a.outdir, "extract_occupancy")
    os.makedirs(run, exist_ok=True)
    os.makedirs(occ, exist_ok=True)
    geom_mode = "healthy" if a.mode in ("truncated", "dup_seed", "dup_start",
                                        "no_traj", "self_image") else a.mode
    box = a.box
    if a.mode == "self_image":
        # oligo nearly as long as the box, so the duplex meets its own image
        box = (a.n_bp - 1) * RISE + 30.0

    hdr = ("seed\tattempt\tquat_w\tquat_x\tquat_y\tquat_z\tcentre_x\tcentre_y\t"
           "centre_z\tmin_gap_angstrom\trequired_gap_angstrom\tbox_angstrom\t"
           "max_gap_angstrom")
    for r in range(a.replicates):
        stem = f"seqA_baseline_rep{r}"
        frames = a.frames // 2 if (a.mode == "truncated" and r == 0) else a.frames
        coords, rows = build(geom_mode, box, frames, a.n_bp, a.n_protein, 100 + r)
        if not (a.mode == "no_traj" and r == 0):
            np.savez_compressed(os.path.join(run, f"{stem}.npz"), coords=coords)
        open(os.path.join(run, f"{stem}.log"), "w").write("stub log\n")
        seed = 100 if a.mode == "dup_seed" else 100 + r
        cen = 0.0 if a.mode == "dup_start" else float(r)
        with open(os.path.join(run, f"{stem}_placement.tsv"), "w") as fh:
            fh.write(hdr + "\n")
            fh.write("\t".join(str(v) for v in (
                seed, 1, 1.0, 0.0, 0.0, 0.0, cen, 0.0, 0.0,
                60.0, 52.0, box, 80.0)) + "\n")
        json.dump({"sequence_id": "seqA", "arm": "baseline", "replicate": r,
                   "no_binding_events": False, "any_contact_frac": 0.3,
                   "frames_with_binding_frac": 0.2},
                  open(os.path.join(occ, f"{stem}_occupancy_summary.json"), "w"))

    with open(os.path.join(a.outdir, "bead_map.tsv"), "w") as fh:
        fh.write("bead_index\trole\tnt_index\tstrand\tcopy\n")
        for i, (role, ntv, s, cp) in enumerate(rows):
            fh.write(f"{i}\t{role}\t{ntv}\t{s}\t{cp}\n")
    print(f"{a.mode}: {a.replicates} replicates, {a.frames} frames, "
          f"box {box:g} A -> {a.outdir}")


if __name__ == "__main__":
    main()
