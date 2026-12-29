#!/usr/bin/env python3
"""Turn a smoke run into the distributions that set contact_cutoff and
footprint_min, instead of leaving them at round numbers.

nextflow.config marks contact_cutoff UNVERIFIED, and footprint_min has never
been calibrated against anything. Both gate every occupancy number downstream,
so a guess there propagates silently into every result. This reads a smoke
run's trajectories and reports:

  1. The protein-DNA contact-distance distribution, which is what a contact
     cutoff has to be chosen against.
  2. The footprint-size distribution - the longest contiguous run of contacted
     nucleotides - at each candidate cutoff. Footprint depends on the cutoff,
     so the two cannot be chosen independently.
  3. The occupancy surface over the (contact_cutoff x footprint_min) grid: what
     the pipeline's headline number would have been at each pair. That is the
     decision-relevant output - a threshold the result is insensitive to needs
     no agonising, and one it is sensitive to needs an argument.

It chooses nothing. It prints what each choice would produce.

SHARED LOGIC, NOT COPIED LOGIC. The run-detection and trajectory reading come
from extract_occupancy by import, so this cannot drift from what the pipeline
actually computes. Only the sweep is new: the set of contacted nucleotides
depends on the cutoff alone, and footprint_min is applied to that set
afterwards, so one neighbour query at the largest cutoff yields every smaller
one and every footprint for free.

A NOTE ON PERIODIC BOUNDARIES. extract_occupancy builds its neighbour tree on
raw coordinates, with no minimum-image convention, so a protein that has
wandered across a periodic boundary and bound a copy of the DNA is scored as
not in contact. This script reports contact both ways and the size of the
disagreement. It does not change the pipeline: whether that is a defect or the
intended behaviour is a scientific question, and the number is reported so it
can be answered from data rather than assumed either way.

INTERFACE RMSD IS NOT HERE, deliberately. cluster_poses.py --report-only
already emits pairwise-RMSD percentiles and a nine-point cutoff sweep, so
rmsd_cutoff needs wiring, not new arithmetic. It runs on the POSE arm's inputs
(the --poses samplesheet), which a simulation smoke run does not produce: the
two contacts schemas differ (cluster_poses wants site_id/position,
extract_occupancy writes sequence_id/arm/replicate/nt_position) and no step
converts a trajectory into a pose npz. See the README.
"""
from __future__ import annotations

import argparse
import csv
import glob
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def _extract_occupancy():
    """Import extract_occupancy for its run detection and trajectory reader.

    Imported by path rather than by name so this works whatever the working
    directory is, and safe because that module guards main() behind
    __name__ == '__main__' and imports scipy inside main.
    """
    path = os.path.join(HERE, "extract_occupancy.py")
    if not os.path.exists(path):
        die(f"{path} not found; this script shares its logic rather than copying it")
    spec = importlib.util.spec_from_file_location("extract_occupancy", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    for fn in ("contiguous_runs", "load_frames"):
        if not hasattr(mod, fn):
            die(f"extract_occupancy has no {fn}(); the shared logic has moved")
    return mod


def read_bead_map(path: str):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        die(f"{path} is empty")
    need = {"bead_index", "role", "nt_index", "copy"}
    missing = need - set(rows[0])
    if missing:
        die(f"{path} is missing column(s): {', '.join(sorted(missing))}")
    rows.sort(key=lambda r: int(r["bead_index"]))
    if [int(r["bead_index"]) for r in rows] != list(range(len(rows))):
        die(f"{path}: bead_index must be 0..N-1 with no gaps")
    role = np.array([r["role"] for r in rows])
    nt = np.array([int(r["nt_index"]) if r["nt_index"] not in ("", "nan", "NA")
                   else -1 for r in rows])
    copy = np.array([int(float(r["copy"])) if r["copy"] not in ("", "nan", "NA")
                     else 1 for r in rows])
    return role, nt, copy


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True, help="published genesis_cg_run/")
    ap.add_argument("--bead-map", required=True)
    ap.add_argument("--box-angstrom", type=float, required=True,
                    help="only used for the minimum-image comparison")
    ap.add_argument("--equil-frac", type=float, default=0.2,
                    help="must match params.equil_frac, or the surface below is "
                         "not the surface the pipeline would produce")
    ap.add_argument("--cutoffs", type=float, nargs="+",
                    default=[8.0, 10.0, 12.0, 14.0, 16.0],
                    help="candidate contact_cutoff values, angstrom")
    ap.add_argument("--footprints", type=int, nargs="+",
                    default=[4, 6, 8, 10, 12, 14, 16],
                    help="candidate footprint_min values, nucleotides")
    ap.add_argument("--raw-contacts", action="store_true",
                    help="build the neighbour search on raw coordinates, as "
                         "extract_occupancy did before it took the minimum-image "
                         "convention. Pass it only to reproduce an older run; "
                         "otherwise the surface would predict behaviour the "
                         "pipeline no longer has.")
    ap.add_argument("--max-trajectories", type=int, default=40,
                    help="cap the trajectories read; 0 reads all")
    ap.add_argument("--out-grid", help="TSV of the occupancy surface")
    ap.add_argument("--out-distances", help="TSV of per-frame contact distances")
    a = ap.parse_args()

    if not 0 <= a.equil_frac < 1:
        die(f"--equil-frac must be in [0,1), got {a.equil_frac}")
    if a.box_angstrom <= 0:
        die("--box-angstrom must be > 0")
    if any(c <= 0 for c in a.cutoffs):
        die("--cutoffs must all be > 0")
    if any(f < 1 for f in a.footprints):
        die("--footprints must all be >= 1")
    cutoffs = sorted(set(a.cutoffs))
    footprints = sorted(set(a.footprints))

    eo = _extract_occupancy()
    from scipy.spatial import cKDTree

    # Match extract_occupancy's convention, or this surface predicts a pipeline
    # that no longer exists. The raw-versus-minimum-image comparison reported
    # below is separate: it measures how far apart the two conventions are on
    # this run, whichever one the sweep uses.
    use_min_image = not a.raw_contacts
    box_edge = float(a.box_angstrom)
    if use_min_image and max(cutoffs) >= box_edge / 2:
        die(f"the largest --cutoffs value ({max(cutoffs):g} A) must be under "
            f"half the box ({box_edge / 2:g} A)")

    def fold(arr):
        if not use_min_image:
            return arr
        w = np.mod(arr, box_edge)
        w[w >= box_edge] = 0.0
        return w

    role, nt, copy = read_bead_map(a.bead_map)
    dna_rows = np.where(role == "dna")[0]
    pro_rows = np.where(role == "protein")[0]
    if dna_rows.size == 0 or pro_rows.size == 0:
        die("bead map needs both dna and protein beads")
    if (nt[dna_rows] < 1).any():
        die("every dna bead needs an nt_index >= 1")
    n_nt = int(nt[dna_rows].max())
    copies = sorted({int(c) for c in copy[pro_rows]})

    trajs = sorted(glob.glob(os.path.join(a.run_dir, "**", "*.dcd"), recursive=True)
                   + glob.glob(os.path.join(a.run_dir, "**", "*.npz"), recursive=True))
    if not trajs:
        die(f"no *.dcd or *.npz under {a.run_dir}")
    if a.max_trajectories:
        trajs = trajs[: a.max_trajectories]

    rmax = max(cutoffs)
    # bound[c][fp] = frames with >=1 binding event, summed over replicates
    bound = {c: {fp: 0 for fp in footprints} for c in cutoffs}
    contact_frames = {c: 0 for c in cutoffs}
    foot_sizes = {c: [] for c in cutoffs}
    n_frames_total = 0
    mindist_raw, mindist_mic = [], []
    disagree = 0
    per_frame_rows = []

    for tp in trajs:
        coords = eo.load_frames(tp, len(role))
        if coords.ndim != 3 or coords.shape[1] != len(role):
            die(f"{tp}: expected (frames, {len(role)}, 3), got {coords.shape}")
        if not np.isfinite(coords).all():
            die(f"{tp}: trajectory contains non-finite coordinates")
        start = int(round(coords.shape[0] * a.equil_frac))
        frames = coords[start:]
        stem = os.path.basename(tp).rsplit(".", 1)[0]
        for fi, xyz in enumerate(frames):
            n_frames_total += 1
            dna_xyz = xyz[dna_rows]
            tree = (cKDTree(fold(dna_xyz), boxsize=box_edge) if use_min_image
                    else cKDTree(dna_xyz))
            # distance per protein bead to its nearest DNA bead
            # Both conventions, measured explicitly so the comparison below
            # is independent of whichever one the sweep is using.
            sep = xyz[pro_rows][:, None, :] - dna_xyz[None, :, :]
            raw_min = float(np.sqrt((sep * sep).sum(-1)).min())
            sep -= box_edge * np.round(sep / box_edge)
            mic_min = float(np.sqrt((sep * sep).sum(-1)).min())
            mindist_raw.append(raw_min)
            mindist_mic.append(mic_min)
            if abs(raw_min - mic_min) > 1e-6:
                disagree += 1
            per_frame_rows.append({"replicate_stem": stem, "frame": fi + start,
                                   "min_dist_raw": round(raw_min, 3),
                                   "min_dist_min_image": round(mic_min, 3)})

            # one neighbour query at the largest cutoff serves every cutoff
            hits = tree.query_ball_point(fold(xyz[pro_rows]), r=rmax)
            for c in cutoffs:
                touched_by_copy = {}
                for bi, sub in zip(pro_rows, hits):
                    if not sub:
                        continue
                    cid = int(copy[bi])
                    sep = dna_xyz[sub] - xyz[bi]
                    if use_min_image:
                        sep -= box_edge * np.round(sep / box_edge)
                    dd = np.linalg.norm(sep, axis=1)
                    keep = [j for j, dist in zip(sub, dd) if dist <= c]
                    if keep:
                        touched_by_copy.setdefault(cid, set()).update(
                            int(nt[dna_rows[j]]) for j in keep)
                if not touched_by_copy:
                    continue
                contact_frames[c] += 1
                best = 0
                for cid in copies:
                    nts = touched_by_copy.get(cid)
                    if not nts:
                        continue
                    runs = eo.contiguous_runs(np.array(sorted(nts)))
                    lo, hi = max(runs, key=lambda r: r[1] - r[0])
                    best = max(best, hi - lo + 1)
                foot_sizes[c].append(best)
                for fp in footprints:
                    if best >= fp:
                        bound[c][fp] += 1

    if n_frames_total == 0:
        die("no analysed frames; is --equil-frac too large?")
    print(f"[calibrate] {len(trajs)} trajectory/trajectories, {n_frames_total} "
          f"analysed frames, duplex {n_nt} nt, equil_frac {a.equil_frac:g}")

    print("\n== 1. Protein-DNA contact distance (nearest bead pair, per frame) ==")
    raw = np.array(mindist_raw)
    for q in (0, 1, 5, 10, 25, 50):
        print(f"  p{q:<3} {np.percentile(raw, q):8.2f} A")
    print(f"  min  {raw.min():8.2f} A      frames under 12 A: "
          f"{100 * (raw < 12).mean():.1f}%, under 10 A: {100 * (raw < 10).mean():.1f}%")
    print(f"\n  minimum-image disagreement: {disagree}/{n_frames_total} frames "
          f"({100 * disagree / n_frames_total:.2f}%)")
    if disagree:
        mic = np.array(mindist_mic)
        worse = raw - mic
        print(f"  where they differ, the raw distance is larger by up to "
              f"{worse.max():.1f} A: in those frames the protein is nearer a")
        print("  periodic copy than the original.")
        if use_min_image:
            # The sweep and the pipeline both count these now, so this is a
            # measurement of what the old raw convention discarded, not a
            # warning about the current one.
            print("  The surface below COUNTS them, as the pipeline does with")
            print("  contact_minimum_image = true. This figure is therefore the")
            print("  size of what the old raw convention threw away - rerun with")
            print("  --raw-contacts to see that surface for comparison.")
        else:
            print("  --raw-contacts is in force, so the surface below DISCARDS")
            print("  them, and so does a pipeline run with")
            print("  contact_minimum_image = false. Those are real binding")
            print("  frames scored as unbound; prefer the minimum-image default")
            print("  unless you are reproducing an older run.")

    print("\n== 2. Footprint size (longest contiguous contacted run) ==")
    print(f"  {'cutoff':>8} {'frames w/ contact':>18} {'median':>8} {'p90':>6} "
          f"{'max':>6}")
    for c in cutoffs:
        fs = np.array(foot_sizes[c]) if foot_sizes[c] else np.array([0])
        print(f"  {c:>6.1f} A {contact_frames[c]:>18} {np.median(fs):>8.0f} "
              f"{np.percentile(fs, 90):>6.0f} {fs.max():>6.0f}")

    print("\n== 3. Occupancy surface: frames_with_binding_frac ==")
    print("  (the pipeline's headline number at each threshold pair)")
    print(f"  {'cutoff':>8} | " + " ".join(f"fp={fp:<3}" for fp in footprints))
    grid_rows = []
    for c in cutoffs:
        cells = []
        for fp in footprints:
            v = bound[c][fp] / n_frames_total
            cells.append(f"{v:6.3f}")
            grid_rows.append({"contact_cutoff": c, "footprint_min": fp,
                              "frames_with_binding_frac": round(v, 5),
                              "any_contact_frac": round(
                                  contact_frames[c] / n_frames_total, 5)})
        print(f"  {c:>6.1f} A | " + " ".join(cells))
    cur = [r for r in grid_rows
           if r["contact_cutoff"] == 12.0 and r["footprint_min"] == 12]
    if cur:
        print(f"\n  at the current defaults (12.0 A, 12 nt): "
              f"{cur[0]['frames_with_binding_frac']:.3f}")
    print("\n  NOTE: nextflow.config passes contact_cutoff = 12.0 while")
    print("  extract_occupancy.py's own default is 10.0. Only the config value is")
    print("  ever used by the pipeline, but the two should be reconciled so a")
    print("  direct invocation does not silently differ.")

    if a.out_grid:
        with open(a.out_grid, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(grid_rows[0]), delimiter="\t")
            w.writeheader(); w.writerows(grid_rows)
        print(f"\n[calibrate] occupancy surface -> {a.out_grid}")
    if a.out_distances:
        with open(a.out_distances, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(per_frame_rows[0]), delimiter="\t")
            w.writeheader(); w.writerows(per_frame_rows)
        print(f"[calibrate] per-frame distances -> {a.out_distances}")


if __name__ == "__main__":
    main()
