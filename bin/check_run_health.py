#!/usr/bin/env python3
"""Health checks a production run must pass before its numbers are believed.

The first pilot ran 2,124 tasks to completion and could not answer its question.
Everything exited zero; the problem was in what the runs were doing, not in
whether they ran. These checks look for the failures that leave plausible
output behind, and for the bookkeeping slips that shrink n without an error.

Run it on a SMOKE RUN before a campaign, on enough replicates that some of them
bind - about 30 observed replicates on one oligo, not the five that suffice to
prove the plumbing. At a ~35% bound rate, five replicates bind twice and tell
you nothing downstream of binding.

WHAT IT CHECKS

  1. Duplex integrity. Nothing else checks that the oligo stays a duplex.
     3SPN.2C can fray or melt, and occupancy measured against a melted oligo is
     meaningless while looking entirely normal. Paired-nucleotide distances are
     compared against each pair's own value in the first frame, which is the
     canonical B-DNA geometry build_dna.jl produced, so no literature constant
     is needed. Terminal pairs are reported apart from interior ones, because
     end fraying is expected and interior melting is not.

  2. Periodic self-interaction. place_protein.py guarantees the 52 A gap only
     at step 0. Over 30 ns the protein diffuses far enough to meet the DNA's
     periodic copies. Meeting ONE copy is physically fine under the minimum
     image convention - it is the same molecule. Being within the electrostatic
     cutoff of TWO copies at once is a finite-size artifact, and so is the DNA
     seeing its own image. Both produce ordinary-looking trajectories. This
     counts, per frame, how many distinct periodic copies are in contact.

  3. Where binding starts relative to the equilibration cut. extract_occupancy
     discards the leading equil_frac of every trajectory. That was sound when
     starts were uniform in the box and the discarded window held the approach.
     With a 52-80 A shell start most arrivals land INSIDE it, so by the first
     analysed frame many replicates are already bound and the observable
     quietly shifts from "does it bind" to "does it stay bound". This reports
     the fraction already in contact at the first analysed frame and the
     first-contact frame measured from frame 0, so equil_frac can be set on
     evidence.

  4. Output completeness. A replicate missing a trajectory, log, placement
     record or summary reduces n with no error anywhere.

  5. Seed and start uniqueness. Two replicates sharing a seed or an identical
     start geometry would duplicate a trajectory and inflate apparent n.

  6. Frame count against what the parameters imply. extract_occupancy only
     refuses fewer than min_frames analysed frames, so a trajectory truncated
     to half its length passes silently.

Contact here means the minimum-image protein-DNA bead distance is under
--contact-cutoff. That is deliberately weaker than extract_occupancy's binding
criterion, which also requires a contiguous footprint: these checks ask where
the protein WAS, not whether it counted as bound, and reimplementing the
binding rule here would let the two drift apart.

EXIT STATUS. Bookkeeping faults (4, 5, 6) always fail. The physics findings
(1, 2) fail only beyond thresholds that are judgement calls, flagged as such
and settable; the distributions are printed either way so the judgement is
yours and not the script's.
"""
from __future__ import annotations

import argparse
import csv
import glob
import itertools
import json
import os
import sys

import numpy as np

OFFSETS = [o for o in itertools.product((-1, 0, 1), repeat=3)]


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def load_frames(path: str, n_beads: int) -> np.ndarray:
    """(frames, beads, 3) in angstrom. DCD via MDAnalysis, or .npz for tests.

    Mirrors extract_occupancy.load_frames so the two read a trajectory the same
    way; kept separate rather than imported because that module runs argparse
    and heavy imports at module scope.
    """
    if path.endswith(".npz"):
        d = np.load(path, allow_pickle=False)
        if "coords" not in d:
            die(f"{path} has no 'coords' array")
        return np.asarray(d["coords"], dtype=np.float64)
    try:
        import MDAnalysis as mda
    except ImportError:
        die("MDAnalysis is required to read DCD trajectories")
    u = mda.Universe.empty(n_beads, trajectory=True)
    u.load_new(path, format="DCD")
    return np.array([ts.positions.copy() for ts in u.trajectory], dtype=np.float64)


def read_bead_map(path: str):
    """(roles, nt_index, strand, copy) as arrays indexed by bead_index."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    need = {"bead_index", "role", "nt_index", "strand", "copy"}
    missing = need - set(rows[0] if rows else {})
    if missing:
        die(f"{path} is missing column(s): {', '.join(sorted(missing))}")
    rows.sort(key=lambda r: int(r["bead_index"]))
    if [int(r["bead_index"]) for r in rows] != list(range(len(rows))):
        die(f"{path}: bead_index must be 0..N-1 with no gaps")
    role = np.array([r["role"] for r in rows])

    def col(name):
        return np.array([float(r[name]) if r[name] not in ("", "nan", "NA")
                         else np.nan for r in rows])

    return role, col("nt_index"), col("strand"), col("copy")


def duplex_pairs(role, nt, strand, copy):
    """[(idx_a, idx_b, nt_index)] of paired nucleotides, as bead-index groups.

    merge_cg_system.py writes strand 2 with nt_index already reversed ("strand 2
    reversed"), so a base pair is the same nt_index on the two strands of one
    copy. Each element is the bead indices of one nucleotide on each strand; the
    pair distance is taken between their centroids, which needs no bead typing
    and so cannot disagree with a bead-name convention.
    """
    dna = np.where(role == "dna")[0]
    if dna.size == 0:
        die("bead map contains no dna beads")
    strands = sorted({int(s) for s in strand[dna] if np.isfinite(s)})
    if strands != [1, 2]:
        die(f"expected DNA strands 1 and 2, found {strands}")
    out = []
    for cp in sorted({int(c) for c in copy[dna] if np.isfinite(c)}):
        sel = dna[copy[dna] == cp]
        for n in sorted({int(x) for x in nt[sel] if np.isfinite(x)}):
            a = sel[(nt[sel] == n) & (strand[sel] == 1)]
            b = sel[(nt[sel] == n) & (strand[sel] == 2)]
            if a.size and b.size:
                out.append((a, b, n))
    if not out:
        die("no base pairs found; is this a single-stranded bead map?")
    return out


def pair_distances(coords, pairs):
    """(frames, n_pairs) centroid distance between paired nucleotides."""
    a = np.stack([coords[:, p[0], :].mean(axis=1) for p in pairs], axis=1)
    b = np.stack([coords[:, p[1], :].mean(axis=1) for p in pairs], axis=1)
    return np.linalg.norm(a - b, axis=-1)


def min_dist(x, y, cutoff):
    """Smallest distance between two bead sets, or inf if a bounding-sphere
    test proves no pair can be within `cutoff` (most image offsets)."""
    cx, cy = x.mean(axis=0), y.mean(axis=0)
    rx = np.linalg.norm(x - cx, axis=1).max()
    ry = np.linalg.norm(y - cy, axis=1).max()
    if np.linalg.norm(cx - cy) - rx - ry > cutoff:
        return np.inf
    d = x[:, None, :] - y[None, :, :]
    return float(np.sqrt((d * d).sum(-1)).min())


def image_contacts(coords, pro_idx, dna_idx, box, cutoff):
    """Per frame: how many periodic copies of the DNA the protein touches, and
    whether the DNA touches its own image. No minimum-image folding here - the
    point is to count the copies, which folding would hide."""
    n_img, dna_self = [], []
    for f in range(coords.shape[0]):
        pro = coords[f, pro_idx, :]
        dna = coords[f, dna_idx, :]
        hits = 0
        for o in OFFSETS:
            shift = np.array(o, dtype=np.float64) * box
            if min_dist(pro, dna + shift, cutoff) < cutoff:
                hits += 1
        n_img.append(hits)
        self_hit = any(min_dist(dna, dna + np.array(o, dtype=np.float64) * box,
                                cutoff) < cutoff
                       for o in OFFSETS if o != (0, 0, 0))
        dna_self.append(self_hit)
    return np.array(n_img), np.array(dna_self)


def min_image_contact(coords, pro_idx, dna_idx, box):
    """Per frame: minimum-image protein-DNA distance (what 'contact' means)."""
    out = np.empty(coords.shape[0])
    for f in range(coords.shape[0]):
        pro = coords[f][pro_idx]
        dna = coords[f][dna_idx]
        d = pro[:, None, :] - dna[None, :, :]
        d -= box * np.round(d / box)
        out[f] = np.sqrt((d * d).sum(-1)).min()
    return out


def pct(x, q):
    return float(np.percentile(x, q)) if len(x) else float("nan")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True, help="published genesis_cg_run/")
    ap.add_argument("--occ-dir", help="published extract_occupancy/, for completeness")
    ap.add_argument("--bead-map", required=True,
                    help="the run's <prefix>_bead_map.tsv from genesis_setup/")
    ap.add_argument("--box-angstrom", type=float, required=True)
    ap.add_argument("--cutoff-ele", type=float, required=True,
                    help="params.cg_cutoffdist_ele; defines 'in contact with an image'")
    ap.add_argument("--contact-cutoff", type=float, default=12.0,
                    help="params.contact_cutoff; defines contact for check 3")
    ap.add_argument("--equil-frac", type=float, default=0.2)
    ap.add_argument("--nsteps", type=int, help="params.cg_nsteps, for the frame count")
    ap.add_argument("--crdout-period", type=int, help="params.cg_crdout_period")
    ap.add_argument("--max-trajectories", type=int, default=40,
                    help="cap the trajectories read; 0 reads all")
    ap.add_argument("--pair-break-factor", type=float, default=2.0,
                    help="JUDGEMENT: a pair counts as broken past this multiple "
                         "of its own first-frame distance. 2.0 is unambiguous "
                         "strand separation, not a literature value.")
    ap.add_argument("--max-broken-frac", type=float, default=0.10,
                    help="JUDGEMENT: fail if more than this fraction of INTERIOR "
                         "pairs are broken in the final frame")
    ap.add_argument("--max-multi-image-frac", type=float, default=0.01,
                    help="JUDGEMENT: fail if more than this fraction of frames "
                         "have the protein touching two periodic copies at once")
    ap.add_argument("--terminal-bp", type=int, default=2,
                    help="pairs this far from each end are reported as terminal")
    ap.add_argument("--out", help="optional per-replicate TSV")
    a = ap.parse_args()

    if not 0 <= a.equil_frac < 1:
        die(f"--equil-frac must be in [0,1), got {a.equil_frac}")
    if a.pair_break_factor <= 1:
        die("--pair-break-factor must be > 1")
    if a.box_angstrom <= 0 or a.cutoff_ele <= 0 or a.contact_cutoff <= 0:
        die("--box-angstrom, --cutoff-ele and --contact-cutoff must be > 0")

    role, nt, strand, copy = read_bead_map(a.bead_map)
    pro_idx = np.where(role == "protein")[0]
    dna_idx = np.where(role == "dna")[0]
    if pro_idx.size == 0:
        die("bead map contains no protein beads")
    pairs = duplex_pairs(role, nt, strand, copy)
    n_bp = len(pairs)
    interior = np.array([a.terminal_bp <= i < n_bp - a.terminal_bp
                         for i in range(n_bp)])

    # ---- discover replicates from the placement records -------------------
    recs = {}
    for f in sorted(glob.glob(os.path.join(a.run_dir, "**", "*_placement.tsv"),
                              recursive=True)):
        stem = os.path.basename(f)[: -len("_placement.tsv")]
        with open(f, newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        if len(rows) != 1:
            die(f"{f}: expected one placement row, found {len(rows)}")
        recs[stem] = {"placement": f, "rec": rows[0]}
    if not recs:
        die(f"no *_placement.tsv under {a.run_dir}. A run older than the change "
            "that published them kept the record only inside <prefix>.log")
    print(f"[run_health] {len(recs)} replicate(s) under {a.run_dir}")
    print(f"[run_health] duplex {n_bp} bp, protein {pro_idx.size} beads, "
          f"box {a.box_angstrom:g} A")

    failures, findings = [], []

    # ---- 4. completeness --------------------------------------------------
    for stem, r in recs.items():
        d = os.path.dirname(r["placement"])
        r["log"] = next(iter(glob.glob(os.path.join(d, f"{stem}.log"))), None)
        r["traj"] = next(iter(glob.glob(os.path.join(d, f"{stem}.dcd"))
                              or glob.glob(os.path.join(d, f"{stem}.npz"))), None)
        r["summary"] = None
        if a.occ_dir:
            hits = glob.glob(os.path.join(a.occ_dir, "**",
                                          f"{stem}_occupancy_summary.json"),
                             recursive=True)
            r["summary"] = hits[0] if hits else None
    for kind in ("log", "traj") + (("summary",) if a.occ_dir else ()):
        missing = sorted(s for s, r in recs.items() if not r[kind])
        if missing:
            failures.append(f"{len(missing)} replicate(s) have no {kind}: "
                            f"{', '.join(missing[:5])}"
                            + (" ..." if len(missing) > 5 else ""))
    print(f"  completeness: log {sum(1 for r in recs.values() if r['log'])}/"
          f"{len(recs)}, trajectory "
          f"{sum(1 for r in recs.values() if r['traj'])}/{len(recs)}"
          + (f", summary {sum(1 for r in recs.values() if r['summary'])}/{len(recs)}"
             if a.occ_dir else ""))

    # ---- 5. seed and start uniqueness -------------------------------------
    seeds, starts = {}, {}
    for stem, r in recs.items():
        rec = r["rec"]
        seeds.setdefault(rec["seed"], []).append(stem)
        key = tuple(rec[k] for k in ("quat_w", "quat_x", "quat_y", "quat_z",
                                     "centre_x", "centre_y", "centre_z"))
        starts.setdefault(key, []).append(stem)
    for label, table in (("seed", seeds), ("start geometry", starts)):
        dupes = {k: v for k, v in table.items() if len(v) > 1}
        if dupes:
            ex = next(iter(dupes.values()))
            failures.append(f"{len(dupes)} duplicated {label}; e.g. "
                            f"{', '.join(sorted(ex)[:3])} share one")
    print(f"  uniqueness: {len(seeds)} distinct seeds, {len(starts)} distinct "
          f"starts, of {len(recs)} replicates")

    # ---- trajectory-level checks ------------------------------------------
    order = sorted(s for s, r in recs.items() if r["traj"])
    if a.max_trajectories:
        order = order[: a.max_trajectories]
    if not order:
        failures.append("no trajectories to read")
        order = []
    expected_frames = None
    if a.nsteps and a.crdout_period:
        expected_frames = a.nsteps // a.crdout_period

    per_rep, broken_final, multi_img, already, first_contact, self_img = [], [], [], [], [], 0
    for stem in order:
        coords = load_frames(recs[stem]["traj"], len(role))
        if coords.ndim != 3 or coords.shape[2] != 3:
            die(f"{stem}: trajectory must be (frames, beads, 3), got {coords.shape}")
        if coords.shape[1] != len(role):
            die(f"{stem}: trajectory has {coords.shape[1]} beads, bead map has "
                f"{len(role)}")
        if not np.isfinite(coords).all():
            failures.append(f"{stem}: trajectory contains non-finite coordinates")
            continue
        nf = coords.shape[0]
        if expected_frames is not None and nf != expected_frames:
            failures.append(f"{stem}: {nf} frames, parameters imply "
                            f"{expected_frames}")
        start = int(a.equil_frac * nf)

        # 1. duplex integrity, against this trajectory's own first frame
        pd = pair_distances(coords, pairs)
        ref = pd[0]
        broke = pd[-1] > a.pair_break_factor * ref
        bi = float(broke[interior].mean()) if interior.any() else 0.0
        bt = float(broke[~interior].mean()) if (~interior).any() else 0.0
        broken_final.append(bi)

        # 2. periodic self-interaction
        nimg, dself = image_contacts(coords, pro_idx, dna_idx, a.box_angstrom,
                                     a.cutoff_ele)
        mi = float((nimg > 1).mean())
        multi_img.append(mi)
        if dself.any():
            self_img += 1

        # 3. contact relative to the equilibration cut
        mind = min_image_contact(coords, pro_idx, dna_idx, a.box_angstrom)
        touch = mind < a.contact_cutoff
        already.append(bool(touch[start]) if start < nf else False)
        fc = int(np.argmax(touch)) if touch.any() else -1
        first_contact.append(fc)

        per_rep.append({
            "replicate_stem": stem, "frames": nf,
            "broken_interior_frac": round(bi, 4),
            "broken_terminal_frac": round(bt, 4),
            "max_pair_ratio_final": round(float((pd[-1] / ref).max()), 3),
            "multi_image_frac": round(mi, 4),
            "dna_self_image": int(bool(dself.any())),
            "already_contact_at_equil_cut": int(touch[start]) if start < nf else 0,
            "first_contact_frame": fc,
            "min_dist_min_angstrom": round(float(mind.min()), 2),
        })

    if per_rep:
        print(f"\n== 1. Duplex integrity ({len(per_rep)} trajectories) ==")
        print(f"  a pair counts as broken past {a.pair_break_factor:g}x its own "
              f"first-frame distance (judgement)")
        print(f"  interior pairs broken in the final frame: median "
              f"{pct(broken_final, 50):.1%}, worst {max(broken_final):.1%}")
        bt_all = [r["broken_terminal_frac"] for r in per_rep]
        print(f"  terminal pairs (outermost {a.terminal_bp} each end) broken: "
              f"median {pct(bt_all, 50):.1%}, worst {max(bt_all):.1%}")
        ratios = [r["max_pair_ratio_final"] for r in per_rep]
        print(f"  widest pair, as a multiple of its start: median "
              f"{pct(ratios, 50):.2f}x, worst {max(ratios):.2f}x")

        print(f"\n== 2. Periodic self-interaction (cutoff {a.cutoff_ele:g} A) ==")
        print(f"  frames with the protein touching TWO OR MORE copies at once: "
              f"median {pct(multi_img, 50):.2%}, worst {max(multi_img):.2%}")
        print(f"  trajectories where the DNA touched its own image: "
              f"{self_img}/{len(per_rep)}")

        print(f"\n== 3. Binding versus the equilibration cut "
              f"(equil_frac {a.equil_frac:g}) ==")
        print(f"  contact means minimum-image distance < {a.contact_cutoff:g} A, "
              f"weaker than the binding criterion")
        n_al = sum(already)
        print(f"  already in contact at the first ANALYSED frame: "
              f"{n_al}/{len(already)} ({100 * n_al / len(already):.0f}%)")
        got = [f for f in first_contact if f >= 0]
        print(f"  reached contact at all (from frame 0): {len(got)}/"
              f"{len(first_contact)}")
        if got:
            cut = int(a.equil_frac * per_rep[0]["frames"])
            pre = sum(1 for f in got if f < cut)
            print(f"  first contact: earliest frame {min(got)}, median "
                  f"{int(np.median(got))}, latest {max(got)}")
            print(f"  first contact BEFORE the cut (frame {cut}): {pre}/{len(got)}"
                  f" ({100 * pre / len(got):.0f}% of arrivals)")
            if pre / len(got) > 0.5:
                findings.append(
                    f"{100 * pre / len(got):.0f}% of first contacts happen before "
                    f"the equilibration cut, so most replicates are already bound "
                    f"when measurement starts: equil_frac is discarding the "
                    f"arrival, and the observable is closer to 'stays bound' than "
                    f"'binds'")

        worst_b = max(broken_final)
        if worst_b > a.max_broken_frac:
            failures.append(
                f"duplex melting: {worst_b:.1%} of interior pairs broken in the "
                f"final frame of the worst trajectory, over the "
                f"{a.max_broken_frac:.0%} allowed")
        worst_m = max(multi_img)
        if worst_m > a.max_multi_image_frac:
            failures.append(
                f"periodic artifact: the protein touched two or more copies at "
                f"once in {worst_m:.2%} of frames, over the "
                f"{a.max_multi_image_frac:.2%} allowed. The box is too small for "
                f"this cutoff, or the protein is bridging images")
        if self_img:
            failures.append(f"the DNA touched its own periodic image in "
                            f"{self_img} trajectory/trajectories: the box is too "
                            f"small for the oligo at this cutoff")

    if a.out and per_rep:
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(per_rep[0]), delimiter="\t")
            w.writeheader()
            w.writerows(per_rep)
        print(f"\n[run_health] per-replicate table -> {a.out}")

    if findings:
        print("\n== Findings (not failures; decide, do not ignore) ==")
        for f in findings:
            print(f"  * {f}")
    if failures:
        sys.stderr.write("\nERROR: %d problem(s):\n  %s\n"
                         % (len(failures), "\n  ".join(failures)))
        sys.exit(1)
    print("\n[run_health] OK: no bookkeeping faults and no physics check over "
          "its threshold")


if __name__ == "__main__":
    main()
