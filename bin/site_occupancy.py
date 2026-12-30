#!/usr/bin/env python3
"""Break protein-DNA contact down by annotated cGAS binding site.

Occupancy as extract_occupancy.py computes it is one number per frame: is a
long enough stretch of DNA in contact. That says nothing about WHERE on cGAS
the DNA sits, so a frame where the oligo lies across the back of the enzyme
counts the same as one engaging site A. This reports, per frame and pooled:

  * per binding site, how much of it is bound - the fraction of that site's
    residues with at least one bead in contact. The denominator is the site's
    published KEY residues, so the number means "how many of the critical
    contacts are made", not "how much surface is covered".
  * how contact is PARTITIONED - the share of contacting protein beads in a
    site's key residues, in an annotated structural element, and outside
    everything.

The partition is reported against the ELEMENTS as well as the key residues,
and that distinction is the point. The key residues are a sparse marker set -
6, 3 and 11 residues out of 348 - so a perfect native complex scores about 0.07
against them, which says nothing. Native 6CT9 at 12 A has 83 contacting beads
of which exactly the 6 site-A key residues are "on site", while residues
175-183 of the spine helix are called off-site despite being the same binding
surface. The elements are the surfaces; the key residues are the critical
contacts within them.

The two answer different questions and can disagree: a frame can make most of
site A (high coverage) while most of its contact is elsewhere (low on-site
share), which is what an oligo draped across the enzyme looks like.

Residues named in a site but absent from the model stay in the denominator,
and are listed, because dropping them would inflate coverage by pretending the
site is smaller than it is.

The contact test is extract_occupancy.py's: a periodic cKDTree under the
minimum-image convention, or raw coordinates with --raw-contacts. load_frames
is imported from it so trajectory reading cannot drift; the fold() helper is
defined inside its main(), so the three lines are mirrored here with that
source named.
"""
from __future__ import annotations

import argparse
import collections
import glob
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def _load_frames():
    path = os.path.join(HERE, "extract_occupancy.py")
    if not os.path.exists(path):
        die(f"{path} not found; this reuses its trajectory reader")
    spec = importlib.util.spec_from_file_location("extract_occupancy", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if not hasattr(mod, "load_frames"):
        die("extract_occupancy.py has no load_frames(); the shared code moved")
    return mod.load_frames


def _shared(names):
    """Import cg_native_bead_map by path for the annotation logic.

    The site-table reader and the author-numbering mapper live there, so a bead
    map written by that script and one annotated here cannot disagree.
    """
    path = os.path.join(HERE, "cg_native_bead_map.py")
    if not os.path.exists(path):
        die(f"{path} not found; this reuses its site-table and residue mapping")
    spec = importlib.util.spec_from_file_location("cg_native_bead_map", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    out = []
    for n in names:
        if not hasattr(mod, n):
            die(f"cg_native_bead_map.py has no {n}(); the shared code moved")
        out.append(getattr(mod, n))
    return out


def read_bead_map(path):
    rows = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for col in ("bead_index", "role"):
            if col not in head:
                die(f"{path} has no {col!r} column")
        for line in fh:
            rows.append(dict(zip(head, line.rstrip("\n").split("\t"))))
    idx = [int(r["bead_index"]) for r in rows]
    if idx != list(range(len(rows))):
        die(f"{path}: bead_index must be 0..N-1 with no gaps")
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True,
                    help="directory searched for *.dcd and *.npz")
    ap.add_argument("--bead-map", required=True)
    ap.add_argument("--sites", required=True, help="docs/cgas_sites.tsv")
    ap.add_argument("--protein-structure",
                    help="the ATOMIC structure the protein beads came from. "
                         "Required when the bead map has no res_id column, "
                         "which is every map merge_cg_system.py writes: it "
                         "never sees author numbering.")
    ap.add_argument("--out-tsv", help="write the figures here as well as to "
                                      "stdout, for a pipeline to publish")
    ap.add_argument("--contact-cutoff", type=float, required=True,
                    help="Angstrom; use the run's contact_cutoff")
    ap.add_argument("--box-angstrom", type=float,
                    help="box edge, required unless --raw-contacts")
    ap.add_argument("--raw-contacts", action="store_true",
                    help="measure on raw coordinates instead of the minimum "
                         "image; only for comparison")
    ap.add_argument("--equil-frac", type=float, default=0.0,
                    help="leading fraction of each trajectory to discard "
                         "(default 0, which keeps a one-frame native structure)")
    a = ap.parse_args()

    from scipy.spatial import cKDTree

    if not a.raw_contacts:
        if a.box_angstrom is None:
            die("--box-angstrom is required unless --raw-contacts is given")
        if a.contact_cutoff >= a.box_angstrom / 2:
            die(f"--contact-cutoff ({a.contact_cutoff:g} A) must be under half "
                f"the box ({a.box_angstrom / 2:g} A)")

    read_site_table, protein_res_ids = _shared(
        ["read_site_table", "protein_res_ids"])
    sites, elements, prov = read_site_table(a.sites)
    rows = read_bead_map(a.bead_map)
    load_frames = _load_frames()

    # Annotate here when the map lacks res_id. Doing it at ANALYSIS time is
    # deliberate: adding res_id in merge_cg_system.py would change
    # GENESIS_SETUP's inputs, and under cache 'deep' that rehashes and re-runs
    # every setup task of a campaign already in flight.
    if "res_id" not in rows[0]:
        if not a.protein_structure:
            die(f"{a.bead_map} has no res_id column, so --protein-structure is "
                "required to map CG protein residues to author numbering")
        # One CA bead per residue: merge_cg_system.py restricts protein beads to
        # {"CA"} and fails on anything else, so the i-th protein bead of a copy
        # IS its i-th residue. That is a property of AICG2+, not an inference
        # from file order. Copies map separately against the same structure.
        by_copy = {}
        for r in rows:
            if r["role"] == "protein":
                by_copy.setdefault(r.get("copy", "1"), []).append(r)
        if not by_copy:
            die(f"{a.bead_map} has no protein beads to annotate")
        for cp, prot in sorted(by_copy.items()):
            mapping, named = protein_res_ids(a.protein_structure,
                                             [(i, "") for i in range(len(prot))])
            for i, r in enumerate(prot):
                r["res_id"] = str(mapping[i])
                auth = mapping[i]
                r["site"] = ",".join(sorted(n for n, v in sites.items()
                                            if auth in v))
                r["element"] = ",".join(sorted(n for n, v in elements.items()
                                               if auth in v))
            if not named:
                print(f"  NOTE: copy {cp} mapped to author numbering by RESIDUE "
                      f"COUNT only ({len(prot)} beads). This bead map carries "
                      "no residue names, so a structure with the right count "
                      "and the wrong sequence would map silently; the native "
                      "path checks every name.")
        for r in rows:
            r.setdefault("res_id", "")
            r.setdefault("site", "")
            r.setdefault("element", "")

    dna_rows = [i for i, r in enumerate(rows) if r["role"] == "dna"]
    pro_rows = [i for i, r in enumerate(rows) if r["role"] == "protein"]
    if not dna_rows or not pro_rows:
        die(f"{a.bead_map}: dna beads {len(dna_rows)}, protein beads "
            f"{len(pro_rows)}; both are needed")

    # residues present in the model, from the bead map itself
    present = {int(rows[i]["res_id"]) for i in pro_rows if rows[i]["res_id"]}
    beads_of_res = collections.defaultdict(list)
    for i in pro_rows:
        if rows[i]["res_id"]:
            beads_of_res[int(rows[i]["res_id"])].append(i)

    print(f"[site_occupancy] {len(pro_rows)} protein beads over "
          f"{len(present)} residues, {len(dna_rows)} dna beads")
    for n in sorted(sites):
        absent = sorted(sites[n] - present)
        print(f"  site {n}: {len(sites[n]) - len(absent)}/{len(sites[n])} "
              f"residues in the model" + (f", missing {absent}" if absent else ""))

    trajs = sorted(glob.glob(os.path.join(a.run_dir, "**", "*.dcd"), recursive=True)
                   + glob.glob(os.path.join(a.run_dir, "**", "*.npz"), recursive=True))
    if not trajs:
        die(f"no *.dcd or *.npz under {a.run_dir}")

    box = a.box_angstrom

    def fold(arr):
        # extract_occupancy.py:218 - cKDTree's boxsize needs every coordinate in
        # [0, box); a value landing exactly on the edge folds to 0, same point.
        w = np.mod(arr, box)
        w[w >= box] = 0.0
        return w

    cover = {n: [] for n in sites}
    share_key, share_elem, share_either, n_touching = [], [], [], []
    n_frames, contact_frames = 0, 0
    off_res = collections.Counter()
    for t in trajs:
        frames = load_frames(t, len(rows))
        start = int(len(frames) * a.equil_frac)
        for xyz in frames[start:]:
            n_frames += 1
            dna_xyz = xyz[dna_rows]
            tree = (cKDTree(fold(dna_xyz), boxsize=box) if not a.raw_contacts
                    else cKDTree(dna_xyz))
            probe = fold(xyz[pro_rows]) if not a.raw_contacts else xyz[pro_rows]
            hits = tree.query_ball_point(probe, r=a.contact_cutoff)
            touching = {pro_rows[k] for k, h in enumerate(hits) if h}
            if not touching:
                for n in sites:
                    cover[n].append(0.0)
                continue
            contact_frames += 1
            res_touching = {int(rows[i]["res_id"]) for i in touching
                            if rows[i]["res_id"]}
            for n in sites:
                cover[n].append(len(sites[n] & res_touching) / len(sites[n]))
            in_key = {i for i in touching if rows[i]["site"]}
            in_elem = {i for i in touching if rows[i].get("element")}
            in_either = in_key | in_elem
            share_key.append(len(in_key) / len(touching))
            share_elem.append(len(in_elem) / len(touching))
            share_either.append(len(in_either) / len(touching))
            n_touching.append(len(touching))
            for i in touching - in_either:
                if rows[i]["res_id"]:
                    off_res[int(rows[i]["res_id"])] += 1

    if not n_frames:
        die("no frames analysed; --equil-frac may have discarded them all")
    print(f"\n[site_occupancy] {len(trajs)} trajectory/trajectories, "
          f"{n_frames} analysed frames, {contact_frames} with any contact, "
          f"cutoff {a.contact_cutoff:g} A, "
          f"{'raw' if a.raw_contacts else 'minimum image'}")

    print("\n== How much of each binding site is bound ==")
    print("  (fraction of the site's published key residues contacting DNA)")
    print(f"    {'site':>6} {'mean':>7} {'median':>7} {'max':>7}  key residues")
    for n in sorted(sites):
        v = np.array(cover[n])
        print(f"    {n:>6} {v.mean():>7.3f} {np.median(v):>7.3f} "
              f"{v.max():>7.3f}  {sorted(sites[n])}")

    print("\n== Where the contact is ==")
    if share_either:
        nt = np.array(n_touching)
        print(f"  contacting protein beads per frame: mean {nt.mean():.1f}, "
              f"median {np.median(nt):.0f}, max {nt.max()}")
        print(f"    {'of those':<34} {'mean':>7} {'median':>7}")
        for label, v in (("in a site's KEY residues", np.array(share_key)),
                         ("in a structural ELEMENT", np.array(share_elem)),
                         ("in either", np.array(share_either))):
            print(f"    {label:<34} {v.mean():>7.3f} {np.median(v):>7.3f}")
        off = 1 - np.array(share_either)
        print(f"    {'outside every annotation':<34} {off.mean():>7.3f} "
              f"{np.median(off):>7.3f}")
        print("  The key-residue row is a SPARSE marker set, so it reads low "
              "even for a\n  native complex; judge on/off-surface by the "
              "element row.")
        if off_res:
            top = off_res.most_common(12)
            print("  most-contacted residues outside EVERY annotation "
                  "(residue: frames):")
            print("    " + ", ".join(f"{r}:{c}" for r, c in top))
    else:
        print("  no frame had any protein-DNA contact at this cutoff")

    if a.out_tsv:
        with open(a.out_tsv, "w") as fh:
            fh.write("metric\tname\tmean\tmedian\tmax\tdenominator\n")
            for n in sorted(sites):
                v = np.array(cover[n])
                fh.write(f"site_coverage\t{n}\t{v.mean():.6f}\t"
                         f"{np.median(v):.6f}\t{v.max():.6f}\t{len(sites[n])}\n")
            for label, v in (("share_key_residues", share_key),
                             ("share_structural_element", share_elem),
                             ("share_either", share_either)):
                arr = np.array(v) if v else np.array([0.0])
                fh.write(f"contact_partition\t{label}\t{arr.mean():.6f}\t"
                         f"{np.median(arr):.6f}\t{arr.max():.6f}\t\n")
            nt = np.array(n_touching) if n_touching else np.array([0])
            fh.write(f"contact_partition\tcontacting_beads\t{nt.mean():.6f}\t"
                     f"{np.median(nt):.6f}\t{nt.max():.6f}\t\n")
        print(f"\nwrote {a.out_tsv}")


if __name__ == "__main__":
    main()
