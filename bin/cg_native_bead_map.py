#!/usr/bin/env python3
"""Turn a coarse-grained complex from aa_2_cg.jl into a one-frame npz + bead map.

Why this exists
---------------
The pipeline's footprint is measured by extract_occupancy.py on a trajectory and
a bead map. To say whether footprint_min is set near the NATIVE footprint, the
native structure has to be measured in the SAME units by the SAME code, not by
an atomic script whose numbers only resemble it. Feeding a one-frame npz plus a
bead map to calibrate_thresholds.py does exactly that: it imports
extract_occupancy's own contiguous_runs() and load_frames(), so the comparison
cannot drift from what the pipeline computes.

The base-pair axis
------------------
extract_occupancy.py:245 pools contacts across both strands, so a footprint is a
run of consecutive BASE PAIRS, and every DNA bead needs to know its base pair.

merge_cg_system.py's rule cannot be reused. It numbers strand 2 as n + 1 - j and
refuses unequal strands (split_dna_strands, line 180), which is right for the
pipeline's blunt 60-mers and wrong for a deposited complex: 6CT9's two chains are
13 and 16 nt with an overhang, so the strands are offset rather than mirrored.

So the axis is CARRIED OVER from the atomic structure, by the user's decision.
native_footprint.py's pair_strands() already identifies Watson-Crick pairs from
C1'-C1' distance, and the CG beads are derived from those same residues, so the
residue-level pairing transfers exactly and no second distance window has to be
chosen for sugar BEADS. It also puts the atomic and bead-unit footprints on the
same axis, which is the whole point of the comparison.

nt_index is the partner residue's number minus the axis minimum, plus one, so
GAPS IN THE AXIS ARE PRESERVED. Renumbering the paired positions 1..N instead
would close a gap and let contiguous_runs() report one long run where the
structure has two - a wrong answer that looks like a better one.

Nucleotides with no partner (an overhang) get role 'dna_unpaired'. They keep
their row so bead_index still indexes the coordinate array, but neither
extract_occupancy.py's dna nor its protein selection matches that value
(it compares role == "dna" and role == "protein"), so they are excluded from the
measurement rather than silently counted at base pair 0.

Strand identity comes from matching the CG residue names against the atomic
sequence, NOT from the order the chains appear in, and the script refuses an
ambiguous match.
"""
from __future__ import annotations

import argparse
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DNA_BEADS = {"DP", "DS", "DB"}
PROTEIN_BEADS = {"CA"}


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def _load(name: str, attrs: list[str]):
    """Import a sibling script by path and return the named attributes."""
    path = os.path.join(HERE, f"{name}.py")
    if not os.path.exists(path):
        die(f"{path} not found; this reuses its code rather than copying it")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    out = []
    for a in attrs:
        if not hasattr(mod, a):
            die(f"{name}.py has no {a}(); the shared code moved")
        out.append(getattr(mod, a))
    return out


def read_site_table(path):
    """({site: {residues}}, {element: {residues}}, {name: provenance}).

    Shared with site_occupancy.py, which imports it from here, so the two
    cannot disagree about how docs/cgas_sites.tsv is read.
    """
    sites, elements, prov = {}, {}, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "name":
                continue
            if len(f) < 3:
                die(f"{path}: row {f[0]!r} has {len(f)} column(s), expected 4")
            nums = set()
            for part in f[2].split(","):
                part = part.strip()
                if "-" in part:
                    lo, hi = (int(v) for v in part.split("-"))
                    nums.update(range(lo, hi + 1))
                elif part:
                    nums.add(int(part))
            (sites if f[1] == "binding_site" else elements)[f[0]] = nums
            prov[f[0]] = f[3] if len(f) > 3 else ""
    if not sites:
        die(f"{path}: no binding_site rows; nothing to attribute contacts to")
    return sites, elements, prov


def protein_res_ids(structure_path, cg_residues):
    """({cg residue number: author residue number}, names_were_checked).

    cg_residues is [(cg_res_no, res_name)] in file order.

    The .gro renumbers residues 1..N continuously and discards author
    numbering, and a deposited model has internal gaps - 6CT9 has four, the
    same breaks behind aa_2_cg.jl's "abnormal bond length" warnings. A
    positional mapping would therefore be off by the cumulative gap size after
    the first break, so every residue NAME is checked and a mismatch is fatal.

    Shared with site_occupancy.py, which imports it from here so a bead map
    written by this script and one annotated at analysis time cannot disagree.
    """
    import gemmi

    st = gemmi.read_structure(structure_path)
    st.setup_entities()
    prot = {}
    for ch in st[0]:
        res = [r for r in ch
               if gemmi.find_tabulated_residue(r.name)
               and gemmi.find_tabulated_residue(r.name).is_amino_acid()]
        if res:
            prot[ch.name] = res
    if len(prot) != 1:
        die(f"{structure_path}: {len(prot)} protein chain(s); this maps a "
            "single-chain complex. Author numbering cannot be assigned without "
            "knowing which chain each CG bead came from.")
    pchain, pres = next(iter(prot.items()))
    if len(cg_residues) != len(pres):
        die(f"{len(cg_residues)} CG protein residues against {len(pres)} amino "
            f"acids in chain {pchain} of {structure_path}; the trajectory and "
            "the structure are not the same molecule")
    # A bead map written by merge_cg_system.py carries no residue names, so
    # names_known is False and only the COUNT can be checked. That is a weaker
    # guarantee than the native path's and the caller says so in its output
    # rather than letting it pass as equivalent: a structure with the right
    # number of residues but the wrong sequence would map silently.
    names_known = any(c[1] for c in cg_residues)
    if names_known:
        bad = [(c[0], c[1], r.seqid.num, r.name)
               for c, r in zip(cg_residues, pres) if c[1] != r.name]
        if bad:
            die(f"{len(bad)} CG protein residue(s) disagree with "
                f"{structure_path} by name, first {bad[0]}; the mapping to "
                "author numbering would be wrong")
    return ({c[0]: r.seqid.num for c, r in zip(cg_residues, pres)}, names_known)


def split_dna_strands_unequal(dna_atoms):
    """Group DNA residues into strands by the missing 5'-terminal DP bead.

    The rule is merge_cg_system.split_dna_strands()'s, which cannot be imported
    here: it refuses strands of unequal length, correctly for a blunt oligo and
    wrongly for a deposited duplex with an overhang. Only the grouping is
    repeated; the length assertion is replaced by the sequence check in
    match_strands_to_chains(), which is stricter - it compares every residue
    name, not just the counts.
    """
    beads_by_res, order = {}, []
    for a in dna_atoms:
        if a["res_no"] not in beads_by_res:
            beads_by_res[a["res_no"]] = {"beads": set(), "name": a["res_name"]}
            order.append(a["res_no"])
        beads_by_res[a["res_no"]]["beads"].add(a["bead"])

    strands, current = [], []
    for res_no in order:
        if "DP" not in beads_by_res[res_no]["beads"]:
            if current:
                strands.append(current)
            current = [res_no]
        else:
            if not current:
                die(f"the first DNA residue {res_no} has a DP bead, so no 5' "
                    "terminus could be identified; inspect the .gro")
            current.append(res_no)
    if current:
        strands.append(current)
    if len(strands) != 2:
        die(f"found {len(strands)} DNA strand(s) by 5'-terminus detection, "
            f"expected 2. Strand lengths: {[len(s) for s in strands]}")
    return strands, {r: v["name"] for r, v in beads_by_res.items()}


def match_strands_to_chains(strands, res_name_of, chains):
    """[(strand, chain_residues)] paired by SEQUENCE, not by file order.

    Returns the assignment whose residue names agree, and refuses when both or
    neither fit, so a mis-ordered chain can never be mapped onto the wrong
    strand without saying so.
    """
    def seq_of_strand(s):
        return [res_name_of[r] for r in s]

    def seq_of_chain(res):
        return [r.name for r in res]

    (an, ares), (bn, bres) = chains
    options = [((strands[0], ares, an), (strands[1], bres, bn)),
               ((strands[0], bres, bn), (strands[1], ares, an))]
    fits = [o for o in options
            if all(seq_of_strand(s) == seq_of_chain(res) for s, res, _ in o)]
    if len(fits) == 1:
        return fits[0]
    got = [(len(s), "".join(x[0] for x in seq_of_strand(s))) for s in strands]
    want = [(len(r), "".join(x.name[-1] for x in r)) for r in (ares, bres)]
    if not fits:
        die("no assignment of CG strands to atomic chains matches by sequence. "
            f"CG strands {got} vs chains {want}. The .gro and the structure "
            "are not the same molecule, or the bead naming differs.")
    die(f"both assignments match by sequence ({got}); the two strands are "
        "indistinguishable, so the base-pair axis would be ambiguous")


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gro", required=True, help="aa_2_cg.jl .gro (nm)")
    ap.add_argument("--structure", required=True,
                    help="the ATOMIC structure the .gro was made from; the "
                         "base-pair axis is taken from it")
    ap.add_argument("--out-npz", required=True, help="one-frame coords, Angstrom")
    ap.add_argument("--out-bead-map", required=True, help="TSV for extract_occupancy")
    ap.add_argument("--sites",
                    help="docs/cgas_sites.tsv. With it, protein beads carry "
                         "res_id (author/UniProt numbering), site and element.")
    ap.add_argument("--pair-lo", type=float, default=8.0,
                    help="min C1'-C1' distance for a base pair (default 8.0 A, "
                         "native_footprint.py's own window)")
    ap.add_argument("--pair-hi", type=float, default=12.0,
                    help="max C1'-C1' distance for a base pair (default 12.0 A)")
    a = ap.parse_args()

    import gemmi

    (read_gro,) = _load("merge_cg_system", ["read_gro"])
    (pair_strands,) = _load("native_footprint", ["pair_strands"])

    atoms, _box = read_gro(a.gro)
    bad = {x["bead"] for x in atoms} - DNA_BEADS - PROTEIN_BEADS
    if bad:
        die(f"{a.gro}: unexpected bead name(s) {sorted(bad)}; expected "
            f"{sorted(PROTEIN_BEADS | DNA_BEADS)}")

    # A .gro is nm and every downstream cutoff is Angstrom. Converting here, at
    # the one place the units cross, keeps it out of the measurement code.
    coords = np.array([[float(v) for v in x["xyz"]] for x in atoms],
                      dtype=np.float64) * 10.0

    dna_atoms = [x for x in atoms if x["bead"] in DNA_BEADS]
    if not dna_atoms:
        die(f"{a.gro}: no DNA beads. aa_2_cg.jl was given no nucleic acid, or "
            "it was dropped before coarse-graining.")
    strands, res_name_of = split_dna_strands_unequal(dna_atoms)

    st = gemmi.read_structure(a.structure)
    st.setup_entities()
    nucl = {}
    for ch in st[0]:
        res = [r for r in ch
               if gemmi.find_tabulated_residue(r.name)
               and gemmi.find_tabulated_residue(r.name).is_nucleic_acid()]
        if res:
            nucl[ch.name] = res
    if len(nucl) != 2:
        die(f"{a.structure}: {len(nucl)} nucleic chain(s), expected 2. Without "
            "a duplex there is no base-pair axis to carry over.")
    # sorted() so the axis chain is the same one native_footprint.py reports
    # (it does (an, ares), (bn, bres) = sorted(nucl.items())).
    chains = sorted(nucl.items())
    (s_a, res_a, name_a), (s_b, res_b, name_b) = match_strands_to_chains(
        strands, res_name_of, chains)

    bp_of_b, why = pair_strands(res_a, res_b, lo=a.pair_lo, hi=a.pair_hi)
    if bp_of_b is None:
        die(f"could not pair strands {name_a} and {name_b} ({why}); the "
            "base-pair axis cannot be carried over")
    axis = sorted(bp_of_b.values())
    axis_min = axis[0]
    n_axis = axis[-1] - axis_min + 1
    print(f"[cg_native_bead_map] axis from {a.structure}: chain {name_a} "
          f"{axis_min}..{axis[-1]} ({len(bp_of_b)} bp over {n_axis} position(s))")
    if len(bp_of_b) != n_axis:
        print(f"  NOTE: {n_axis - len(bp_of_b)} unpaired position(s) inside the "
              "axis; nt_index keeps the gap, so a footprint cannot run across it")

    # nt_index per CG residue number, via the atomic residue it came from.
    nt_of_res, strand_of_res = {}, {}
    for strand, res, label in ((s_a, res_a, 1), (s_b, res_b, 2)):
        for cg_res_no, atomic in zip(strand, res):
            num = atomic.seqid.num
            partner = num if label == 1 else bp_of_b.get(num)
            nt_of_res[cg_res_no] = (None if partner is None
                                    else partner - axis_min + 1)
            strand_of_res[cg_res_no] = label

    # ---- protein beads: author numbering, then site and element ----
    # The .gro renumbers residues 1..N continuously and discards author
    # numbering, and a deposited model has internal gaps - 6CT9 has four, the
    # same breaks that produce aa_2_cg.jl's "abnormal bond length" warnings. A
    # positional mapping would therefore be off by the cumulative gap size
    # after the first break, so CG protein residues are matched to the
    # structure's amino acids in order and CHECKED by residue name.
    pro_atoms = [x for x in atoms if x["bead"] in PROTEIN_BEADS]
    res_id_of, site_of, element_of = {}, {}, {}
    if a.sites:
        cg_res = []
        for x in pro_atoms:
            if not cg_res or cg_res[-1][0] != x["res_no"]:
                cg_res.append((x["res_no"], x["res_name"]))
        res_id_of, _named = protein_res_ids(a.structure, cg_res)
        sites, elements, _prov = read_site_table(a.sites)
        for cg_no, auth in res_id_of.items():
            site_of[cg_no] = ",".join(sorted(n for n, v in sites.items()
                                             if auth in v))
            element_of[cg_no] = ",".join(sorted(n for n, v in elements.items()
                                                if auth in v))
        hit = {n: sum(1 for auth in res_id_of.values() if auth in v)
               for n, v in sites.items()}
        miss = {n: sorted(v - set(res_id_of.values())) for n, v in sites.items()}
        print(f"[cg_native_bead_map] sites from {a.sites}: " + ", ".join(
            f"{n} {hit[n]}/{len(sites[n])}" for n in sorted(sites)))
        for n in sorted(miss):
            if miss[n]:
                print(f"  NOTE: site {n} residue(s) {miss[n]} are not in the "
                      "model (unmodelled or outside the construct), so they "
                      "cannot be contacted and still count in the denominator")

    # Counted as the rows are WRITTEN. An earlier version counted unpaired
    # RESIDUES and reported them as beads, so the summary said 3 where the file
    # held 9 - three beads per nucleotide.
    written = {"protein": 0, "dna": 0, "dna_unpaired": 0}
    with open(a.out_bead_map, "w") as fh:
        extra = "\tres_id\tsite\telement" if a.sites else ""
        fh.write("bead_index\trole\tnt_index\tstrand\tcopy" + extra + "\n")
        # 0-based: extract_occupancy.py requires bead_index to be 0..N-1 with
        # no gaps, because it indexes the coordinate array directly.
        for i, x in enumerate(atoms):
            if x["bead"] in PROTEIN_BEADS:
                tail = ""
                if a.sites:
                    rid = res_id_of[x["res_no"]]
                    tail = f"\t{rid}\t{site_of[x['res_no']]}\t{element_of[x['res_no']]}"
                fh.write(f"{i}\tprotein\t\t\t1{tail}\n")
                written["protein"] += 1
                continue
            nt = nt_of_res[x["res_no"]]
            if nt is None:
                # kept so bead_index still indexes coords; excluded from the
                # measurement because neither role selection matches this value
                fh.write(f"{i}\tdna_unpaired\t\t{strand_of_res[x['res_no']]}\t1"
                         + ("\t\t\t" if a.sites else "") + "\n")
                written["dna_unpaired"] += 1
            else:
                fh.write(f"{i}\tdna\t{nt}\t{strand_of_res[x['res_no']]}\t1"
                         + ("\t\t\t" if a.sites else "") + "\n")
                written["dna"] += 1

    if sum(written.values()) != len(atoms):
        die(f"wrote {sum(written.values())} bead-map rows for {len(atoms)} "
            "beads; bead_index would not index the coordinate array")
    np.savez_compressed(a.out_npz, coords=coords[None, :, :])
    print(f"[cg_native_bead_map] wrote {a.out_npz} (1 frame, {len(atoms)} beads, "
          f"Angstrom) and {a.out_bead_map}")
    print(f"  beads: protein {written['protein']}, dna {written['dna']}, "
          f"dna_unpaired {written['dna_unpaired']} "
          f"(strands {len(s_a)} and {len(s_b)} nt)")


if __name__ == "__main__":
    main()
