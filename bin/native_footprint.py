#!/usr/bin/env python3
"""cGAS's footprint on DNA, measured from a structure rather than guessed.

params.footprint_min decides how many contiguous contacted nucleotides count as
binding, and it has never been calibrated. On the smoke run it sits at the
median of the observed footprint distribution, so it discards about half the
contact frames - a threshold that consequential should come from the protein's
real footprint, not a round number.

This measures that footprint on an all-atom complex (6CT9 for cGAS): for each
protein chain, the nucleotides whose heavy atoms come within a cutoff of the
protein's, and the longest CONTIGUOUS run of them - the same quantity
extract_occupancy computes, in base pairs.

TWO THINGS IT WILL NOT DO FOR YOU.

  * It reports all-atom heavy-atom contacts, which is NOT the pipeline's bead
    distance. A 4 A heavy-atom contact and a 12 A bead-centre contact are
    different measurements of the same interface, and the bead footprint is
    normally the wider of the two. Treat this as the structural floor, and use
    calibrate_thresholds on a coarse-grained copy of the same complex for the
    number in pipeline units. --help-cg prints how.

  * It cannot report a footprint longer than the DNA in the crystal. Crystal
    constructs are short, and if the contacted run reaches either end of the
    duplex the true footprint is censored by the construct and the number is a
    lower bound. This is checked and said out loud, because a footprint that
    exactly equals the construct length looks like a measurement and is not.

Contacts are counted per (protein chain, nucleic chain) pair, because cGAS
dimerises on DNA and the pipeline simulates a monomer: a footprint summed over
both protomers would be roughly twice what the simulation can produce.

It then also reports the DUPLEX-POOLED footprint, which is the quantity
extract_occupancy actually computes. That code takes nt_index from every
contacted bead with no strand distinction, and merge_cg_system.py numbers the
second strand in reverse, so a pipeline footprint is a run of consecutive BASE
PAIRS pooled across both strands - not a run along one strand. Pooling can only
lengthen the run: contacts on opposite strands at neighbouring base pairs join
into one footprint where the per-strand figures show two short ones. Base pairs
are identified geometrically, from C1'-C1' distance, rather than assumed from
residue numbering, because deposited strands often differ in length and
numbering - in 6CT9 one strand is 4..16 and the other 1..16.
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict

import gemmi


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


CG_HELP = """To get the footprint in the pipeline's own units, coarse-grain the
same complex and let calibrate_thresholds measure it with the pipeline's rule:

  1. Confirm the prepared structure still has its DNA chains:
       python3 bin/native_footprint.py --structure <prepared.cif> --list-chains

  2. Coarse-grain the complex in the genesis-cg image (the address is in
     docs/containers.tsv), with the same force fields the pipeline uses.

  3. Turn the resulting .gro and .itp into a one-frame trajectory and bead map,
     then:
       python3 bin/calibrate_thresholds.py --run-dir <dir with that npz> \\
           --bead-map <bead map> --box-angstrom <box> --equil-frac 0 \\
           --cutoffs 8 10 12 14 16 --footprints 4 6 8 10 12 14 16

     Section 2 of its output is the footprint distribution at each candidate
     contact cutoff, measured by the same code the pipeline runs. For a single
     native structure the distribution collapses to one value per cutoff: the
     native footprint in bead units.

Step 3 needs a converter that does not exist yet; it depends on what aa_2_cg.jl
emits for a protein-DNA complex, which has not been checked.
"""


def is_nucleic(res: gemmi.Residue) -> bool:
    return gemmi.find_tabulated_residue(res.name) is not None and \
        gemmi.find_tabulated_residue(res.name).is_nucleic_acid()


def is_amino(res: gemmi.Residue) -> bool:
    return gemmi.find_tabulated_residue(res.name) is not None and \
        gemmi.find_tabulated_residue(res.name).is_amino_acid()


def heavy_atoms(res: gemmi.Residue):
    return [a for a in res if a.element != gemmi.Element("H")]


def c1_prime(res):
    for a in res:
        if a.name == "C1'":
            return a
    return None


def pair_strands(res_a, res_b, lo=8.0, hi=12.0):
    """{chain-b residue number: chain-a residue number} for Watson-Crick pairs.

    Identified from C1'-C1' distance, about 10.4 A across a WC pair, rather than
    from residue numbering, which deposited structures do not make comparable
    between strands. Each chain-b residue is matched to its nearest chain-a
    partner inside the window, and each chain-a residue is used at most once.
    """
    ca = [(r, c1_prime(r)) for r in res_a]
    cb = [(r, c1_prime(r)) for r in res_b]
    if any(c is None for _, c in ca) or any(c is None for _, c in cb):
        return None, "a nucleotide has no C1' atom"
    out, used = {}, set()
    for rb, c1b in cb:
        best = None
        for ra, c1a in ca:
            if ra.seqid.num in used:
                continue
            d = c1a.pos.dist(c1b.pos)
            if lo <= d <= hi and (best is None or d < best[1]):
                best = (ra.seqid.num, d)
        if best:
            out[rb.seqid.num] = best[0]
            used.add(best[0])
    if not out:
        return None, "no base pairs found by C1'-C1' distance"
    return out, None


def runs(sorted_nums):
    """[(start, end)] of maximal consecutive integer runs."""
    out = []
    for n in sorted_nums:
        if out and n == out[-1][1] + 1:
            out[-1][1] = n
        else:
            out.append([n, n])
    return [(a, b) for a, b in out]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--structure", help="mmCIF or PDB of the complex")
    ap.add_argument("--cutoffs", type=float, nargs="+",
                    default=[3.5, 4.0, 4.5, 5.0],
                    help="heavy-atom contact cutoffs, angstrom")
    ap.add_argument("--model", type=int, default=1, help="model number to use")
    ap.add_argument("--min-chain-residues", type=int, default=5,
                    help="a chain needs this many residues of a kind to count "
                         "as protein or nucleic. Kept low on purpose: silently "
                         "dropping a short peptide that contacts the DNA is "
                         "worse than listing one that does not.")
    ap.add_argument("--list-chains", action="store_true",
                    help="just report what chains the file holds, and stop")
    ap.add_argument("--help-cg", action="store_true",
                    help="print how to get this in pipeline bead units, and stop")
    ap.add_argument("--out", help="optional TSV, one row per chain pair and cutoff")
    a = ap.parse_args()

    if a.help_cg:
        print(CG_HELP)
        return
    if not a.structure:
        die("--structure is required (or --help-cg)")
    if any(c <= 0 for c in a.cutoffs):
        die("--cutoffs must all be > 0")

    st = gemmi.read_structure(a.structure)
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    if len(st) < a.model:
        die(f"{a.structure} has {len(st)} model(s); --model {a.model} is out of range")
    model = st[a.model - 1]

    prot, nucl = {}, {}
    for chain in model:
        aa = [r for r in chain if is_amino(r)]
        na = [r for r in chain if is_nucleic(r)]
        if len(aa) >= a.min_chain_residues:
            prot[chain.name] = aa
        if len(na) >= a.min_chain_residues:
            nucl[chain.name] = na
    print(f"[native_footprint] {a.structure}: model {a.model}, "
          f"{len(model)} chain(s)")
    for name, res in sorted(prot.items()):
        print(f"  protein chain {name}: {len(res)} residues")
    for name, res in sorted(nucl.items()):
        nums = [r.seqid.num for r in res]
        print(f"  nucleic chain {name}: {len(res)} residues, "
              f"numbered {min(nums)}..{max(nums)}")
    if a.list_chains:
        return
    if not prot:
        die(f"no protein chain with >= {a.min_chain_residues} residues; is this "
            "the right file?")
    if not nucl:
        die(f"no nucleic chain with >= {a.min_chain_residues} residues. A "
            "prepared structure may have "
            "had its DNA stripped; measure the footprint on the original "
            "deposited complex instead")

    ns = gemmi.NeighborSearch(model, st.cell, max(a.cutoffs)).populate()
    rows, contacted_sets = [], {}
    print()
    for pname, pres in sorted(prot.items()):
        for nname, nres in sorted(nucl.items()):
            nums = sorted(r.seqid.num for r in nres)
            lo, hi = nums[0], nums[-1]
            by_cut = {c: set() for c in a.cutoffs}
            for res in nres:
                for atom in heavy_atoms(res):
                    marks = ns.find_atoms(atom.pos, '\0', radius=max(a.cutoffs))
                    for m in marks:
                        cra = m.to_cra(model)
                        if cra.chain.name != pname or not is_amino(cra.residue):
                            continue
                        if cra.atom.element == gemmi.Element("H"):
                            continue
                        d = cra.atom.pos.dist(atom.pos)
                        for c in a.cutoffs:
                            if d <= c:
                                by_cut[c].add(res.seqid.num)
                        # No break: find_atoms returns neighbours in no
                        # particular order, so stopping at the first protein
                        # atom would miss a nearer one examined later and
                        # under-report the footprint at the tighter cutoffs.
            if not any(by_cut.values()):
                continue
            print(f"  protein {pname} on DNA {nname}  "
                  f"(construct {lo}..{hi}, {len(nums)} nt)")
            print(f"    {'cutoff':>7} {'contacted':>10} {'longest run':>12} "
                  f"{'runs':>6}  note")
            for c in a.cutoffs:
                hit = sorted(by_cut[c])
                rr = runs(hit)
                longest = max((b - s + 1 for s, b in rr), default=0)
                at_end = bool(hit) and (hit[0] == lo or hit[-1] == hi)
                note = "LOWER BOUND: reaches the construct end" if at_end else ""
                print(f"    {c:>5.1f} A {len(hit):>10} {longest:>12} "
                      f"{len(rr):>6}  {note}")
                contacted_sets[(pname, nname, c)] = set(hit)
                rows.append({"protein_chain": pname, "nucleic_chain": nname,
                             "cutoff_angstrom": c, "nt_contacted": len(hit),
                             "longest_contiguous_run": longest,
                             "n_runs": len(rr),
                             "construct_length": len(nums),
                             "reaches_construct_end": int(at_end),
                             "contacted": ",".join(str(x) for x in hit)})
            print()

    if not rows:
        die("no protein-DNA heavy-atom contacts found within the largest cutoff")

    # ---- the duplex-pooled footprint: what the pipeline actually computes ----
    if len(nucl) != 2:
        print(f"NOTE: {len(nucl)} nucleic chain(s), so no duplex to pool across. "
              "The pipeline's\n      footprint is a run of base pairs pooled "
              "over both strands, so the\n      per-strand figures above are "
              "not directly comparable to it.")
    else:
        (an, ares), (bn, bres) = sorted(nucl.items())
        bp_of_b, why = pair_strands(ares, bres)
        if bp_of_b is None:
            print(f"NOTE: could not pair strands {an} and {bn} ({why}), so the "
                  "duplex-pooled\n      footprint - the quantity the pipeline "
                  "computes - is not reported.")
        else:
            print(f"  Duplex-pooled footprint (what extract_occupancy computes)")
            print(f"    strands {an} and {bn}: {len(bp_of_b)} base pair(s) "
                  f"identified by C1'-C1' distance")
            axis = sorted(bp_of_b.values())
            axis_lo, axis_hi = axis[0], axis[-1]
            print(f"    base-pair axis spans {axis_lo}..{axis_hi} "
                  f"(in {an} numbering)")
            print(f"    {'cutoff':>7} {'bp contacted':>13} {'longest run':>12} "
                  f"{'runs':>6}  {'per-strand':>12}  note")
            for pname in sorted(prot):
                for c in a.cutoffs:
                    on_a = contacted_sets.get((pname, an, c), set())
                    on_b = contacted_sets.get((pname, bn, c), set())
                    bps = set(on_a) | {bp_of_b[n] for n in on_b if n in bp_of_b}
                    if not bps:
                        continue
                    rr = runs(sorted(bps))
                    longest = max((hi - lo + 1 for lo, hi in rr), default=0)
                    per = []
                    for nm, hits in ((an, on_a), (bn, on_b)):
                        pr = runs(sorted(hits))
                        per.append(f"{nm}:{max((h - l + 1 for l, h in pr), default=0)}")
                    # Censoring has to be computed here too. An earlier
                    # version hardcoded this to 0, which asserted the pooled
                    # footprint was a measurement without checking - and on
                    # 6CT9 one strand's own run does reach its construct end.
                    hit = sorted(bps)
                    at_end = hit[0] == axis_lo or hit[-1] == axis_hi
                    note = ("LOWER BOUND: reaches the axis end" if at_end
                            else "")
                    print(f"    {c:>5.1f} A {len(bps):>13} {longest:>12} "
                          f"{len(rr):>6}  {' '.join(per):>12}  {note}")
                    rows.append({"protein_chain": pname,
                                 "nucleic_chain": f"{an}+{bn} pooled",
                                 "cutoff_angstrom": c, "nt_contacted": len(bps),
                                 "longest_contiguous_run": longest,
                                 "n_runs": len(rr),
                                 "construct_length": len(bp_of_b),
                                 "reaches_construct_end": int(at_end),
                                 "contacted": ",".join(str(x) for x in hit)})
            unpaired_b = [r.seqid.num for r in bres if r.seqid.num not in bp_of_b]
            if unpaired_b:
                print(f"    note: {len(unpaired_b)} residue(s) of {bn} are "
                      f"unpaired and excluded from the pooled run")
            print()
    censored = sorted({(r["protein_chain"], r["nucleic_chain"]) for r in rows
                       if r["reaches_construct_end"]})
    if censored:
        print("NOTE: for " + ", ".join(f"{p}-{n}" for p, n in censored) +
              " the contacted run reaches an end of the crystal construct, so")
        print("      the footprint there is a LOWER BOUND, not a measurement.")
    print("These are heavy-atom contacts, not the pipeline's bead distances.")
    print("Run with --help-cg for how to get the number in pipeline units.")

    if a.out:
        import csv
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader(); w.writerows(rows)
        print(f"\n[native_footprint] -> {a.out}")


if __name__ == "__main__":
    main()
