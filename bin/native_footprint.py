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
    rows = []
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
