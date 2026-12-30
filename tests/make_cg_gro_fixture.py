#!/usr/bin/env python3
"""Write a .gro shaped like aa_2_cg.jl's output, from an all-atom PDB.

Enough of the real thing to exercise cg_native_bead_map.py: one CA per amino
acid, and DP/DS/DB per nucleotide with the 5'-terminal DP omitted, which is the
structural signal the strand split depends on. Residue numbers run continuously
across chains, as the tool's output does, so they cannot identify strands.

--trim-5prime drops nucleotides from the FIRST nucleic chain's 5' end in both
the .gro and the companion PDB, giving a duplex with an overhang - the shape of
a deposited complex such as 6CT9 (13 nt against 16) and the case the pipeline's
own blunt-duplex rule refuses.
"""
from __future__ import annotations

import argparse

import gemmi

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-pdb", required=True)
    ap.add_argument("--out-gro", required=True)
    ap.add_argument("--out-pdb", required=True,
                    help="the structure matching the .gro, after any trim")
    ap.add_argument("--trim-5prime", type=int, default=0)
    a = ap.parse_args()

    st = gemmi.read_structure(a.in_pdb)
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_empty_chains()
    model = st[0]

    trimmed = False
    for ch in model:
        res = list(ch)
        info = gemmi.find_tabulated_residue(res[0].name)
        if a.trim_5prime and not trimmed and info and info.is_nucleic_acid():
            del ch[:a.trim_5prime]
            trimmed = True
    st.write_pdb(a.out_pdb)

    rows, res_no = [], 0
    for ch in model:
        for i, r in enumerate(ch):
            info = gemmi.find_tabulated_residue(r.name)
            res_no += 1
            if info and info.is_amino_acid():
                at = r.find_atom("CA", "*")
                if at is None:
                    raise SystemExit(f"residue {r.name}{r.seqid.num} has no CA")
                rows.append((res_no, r.name, "CA", at.pos))
            elif info and info.is_nucleic_acid():
                at = r.find_atom("C1'", "*")
                if at is None:
                    raise SystemExit(f"residue {r.name}{r.seqid.num} has no C1'")
                # the 5'-terminal nucleotide has no phosphate bead
                beads = ["DS", "DB"] if i == 0 else ["DP", "DS", "DB"]
                for k, b in enumerate(beads):
                    p = gemmi.Position(at.pos.x + 0.3 * k, at.pos.y, at.pos.z)
                    rows.append((res_no, r.name, b, p))
            else:
                raise SystemExit(f"residue {r.name} is neither amino nor nucleic")

    with open(a.out_gro, "w") as fh:
        fh.write("cg fixture\n")
        fh.write(f"{len(rows):>12d}\n")
        for i, (rn, name, bead, p) in enumerate(rows, start=1):
            # a .gro is nm
            fh.write(f"{rn:>5d}{name:>5s}{bead:>5s}{i:>5d}"
                     f"{p.x / 10.0:>8.3f}{p.y / 10.0:>8.3f}{p.z / 10.0:>8.3f}\n")
        fh.write(f"{20.0:>10.5f}{20.0:>10.5f}{20.0:>10.5f}\n")
    print(f"wrote {a.out_gro}: {len(rows)} beads, trim={a.trim_5prime}")


if __name__ == "__main__":
    main()
