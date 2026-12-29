#!/usr/bin/env python3
"""A synthetic protein-DNA complex with a footprint known by construction.

Chain D is a 24-nt strand, one heavy atom per residue, 3.4 A apart along z.
Chain A contacts nucleotides 6..19 at 3.8 A - inside a 4.0 A cutoff, outside a
3.5 A one, so the measured footprint must depend on the cutoff in a way the
test can predict. Chain B contacts 1..10, which reaches the construct's first
residue, so the censoring warning must fire for B and not for A.
"""
import argparse

import gemmi

RISE, GAP = 3.4, 3.8
DNA_LEN = 24
CONTACTS = {"A": range(6, 20), "B": range(1, 11)}   # 14 nt and 10 nt
# Chain C carries TWO atoms per residue: one too far for the tighter cutoffs and
# one inside them. A measurement that stopped at the first neighbour it found
# would miss the near atom whenever the far one came first, and under-report C's
# footprint at 4.0 A.
C_CONTACTS = range(12, 22)          # 10 nt
C_FAR, C_NEAR = 4.9, 3.6


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    st = gemmi.Structure()
    st.name = "FOOTFIX"
    model = gemmi.Model("1")

    dna = gemmi.Chain("D")
    for i in range(1, DNA_LEN + 1):
        res = gemmi.Residue()
        res.name = "DA"
        res.seqid = gemmi.SeqId(i, " ")
        atom = gemmi.Atom()
        atom.name = "P"
        atom.element = gemmi.Element("P")
        atom.pos = gemmi.Position(0.0, 0.0, RISE * i)
        res.add_atom(atom)
        dna.add_residue(res)
    model.add_chain(dna)

    for cname, which in CONTACTS.items():
        ch = gemmi.Chain(cname)
        x = GAP if cname == "A" else -GAP
        for j, nt in enumerate(which, start=1):
            res = gemmi.Residue()
            res.name = "ALA"
            res.seqid = gemmi.SeqId(j, " ")
            atom = gemmi.Atom()
            atom.name = "CA"
            atom.element = gemmi.Element("C")
            atom.pos = gemmi.Position(x, 0.0, RISE * nt)
            res.add_atom(atom)
            ch.add_residue(res)
        model.add_chain(ch)

    ch = gemmi.Chain("C")
    for j, nt in enumerate(C_CONTACTS, start=1):
        res = gemmi.Residue()
        res.name = "GLY"
        res.seqid = gemmi.SeqId(j, " ")
        for nm, dist in (("CB", C_FAR), ("CA", C_NEAR)):
            atom = gemmi.Atom()
            atom.name = nm
            atom.element = gemmi.Element("C")
            atom.pos = gemmi.Position(0.0, dist, RISE * nt)
            res.add_atom(atom)
        ch.add_residue(res)
    model.add_chain(ch)

    st.add_model(model)
    st.setup_entities()
    st.write_pdb(a.out)
    print(f"wrote {a.out}: DNA 1..{DNA_LEN}; "
          + "; ".join(f"chain {c} contacts {min(w)}..{max(w)} ({len(w)} nt)"
                      for c, w in CONTACTS.items())
          + f"; chain C contacts {min(C_CONTACTS)}..{max(C_CONTACTS)} "
            f"({len(C_CONTACTS)} nt, two atoms per residue at "
            f"{C_NEAR} and {C_FAR} A)")


if __name__ == "__main__":
    main()
