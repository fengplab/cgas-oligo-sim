#!/usr/bin/env python3
"""A duplex whose pooled footprint is longer than either strand's.

Strand D runs 1..24 with C1' on the axis; strand E runs 1..24 antiparallel, so
E residue j pairs with D residue 25-j, identified by a 10.4 A C1'-C1' distance -
the script must find that geometrically, not from the numbering.

The protein touches D at 10, 11, 12 (one run of 3) and E at 11, 12, which are
base pairs 14 and 13 (one run of 2). Pooled over the duplex those become base
pairs 10..14, a single run of 5 - longer than either strand alone, which is the
whole point of pooling and what extract_occupancy actually computes.
"""
import argparse

import gemmi

RISE, C1C1, REACH = 3.4, 10.4, 3.6
DNA_LEN = 24
D_CONTACTS = [10, 11, 12]          # along strand D
E_CONTACTS = [11, 12]              # along strand E == base pairs 14, 13


def nucleotide(name, num, x, z):
    res = gemmi.Residue()
    res.name = name
    res.seqid = gemmi.SeqId(num, " ")
    atom = gemmi.Atom()
    atom.name = "C1'"
    atom.element = gemmi.Element("C")
    atom.pos = gemmi.Position(x, 0.0, z)
    res.add_atom(atom)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    st = gemmi.Structure()
    st.name = "DUPFIX"
    model = gemmi.Model("1")

    d = gemmi.Chain("D")
    for i in range(1, DNA_LEN + 1):
        d.add_residue(nucleotide("DA", i, 0.0, RISE * i))
    model.add_chain(d)

    e = gemmi.Chain("E")
    for j in range(1, DNA_LEN + 1):
        # antiparallel: E j sits opposite D (25 - j)
        e.add_residue(nucleotide("DT", j, C1C1, RISE * (DNA_LEN + 1 - j)))
    model.add_chain(e)

    p = gemmi.Chain("P")
    n = 0
    for nt in D_CONTACTS:
        n += 1
        res = gemmi.Residue()
        res.name = "ALA"
        res.seqid = gemmi.SeqId(n, " ")
        atom = gemmi.Atom()
        atom.name = "CA"
        atom.element = gemmi.Element("C")
        atom.pos = gemmi.Position(0.0, REACH, RISE * nt)
        res.add_atom(atom)
        p.add_residue(res)
    for nt in E_CONTACTS:
        n += 1
        res = gemmi.Residue()
        res.name = "ALA"
        res.seqid = gemmi.SeqId(n, " ")
        atom = gemmi.Atom()
        atom.name = "CA"
        atom.element = gemmi.Element("C")
        atom.pos = gemmi.Position(C1C1, REACH, RISE * (DNA_LEN + 1 - nt))
        res.add_atom(atom)
        p.add_residue(res)
    model.add_chain(p)

    st.add_model(model)
    st.setup_entities()
    st.write_pdb(a.out)
    pooled = sorted(set(D_CONTACTS) | {DNA_LEN + 1 - j for j in E_CONTACTS})
    print(f"wrote {a.out}: D contacts {D_CONTACTS} (run {len(D_CONTACTS)}), "
          f"E contacts {E_CONTACTS} (run {len(E_CONTACTS)}), "
          f"pooled base pairs {pooled[0]}..{pooled[-1]} (run {len(pooled)})")


if __name__ == "__main__":
    main()
