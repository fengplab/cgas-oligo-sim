#!/usr/bin/env python3
"""Distort a model in the two ways explain_drift.py must tell apart.

--degrees/--from-residue rotates the chain from one residue onward about that
residue's C-alpha, keeping every segment internally rigid: the hinge motion a
loop closure produces when it drags the flanks instead of building a loop.

--drop-first removes the first residue, so the model no longer has the length
numbering.tsv describes and every index past it pairs the wrong residue.
"""
from __future__ import annotations

import argparse
import math

import gemmi


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--from-residue", type=int)
    ap.add_argument("--degrees", type=float, default=0.0)
    ap.add_argument("--drop-first", action="store_true")
    args = ap.parse_args()

    st = gemmi.read_structure(args.model)
    st.setup_entities()
    chain = st[0][0]

    if args.drop_first:
        del chain[0]
    elif args.from_residue is not None:
        hits = [r for r in chain if r.seqid.num == args.from_residue]
        if not hits:
            raise SystemExit(f"residue {args.from_residue} not in chain "
                             f"{chain.name}")
        pivot = hits[0].sole_atom("CA").pos
        c = math.cos(math.radians(args.degrees))
        s = math.sin(math.radians(args.degrees))
        for res in chain:
            if res.seqid.num < args.from_residue:
                continue
            for atom in res:
                dx = atom.pos.x - pivot.x
                dy = atom.pos.y - pivot.y
                atom.pos = gemmi.Position(pivot.x + c * dx - s * dy,
                                          pivot.y + s * dx + c * dy,
                                          atom.pos.z)
    else:
        raise SystemExit("give --from-residue with --degrees, or --drop-first")

    st.setup_entities()
    st.write_pdb(args.out)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
