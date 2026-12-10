#!/usr/bin/env python3
"""Prove that a flexible-span selection actually reached the AICG2+ topology.

GENESIS_SETUP passes aa_2_cg.jl a TOML declaring some beads
AICG2p_IDR_local and AICG2p_IDR_nonlocal. If the TOML is ignored, misread or
names the wrong beads, aa_2_cg.jl still writes a perfectly good-looking .itp
and the loops stay pinned to the conformation that was supposed to be
released. The rosetta_gaps blueprint bug was exactly that shape: a setting
that reached two files but not the one that mattered. So this reads the
output, not the input, and fails unless the .itp says what was asked.

What coarse_graining.jl does with the two selections (genesis_cg_tool
52b13a3a, read from source):
  AICG2p_IDR_nonlocal  every Go native contact ([ pairs ], function type 2)
                       with either bead selected is skipped.
  AICG2p_IDR_local     the structure-based Gaussian 1-3 angle (type 21) and
                       1-4 dihedral (type 21, or 41/43 under the default
                       --use-safe-dihedral 1/3) are skipped for any term
                       touching a selected bead. The sequence-based flexible
                       terms - angle type 22, dihedral type 22 or 52 - are
                       added for every residue regardless, and remain.

Checks, all of which must pass:
  1. [ atoms ] holds exactly --n-beads entries: the bead numbering this
     selection was computed against is the numbering in this file.
  2. The selected beads' residue names spell --seq, so the selection sits on
     the intended residues and not one residue over.
  3. No [ pairs ] line involves a selected bead.
  4. Every [ angles ] line touching a selected bead is type 22.
  5. Every [ dihedrals ] line touching a selected bead is type 22 or 52.
  6. Positive controls: the selection is touched by at least one flexible
     angle, and the file still carries structure-based angles and native
     contacts elsewhere - so a topology with NO structure terms at all (a
     different failure) cannot pass as "flexible".

Standard library only: it runs inside the GENESIS_SETUP task.
"""
from __future__ import annotations

import argparse
import sys

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "HSD": "H", "HSE": "H", "HSP": "H",
}
FLEX_ANGLE = {22}
FLEX_DIHEDRAL = {22, 52}
STRUCT_ANGLE = {21}


def parse_ranges(spec: str) -> list[int]:
    out: list[int] = []
    for piece in [p.strip() for p in spec.split(",") if p.strip()]:
        a, _, b = piece.partition("-")
        lo, hi = int(a), int(b or a)
        out.extend(range(lo, hi + 1))
    return sorted(set(out))


def read_sections(path: str) -> dict[str, list[list[str]]]:
    sections: dict[str, list[list[str]]] = {}
    current = None
    with open(path) as fh:
        for raw in fh:
            line = raw.split(";", 1)[0].strip()
            if not line:
                continue
            if line.startswith("["):
                current = line.strip("[] ").lower()
                sections.setdefault(current, [])
                continue
            if current is not None:
                sections[current].append(line.split())
    return sections


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--itp", required=True)
    ap.add_argument("--beads", required=True,
                    help="selected bead ranges, e.g. 93-100,130-144")
    ap.add_argument("--n-beads", type=int, required=True)
    ap.add_argument("--seq", required=True,
                    help="one-letter sequence of the selected beads, in order")
    args = ap.parse_args()

    sel = parse_ranges(args.beads)
    if not sel:
        sys.exit("check_flexible_itp: empty selection; nothing to check")
    selset = set(sel)
    sec = read_sections(args.itp)
    problems: list[str] = []

    atoms = sec.get("atoms", [])
    if len(atoms) != args.n_beads:
        problems.append(f"[ atoms ] has {len(atoms)} beads, expected "
                        f"{args.n_beads}: bead numbering differs from the file "
                        "the selection was computed against")
    names = {int(a[0]): a[3] for a in atoms if len(a) >= 4}
    got = "".join(THREE_TO_ONE.get(names.get(b, ""), "?") for b in sel)
    if got != args.seq:
        problems.append(f"selected beads spell {got!r}, expected "
                        f"{args.seq!r}: the selection is not on the intended "
                        "residues")

    pairs = sec.get("pairs", [])
    bad_pairs = [p for p in pairs if int(p[0]) in selset or int(p[1]) in selset]
    if bad_pairs:
        problems.append(f"{len(bad_pairs)} native contact(s) in [ pairs ] "
                        f"involve selected beads, e.g. {bad_pairs[0][:3]}: "
                        "AICG2p_IDR_nonlocal did not take effect")

    flex_angles = struct_elsewhere = 0
    for a in sec.get("angles", []):
        idx, f = [int(x) for x in a[:3]], int(a[3])
        touches = any(i in selset for i in idx)
        if touches and f not in FLEX_ANGLE:
            problems.append(f"angle {idx} type {f} touches a selected bead: "
                            "a structure-based angle survived "
                            "AICG2p_IDR_local")
            break
        if touches:
            flex_angles += 1
        elif f in STRUCT_ANGLE:
            struct_elsewhere += 1

    for d in sec.get("dihedrals", []):
        idx, f = [int(x) for x in d[:4]], int(d[4])
        if any(i in selset for i in idx) and f not in FLEX_DIHEDRAL:
            problems.append(f"dihedral {idx} type {f} touches a selected "
                            "bead: a structure-based dihedral survived "
                            "AICG2p_IDR_local")
            break

    if flex_angles == 0:
        problems.append("no flexible angle touches the selection: it lands on "
                        "no bead of this chain")
    if struct_elsewhere == 0:
        problems.append("no structure-based (type 21) angle anywhere outside "
                        "the selection: this is not an AICG2+ topology with "
                        "flexible spans, it has no native structure at all")
    if not pairs:
        problems.append("[ pairs ] is empty: no native contacts anywhere")

    if problems:
        for p in problems:
            print(f"FAIL: {p}", file=sys.stderr)
        sys.exit(1)
    print(f"check_flexible_itp: OK - {len(sel)} of {len(atoms)} beads "
          f"flexible; {len(pairs)} native contacts remain, none involving "
          f"them; {flex_angles} flexible angle(s) touch the selection, "
          f"{struct_elsewhere} structure-based angle(s) remain elsewhere")


if __name__ == "__main__":
    main()
