#!/usr/bin/env python3
"""Synthetic cgas_cg.itp files in genesis_cg_tool's exact line formats.

Formats are copied from parser_top.jl at genesis_cg_tool 52b13a3a
(wr_itp_atm_line, wr_itp_pair_line, wr_itp_ang_line, wr_itp_dih_line), so
check_flexible_itp.py is tested against what the tool writes, not against a
guess. Ten beads, alanine except bead 4 = PHE and bead 5 = LYS; the
selection under test is beads 4-6, sequence 'FKA'.

Variants, one per way the selection can fail to take effect:
  good         flexible terms only on 4-6; structure terms and contacts
               elsewhere
  pair         a native contact 2-5 survives (IDR_nonlocal ignored)
  angle        a type-21 angle 3-4-5 survives (IDR_local ignored)
  dihedral     a type-41 dihedral 3-4-5-6 survives (IDR_local ignored)
  shifted      the same topology one bead longer at the N-terminus, so the
               selection sits one residue over
"""
import sys
from pathlib import Path


def atoms(names):
    out = ["[ atoms ]", ";       nr type     resnr  res atom   cg   charge     mass"]
    for i, n in enumerate(names, 1):
        out.append("%10d%5s%10d%5s%5s%5d %8.3f %8.3f" % (i, n, i, n, "CA", 1, 0.0, 100.0))
    return out


def pairs(lst):
    out = ["[ pairs ]"]
    for i, j in lst:
        out.append("%10d%10d%10d%15.4E%15.4E" % (i, j, 2, 0.6, 1.0))
    return out


def angles(lst):
    out = ["[ angles ]"]
    for i, j, k, f in lst:
        if f == 21:
            out.append("%10d%10d%10d%5d%15.4E%15.4E%15.4E" % (i, j, k, f, 0.6, 1.0, 0.01))
        else:
            out.append("%10d%10d%10d%5d" % (i, j, k, f))
    return out


def dihedrals(lst):
    out = ["[ dihedrals ]"]
    for i, j, k, l, f in lst:
        if f in (21, 41, 43):
            out.append("%10d%10d%10d%10d%5d%15.4E%15.4E%15.4E" % (i, j, k, l, f, 1.0, 1.0, 0.1))
        else:
            out.append("%10d%10d%10d%10d%5d" % (i, j, k, l, f))
    return out


def build(variant, n=10, offset=0):
    names = ["ALA"] * n
    names[3 + offset], names[4 + offset] = "PHE", "LYS"
    sel = {4 + offset, 5 + offset, 6 + offset}
    flex_ang = [(i, i + 1, i + 2, 22) for i in range(1, n - 1)]
    struct_ang = [(i, i + 1, i + 2, 21) for i in range(1, n - 1)
                  if not ({i, i + 1, i + 2} & sel)]
    flex_dih = [(i, i + 1, i + 2, i + 3, 52) for i in range(1, n - 2)]
    struct_dih = [(i, i + 1, i + 2, i + 3, 41) for i in range(1, n - 2)
                  if not ({i, i + 1, i + 2, i + 3} & sel)]
    prs = [(1, 9), (2, 10), (1, 10)]
    if variant == "pair":
        prs.append((2, 5))
    if variant == "angle":
        struct_ang.append((3, 4, 5, 21))
    if variant == "dihedral":
        struct_dih.append((3, 4, 5, 6, 41))
    lines = ["[ moleculetype ]", "cgas_cg 3", ""]
    lines += atoms(names) + [""] + pairs(prs) + [""]
    lines += angles(flex_ang + struct_ang) + [""]
    lines += dihedrals(flex_dih + struct_dih) + [""]
    return "\n".join(lines) + "\n"


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for v in ("good", "pair", "angle", "dihedral"):
        (out / f"flex_{v}.itp").write_text(build(v))
    # one extra N-terminal bead: the FKA residues are now beads 5-7
    (out / "flex_shifted.itp").write_text(build("good", n=11, offset=1))


if __name__ == "__main__":
    main()
