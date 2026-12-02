#!/usr/bin/env python3
"""Localise a stage-1 "residues outside every loop moved" failure.

check_models.py reports ONE number: the C-alpha RMSD over every residue no
loop covers, after superposing that same set. A large value has two very
different causes, and they need opposite fixes:

  pairing    the comparison lined up the wrong residues, so the number is an
             artefact of this script rather than of the model. Residue
             identities at the paired positions disagree.

  geometry   the model really is not superposable on the input. Two shapes:
             each fixed segment is internally rigid but the segments have
             moved relative to each other (Remodel closed the loops by
             hinging the fold, which nothing downstream can undo, because
             loopmodel holds everything outside the loop fixed), or the
             segments are themselves distorted (the scaffold was rebuilt).

This script decides between them and prints the per-segment breakdown. It
changes nothing and reads no score file.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import gemmi  # noqa: E402
from check_models import (ca_positions, direct_rmsd, fit, load_context,  # noqa: E402
                          loop_indices, protein_chain, read_model)


def fixed_pairs(numbering, loops: set[int]) -> list[tuple[int, int]]:
    """(input-pose, full-pose) 0-based pairs for residues no loop covers."""
    pairs = [(int(r["input_pose"]) - 1, int(r["full_pose"]) - 1)
             for _, r in numbering.iterrows() if r["input_pose"]]
    return [(i, f) for i, f in pairs if f not in loops]


def segments(fixed: list[tuple[int, int]]) -> list[list[tuple[int, int]]]:
    """Split the fixed pairs into runs contiguous in full-pose numbering."""
    out: list[list[tuple[int, int]]] = []
    for i, f in fixed:
        if out and f == out[-1][-1][1] + 1:
            out[-1].append((i, f))
        else:
            out.append([(i, f)])
    return out


def identity_mismatches(ref_chain: gemmi.Chain, mob_chain: gemmi.Chain,
                        fixed: list[tuple[int, int]]) -> list[str]:
    ref, mob = list(ref_chain), list(mob_chain)
    bad = []
    for i, f in fixed:
        if ref[i].name != mob[f].name:
            bad.append(f"input pose {i + 1} is {ref[i].name} but full pose "
                       f"{f + 1} is {mob[f].name}")
    return bad


def centroid(pos: list[gemmi.Position]) -> gemmi.Position:
    n = len(pos)
    return gemmi.Position(sum(p.x for p in pos) / n,
                          sum(p.y for p in pos) / n,
                          sum(p.z for p in pos) / n)


def report(work: Path, model: Path) -> int:
    ctx = load_context(work)
    prov, numbering = ctx["prov"], ctx["numbering"]
    loops = set(loop_indices(prov))
    fixed = fixed_pairs(numbering, loops)
    if not fixed:
        print("no fixed residues: every residue is inside a loop span")
        return 0

    ref_chain = protein_chain(read_model(work / "input.pdb"), prov["chain"])
    mob_chain = protein_chain(read_model(model), prov["chain"])
    ref, mob = ca_positions(ref_chain), ca_positions(mob_chain)
    need_ref = max(i for i, _ in fixed) + 1
    need_mob = max(f for _, f in fixed) + 1
    if len(ref) < need_ref or len(mob) < need_mob:
        print(f"\nLENGTH: the comparison needs {need_ref} residues in "
              f"input.pdb and {need_mob} in the model, but chain "
              f"{prov['chain']} holds {len(ref)} and {len(mob)}. The model is "
              "not the length numbering.tsv describes, so every index past "
              "the shortfall pairs the wrong residue.")
        return 1
    if any(ref[i] is None for i, _ in fixed) or \
       any(mob[f] is None for _, f in fixed):
        print("a paired residue has no C-alpha; cannot localise")
        return 2

    print(f"model            {model}")
    print(f"loop spans       "
          + ", ".join(f"{lp['lo']}-{lp['hi']}" for lp in prov["loops"]))

    bad = identity_mismatches(ref_chain, mob_chain, fixed)
    if bad:
        print(f"\nPAIRING: {len(bad)} of {len(fixed)} fixed positions pair "
              "residues of different identity. The RMSD is an artefact of the "
              "comparison, not a property of the model. First few:")
        for line in bad[:5]:
            print("   " + line)
        return 1
    print(f"pairing          all {len(fixed)} fixed positions pair the same "
          "residue identity, so the comparison is position-correct")

    _, whole, note = fit([ref[i] for i, _ in fixed], [mob[f] for _, f in fixed])
    print(f"whole fixed set  C-alpha RMSD {whole:.2f} A"
          + (f"  ({note})" if note else ""))

    segs = segments(fixed)
    print(f"\n{len(segs)} fixed segment(s), each fitted on itself. A segment "
          "under 3 residues\nunderdetermines Kabsch, so its internal RMSD is "
          "left blank and ignored:")
    print(f"  {'full pose':>14}  {'n':>4}  {'internal RMSD':>13}  "
          f"{'centroid shift':>14}")
    internal: list[float] = []
    untested: list[tuple[str, float]] = []
    for seg in segs:
        r = [ref[i] for i, _ in seg]
        m = [mob[f] for _, f in seg]
        shift = centroid(r).dist(centroid(m))
        span = f"{seg[0][1] + 1}-{seg[-1][1] + 1}"
        if len(seg) < 3:
            print(f"  {span:>14}  {len(seg):>4}  {'-':>13}  {shift:>14.2f}")
            untested.append((span, shift))
            continue
        _, rms, _ = fit(r, m)
        internal.append(rms)
        print(f"  {span:>14}  {len(seg):>4}  {rms:>13.2f}  {shift:>14.2f}")

    if not internal:
        print("\nno fixed segment reaches 3 residues, so the shape of the "
              "disagreement cannot be determined from this model alone.")
        return 1
    worst = max(internal)
    print()
    moved_short = [u for u in untested if u[1] > 0.5]
    if worst <= 0.5 and whole > 1.0:
        if moved_short:
            print("one segment is too short to test internally and its "
                  "centroid has moved, so it may be distorted rather than "
                  "merely displaced: "
                  + ", ".join(f"{sp} by {d:.2f} A" for sp, d in moved_short))
        print("GEOMETRY, hinge: every fixed segment is internally rigid "
              f"(worst internal RMSD {worst:.2f} A) but they cannot be "
              "superposed together. Remodel closed the loops by moving the "
              "segments relative to each other. loopmodel holds residues "
              "outside the loop fixed, so stage 2 inherits this fold and "
              "cannot repair it.")
    elif worst > 0.5:
        print(f"GEOMETRY, rebuilt: a fixed segment is internally distorted "
              f"(worst internal RMSD {worst:.2f} A). Residues the blueprint "
              "marks '.' were not kept. Check that the blueprint's fixed "
              "lines reached Remodel unaltered.")
    else:
        print("the fixed set superposes within tolerance; nothing to localise")
    return 0


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--model", help="one model; default every [0-9]*.pdb")
    args = ap.parse_args()

    work = Path(args.work_dir)
    models = [Path(args.model)] if args.model else sorted(
        work.glob("[0-9]*.pdb"),
        key=lambda p: int(p.stem) if p.stem.isdigit() else 1 << 30)
    if not models:
        sys.exit(f"no models found under {work}")
    for k, m in enumerate(models):
        if k:
            print()
        report(work, m)


if __name__ == "__main__":
    main()
