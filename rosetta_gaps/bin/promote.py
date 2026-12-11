#!/usr/bin/env python3
"""Write a chosen Rosetta model back into the deposited mmCIF, for structures.tsv.

The repaired file is the ORIGINAL mmCIF with the protein chain's coordinates
replaced, not a fresh file built from the model. That matters because
bin/prepare_structures.py reads categories a PDB-to-mmCIF conversion would
throw away:

  _struct_ref_seq_dif     the deposited substitution records, which the WT
                          reversion cross-checks its alignment against. Lose
                          them and crosscheck_agrees silently becomes None.
  _pdbx_struct_assembly*  what the dimer row expands with transform_to_assembly.
                          Lose them and that row dies.
  _pdbx_poly_seq_scheme   the SEQRES-to-coordinate map. Left stale it would
                          still describe the repaired residues as unobserved,
                          and find_gaps.py would offer to model them again.
                          This script updates it.

Everything except the protein chain is taken from the source file untouched, so
the DNA and the zinc are the deposited coordinates and not Rosetta's view of
them. Side chains NEAR a rebuilt loop do come from Rosetta: loopmodel repacks
loop neighbours unless -loops:fix_natsc is set, and it is not set here. For a
C-alpha coarse-grained model that is immaterial, but it is not the crystal.

Promotion is deliberately a separate command. One model becomes the native
state of the AICG2+ reference and nothing downstream can penalise it, so the
choice stays an explicit act with the spread report in front of you.

Alongside the mmCIF this writes <out>.flexible.tsv: every rebuilt loop span in
AUTHOR numbering, with the spread verdict for its gaps and, when --force
overrode an undetermined gap, the reason given. Author numbering is the only
numbering that survives prepare_structures.py; full-pose and bead indices are
both re-derived downstream from the file actually used. The sidecar is a
record, not a switch: a span becomes flexible in the CG model only when its
range is written into the flexible_auth column of structures.tsv, and
prepare_structures.py refuses a value that disagrees with this file.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

import gemmi
import pandas as pd


def die(msg: str) -> None:
    sys.exit(f"promote: {msg}")


def read_model(path: Path) -> gemmi.Structure:
    if path.suffix == ".gz":
        st = gemmi.read_pdb_string(gzip.decompress(path.read_bytes()).decode())
    else:
        st = gemmi.read_structure(str(path))
    st.setup_entities()
    return st


def is_amino_acid(res: gemmi.Residue) -> bool:
    info = gemmi.find_tabulated_residue(res.name)
    return bool(info and info.is_amino_acid())


def protein_part(mdl: gemmi.Model, name: str, where: str) -> int:
    """Index of the one chain object named `name` that holds the protein.

    gemmi groups _atom_site rows into chain objects by contiguity, so one
    author chain can arrive as several objects with the same name. wwPDB files
    write every polymer before any ligand, so 6CT9's chain A reads as A
    (protein), B and C (DNA), then A again (its zinc). Picking "the" chain by
    name then takes whichever part a loop happens to see last - the zinc - and
    a refusal on the count is the lucky outcome. Choose by content: exactly one
    part may contain amino acids.
    """
    parts = [i for i, c in enumerate(mdl) if c.name == name]
    if not parts:
        die(f"{where}: no chain {name}")
    prot = [i for i in parts if any(is_amino_acid(r) for r in mdl[i])]
    if len(prot) != 1:
        die(f"{where}: chain {name} arrives as {len(parts)} part(s), "
            f"{len(prot)} of them holding amino acids; expected exactly one "
            "protein part, so the residues to replace are ambiguous")
    return prot[0]


def flexible_spans(prov: dict, numbering: pd.DataFrame) -> list[dict]:
    """Each loop span of provenance.json, in author numbering.

    A span is written downstream as a single author range "a-b", which only
    means the right residues if author numbering is contiguous across it and
    carries no insertion codes. Refuse rather than write a range that would
    include or skip residues.
    """
    by_full = {int(r.full_pose): r for r in numbering.itertuples(index=False)}
    spans = []
    for lp in prov.get("loops", []):
        lo, hi = int(lp["lo"]), int(lp["hi"])
        rows = [by_full.get(i) for i in range(lo, hi + 1)]
        if any(r is None for r in rows):
            die(f"loop span {lo}-{hi} reaches outside numbering.tsv")
        if any(r.ins_code for r in rows):
            die(f"loop span {lo}-{hi} contains an insertion code; it cannot "
                "be written as one author range")
        auth = [int(r.auth_seq) for r in rows]
        if auth != list(range(auth[0], auth[0] + len(auth))):
            die(f"loop span {lo}-{hi} is not contiguous in author numbering "
                f"({auth[0]}..{auth[-1]} over {len(auth)} residues); a range "
                "would include or skip residues")
        spans.append({"full_lo": lo, "full_hi": hi,
                      "auth_lo": auth[0], "auth_hi": auth[-1],
                      "n_residues": len(auth),
                      "n_modelled": sum(1 for r in rows if r.modelled == "1"),
                      "gap_ids": list(lp.get("gap_ids", []))})
    return spans


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--model", required=True,
                    help="the model to promote, from models/ (.pdb or .pdb.gz)")
    ap.add_argument("--out", required=True,
                    help="output mmCIF, e.g. data/structures/6ct9.repaired.cif")
    ap.add_argument("--force", action="store_true",
                    help="write even though the spread report calls a rebuilt "
                         "gap undetermined")
    ap.add_argument("--force-reason", default="",
                    help="why an undetermined gap is being promoted anyway. "
                         "Required whenever --force overrides one, and "
                         "recorded in <out>.flexible.tsv, so the decision "
                         "travels with the file rather than staying in a "
                         "terminal")
    args = ap.parse_args()
    if args.force_reason and not args.force:
        die("--force-reason given without --force")

    work = Path(args.work_dir)
    prov = json.loads((work / "provenance.json").read_text())
    numbering = pd.read_csv(work / "numbering.tsv", sep="\t",
                            dtype=str).fillna("")
    expected = (work / "expected_sequence.txt").read_text().strip()
    chain_name = prov["chain"]

    report = work / "ngk_report.tsv"
    if report.exists():
        rep = pd.read_csv(report, sep="\t", dtype=str).fillna("")
        # check_models records each model by its path relative to the work
        # directory, because two array tasks both produce a "..._0001". Accept
        # either that label or a bare filename, but only when the filename is
        # unambiguous - promoting the wrong task's model would be invisible.
        target = Path(args.model)
        try:
            rel = str(target.resolve().relative_to(work.resolve()))
        except ValueError:
            rel = target.name
        row = rep[rep["model"] == rel]
        if row.empty:
            by_name = rep[rep["model"].apply(lambda m: Path(m).name == target.name)]
            if len(by_name) > 1:
                die(f"{target.name} matches {len(by_name)} rows in {report} "
                    f"({', '.join(by_name['model'])}). Pass the path as it "
                    "appears in the report.")
            row = by_name
        if row.empty:
            die(f"{Path(args.model).name} is not in {report}. Run "
                "check_models.py --stage ngk first: an unchecked model may "
                "carry a chain break or a shifted fixed region.")
        if row.iloc[0]["valid"] != "yes":
            die(f"{Path(args.model).name} FAILED validation: "
                f"{row.iloc[0]['problems']}")
    else:
        die(f"no {report}. Run check_models.py --stage ngk before promoting.")

    spread = work / "spread_report.tsv"
    verdict_of: dict[str, str] = {}
    forced = False
    if spread.exists():
        sp = pd.read_csv(spread, sep="\t", dtype=str).fillna("")
        verdict_of = dict(zip(sp["gap_id"], sp["verdict"]))
        undetermined = sp[sp["verdict"].str.contains("NOT determined")]
        if len(undetermined) and not args.force:
            print(undetermined.to_string(index=False), file=sys.stderr)
            die("the gap(s) above are not determined by the data: the top "
                "models disagree, so promoting one asserts a conformation the "
                "structure does not support. Decide deliberately and pass "
                "--force with --force-reason, and record it as a limitation.")
        if len(undetermined):
            if not args.force_reason.strip():
                die("--force overrides undetermined gap(s) "
                    f"({', '.join(undetermined['gap_id'])}) but no "
                    "--force-reason was given. Say why, e.g. 'loops declared "
                    "flexible in AICG2+ via flexible_auth'; it is recorded "
                    "with the file.")
            forced = True
    else:
        print("warning: no spread_report.tsv; the sidecar records no "
              "verdicts", file=sys.stderr)

    spans = flexible_spans(prov, numbering)

    model = read_model(Path(args.model))
    src_doc = gemmi.cif.read(prov["source_cif"])
    block = src_doc.sole_block()
    src = gemmi.make_structure_from_block(block)
    src.setup_entities()

    mchain = model[0][protein_part(model[0], chain_name, args.model)]
    # Only the amino acids are the chain numbering.tsv describes; a ligand that
    # Rosetta wrote into the same part is not rebuilt and not copied from here.
    mchain = [r for r in mchain if is_amino_acid(r)]
    if len(mchain) != len(numbering):
        die(f"{args.model} chain {chain_name} has {len(mchain)} residues, "
            f"numbering.tsv has {len(numbering)}. Refusing to map them.")

    # Rebuild the protein chain in author numbering, from the model.
    new_chain = gemmi.Chain(chain_name)
    rows = list(numbering.itertuples(index=False))
    for res, nrow in zip(mchain, rows):
        copy = gemmi.Residue()
        copy.name = res.name
        copy.seqid = gemmi.SeqId(str(nrow.auth_seq) +
                                 (nrow.ins_code if nrow.ins_code else ""))
        copy.het_flag = "A"
        for atom in res:
            copy.add_atom(atom)
        new_chain.add_residue(copy)

    seq_in = "".join(
        (lambda i: i.one_letter_code.upper() if i and i.one_letter_code else "X")
        (gemmi.find_tabulated_residue(r.name)) for r in new_chain)
    if seq_in != expected:
        die(f"the promoted chain's sequence does not match "
            f"expected_sequence.txt ({len(seq_in)} vs {len(expected)}).")

    # Replace only the protein part, and keep any ligand that shared it. A
    # zinc written straight after its protein (chain A as the last polymer, or
    # a PDB-format source) lands in the SAME part; replacing the part whole
    # would drop it with nothing to say so. The docstring's promise is that
    # everything but the protein comes from the source untouched.
    def n_ligands(mdl):
        return sum(1 for c in mdl if c.name == chain_name
                   for r in c if not is_amino_acid(r))
    ligands_before = n_ligands(src[0])
    idx = protein_part(src[0], chain_name, prov["source_cif"])
    for r in src[0][idx]:
        if not is_amino_acid(r):
            new_chain.add_residue(r)
    src[0].add_chain(new_chain, pos=idx)
    del src[0][idx + 1]
    src.setup_entities()

    # Coordinates only: leaving `assembly` off keeps the deposited assembly,
    # substitution and SEQRES categories exactly as they were.
    groups = gemmi.MmcifOutputGroups(False)
    groups.atoms = True
    groups.atom_type = True
    src.update_mmcif_block(block, groups)

    # The scheme must stop calling the repaired residues unobserved.
    table = block.find("_pdbx_poly_seq_scheme.",
                       ["pdb_strand_id", "pdb_seq_num", "mon_id",
                        "pdb_mon_id", "auth_mon_id"])
    if len(table):
        want = {str(r.auth_seq): r for r in rows if r.modelled == "1"}
        touched = 0
        for r in table:
            if r.str(0) != chain_name:
                continue
            if r.str(1) in want and r.str(3) in ("?", ".", ""):
                r[3] = r.str(2)
                r[4] = r.str(2)
                touched += 1
        print(f"_pdbx_poly_seq_scheme: marked {touched} residue(s) observed")
    else:
        print("warning: source file has no _pdbx_poly_seq_scheme to update; "
              "find_gaps.py will refuse to read the repaired file",
              file=sys.stderr)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    src_doc.write_file(str(out))

    # Read it back: a file that cannot be re-read is not a deliverable.
    check = gemmi.cif.read(str(out))
    cblock = check.sole_block()
    cst = gemmi.make_structure_from_block(cblock)
    cst.setup_entities()
    got = sum(1 for c in cst[0] if c.name == chain_name
              for r in c if is_amino_acid(r))
    if got != len(numbering):
        die(f"{out} re-read with {got} amino-acid residues in chain "
            f"{chain_name}, expected {len(numbering)}.")
    if n_ligands(cst[0]) != ligands_before:
        die(f"{out} re-read with {n_ligands(cst[0])} non-protein residue(s) "
            f"in chain {chain_name}; the source had {ligands_before}. A "
            "ligand was lost or duplicated in the rewrite.")
    for cat, why in (("_struct_ref_seq_dif.", "WT-reversion cross-check"),
                     ("_pdbx_struct_assembly.", "assembly expansion")):
        now = len(cblock.find_mmcif_category(cat))
        if now == 0:
            print(f"note: {out.name} carries no {cat} - the source file had "
                  f"none either, so {why} has nothing to use.")

    # The sidecar is written only after the mmCIF has been re-read, and via a
    # temporary name, so a half-written record never sits beside a good file.
    side = Path(str(out) + ".flexible.tsv")
    side_rows = [{
        "structure_id": prov["structure_id"],
        "chain": chain_name,
        "auth_start": sp_["auth_lo"],
        "auth_end": sp_["auth_hi"],
        "full_pose_start": sp_["full_lo"],
        "full_pose_end": sp_["full_hi"],
        "n_residues": sp_["n_residues"],
        "n_modelled": sp_["n_modelled"],
        "gap_ids": ",".join(sp_["gap_ids"]),
        "verdicts": ",".join(verdict_of.get(g, "no spread report")
                             for g in sp_["gap_ids"]),
        "forced": "yes" if forced else "no",
        "reason": args.force_reason.strip(),
        "model": Path(args.model).name,
    } for sp_ in spans]
    tmp = side.with_name(side.name + ".tmp")
    pd.DataFrame(side_rows, columns=[
        "structure_id", "chain", "auth_start", "auth_end", "full_pose_start",
        "full_pose_end", "n_residues", "n_modelled", "gap_ids", "verdicts",
        "forced", "reason", "model"]).to_csv(tmp, sep="\t", index=False)
    tmp.replace(side)
    flexible_auth = ",".join(f"{r['auth_start']}-{r['auth_end']}"
                             for r in side_rows)

    print(f"\npromoted {Path(args.model).name} -> {out}")
    print(f"rebuilt spans  -> {side}")
    for r in side_rows:
        print(f"  auth {r['auth_start']}-{r['auth_end']}  "
              f"({r['n_residues']} residues, {r['n_modelled']} built)  "
              f"{r['verdicts']}")
    print("\nstructures.tsv line (check revert and assembly against the row you "
          "are replacing). The last column, flexible_auth, declares the rebuilt "
          "spans flexible in AICG2+; leave it empty to keep them structured:")
    print(f"\n{prov['structure_id']}\t{prov.get('pdb_id','')}\t{chain_name}\t"
          f"{out}\tauto\t\t{flexible_auth}")
    print("\nThe WT reversion has NOT been applied: run prepare_structures.py "
          "on this file as usual. That order is deliberate - reverting before "
          "the repair would leave any substitution the rebuild introduced "
          "undetected.")


if __name__ == "__main__":
    main()
