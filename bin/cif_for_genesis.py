#!/usr/bin/env python3
"""Rewrite a structure into the form genesis_cg_tool's own mmCIF reader accepts.

aa_2_cg.jl --mmCIF does not use a general mmCIF library. It parses with
src/lib/parser_cif.jl, a reader with several assumptions a deposited RCSB file
breaks. Three have been hit on this project, each as a crash rather than a
diagnostic:

  1. No blank lines. The reader indexes the first word of every line, so an
     empty one raises "attempt to access 0-element Vector{Any} at index [1]".
  2. An integer label_seq_id on every ATOM row; '.' is an ArgumentError.
  3. Every loop_ data row must have EXACTLY as many whitespace tokens as its
     loop declared keys. The reader does

         for (i, w) in enumerate(words)
             push!(data_attributes[TABULAR_KEYS[i]], w)

     with no bound on i, so a row with more tokens than keys raises
     "attempt to access N-element Vector{Any} at index [N+1]". Deposited files
     are full of such rows: any value holding whitespace that the reader's
     splitter does not treat as quoted splits into extra tokens. 6CT9 fails
     this way at parser_cif.jl:144 with a 7-key loop.

prepare_structures.py already handles (1) and (2) for pipeline structures, and
this reuses that code rather than restating it. The gain is that reading a file
as a gemmi STRUCTURE and writing it back emits only the categories gemmi derives
from the model, so the deposition metadata where (3) lives is dropped entirely.

Then it CHECKS the result against the reader's own rules before handing it over,
because the failure mode is a stack trace from inside Julia rather than anything
that points at the input.

Chains are kept as they are, DNA included: the point of this is usually to
coarse-grain a complex, and a reader that drops the DNA would defeat it.
"""
from __future__ import annotations

import argparse
import importlib.util
import os
import sys
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
LABEL_SEQ = "_atom_site.label_seq_id"


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def _prepare_structures():
    """Import prepare_structures for write_for_genesis, by path.

    Safe because that module guards main() behind __name__ == '__main__'.
    """
    path = os.path.join(HERE, "prepare_structures.py")
    if not os.path.exists(path):
        die(f"{path} not found; this reuses its writer rather than copying it")
    spec = importlib.util.spec_from_file_location("prepare_structures", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if not hasattr(mod, "write_for_genesis"):
        die("prepare_structures has no write_for_genesis(); the shared writer moved")
    return mod


def split_like_reader(line: str):
    """Tokenise a line the way parser_cif.jl does.

    ATOM and HETATM lines go through a plain whitespace split; everything else
    through its quote-aware splitter. Reproduced so a file can be checked
    without running Julia.
    """
    if line.startswith("ATOM") or line.startswith("HETATM"):
        return line.split()
    out, buf, quote = [], "", None
    for ch in line:
        if quote:
            if ch == quote:
                quote = None
            else:
                buf += ch
        elif ch in ("'", '"'):
            quote = ch
        elif ch.isspace():
            if buf:
                out.append(buf)
                buf = ""
        else:
            buf += ch
    if buf:
        out.append(buf)
    return out


def check_reader_compatible(path: Path):
    """[problems] a parser_cif.jl read would hit, in file order."""
    problems = []
    # TABULAR_FLAG in the reader gates only KEY COLLECTION. TABULAR_KEYS
    # persists, and every later data row in the loop is pushed against it, so
    # the width check has to apply to all of them - not just the first. An
    # earlier version reset the key list on the first data row and so passed a
    # file the reader crashes on.
    keys, collecting, in_text = [], False, False
    with open(path) as fh:
        for n, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n")
            # Semicolon text blocks are multi-line values; the reader handles
            # them separately and they are not tokenised as rows.
            if line.startswith(";"):
                in_text = not in_text
                continue
            if in_text:
                continue
            if not line.strip():
                problems.append(f"line {n}: blank line (reader indexes word 1)")
                continue
            if line.lstrip().startswith("#"):
                continue
            if line.strip() == "loop_":
                collecting, keys = True, []
                continue
            words = split_like_reader(line)
            if not words:
                continue
            if line.startswith("ATOM") or line.startswith("HETATM"):
                # parser_cif.jl splits ATOM lines with a plain split(), so a
                # value mmCIF REQUIRES to be quoted keeps its quotes. An atom
                # name holding an apostrophe - every DNA sugar atom, C1' O3'
                # O5' - is written "C1'", and compute_center_of_mass then looks
                # up the element mass by the name's FIRST CHARACTER, giving
                # KeyError: key '"' not found (biomath.jl:276). No mmCIF can
                # carry nucleic acid through this reader; PDB names are
                # unquoted, so use --out-pdb.
                q = [w for w in words if w.startswith('"') or w.startswith("'")]
                if q:
                    problems.append(
                        f"line {n}: atom name {q[0]} is quoted, as mmCIF "
                        "requires; the reader keeps the quotes and looks up "
                        "the element mass by the first character. Write PDB "
                        "instead (--out-pdb).")
            if words[0].startswith("_"):
                if len(words) == 1 and collecting:
                    keys.append(words[0])
                else:
                    keys = []          # a key-value line ends the loop context
                continue
            # a data row. label_seq_id first: mmCIF_to_AAMolecule does
            # parse(Int, label_seq_id) per atom, so a '.' is an ArgumentError
            # ("invalid base 10 digit '.'"). gemmi writes '.' for every
            # non-polymer residue, so a ligand or a water left in the model
            # crashes the reader AFTER the file has parsed as CIF. An earlier
            # version of this script reported label_seq_id as checked without
            # checking it, and 6CT9 got through on its Zn and waters.
            if LABEL_SEQ in keys:
                j = keys.index(LABEL_SEQ)
                if j < len(words):
                    try:
                        int(words[j])
                    except ValueError:
                        problems.append(
                            f"line {n}: label_seq_id is {words[j]!r}, which "
                            "parse(Int, ...) rejects; a non-polymer residue "
                            "(ligand, ion or water) is still in the model")
            # then the loop width, however many rows in
            if keys and len(words) > len(keys):
                problems.append(
                    f"line {n}: {len(words)} token(s) for a loop with "
                    f"{len(keys)} key(s) ({keys[0]}) - the reader would index "
                    f"TABULAR_KEYS[{len(keys) + 1}]")
            collecting = False
    return problems


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-structure", required=True, help="mmCIF or PDB to rewrite")
    ap.add_argument("--out-cif", help="mmCIF to write. Refused when the model "
                                      "holds nucleic acid: see --out-pdb")
    ap.add_argument("--out-pdb", help="PDB to write. REQUIRED for a complex "
                                      "containing nucleic acid, whose atom "
                                      "names mmCIF must quote and this reader "
                                      "cannot unquote")
    ap.add_argument("--check-only", action="store_true",
                    help="check --in-structure against the reader's rules and "
                         "stop, without writing anything")
    a = ap.parse_args()

    src = Path(a.in_structure)
    if not src.exists():
        die(f"{src}: no such file")
    if not a.check_only and not (a.out_cif or a.out_pdb):
        die("one of --out-cif or --out-pdb is required unless --check-only")
    if a.out_cif and a.out_pdb:
        die("give one of --out-cif or --out-pdb, not both")

    if a.check_only:
        problems = check_reader_compatible(src)
        print(f"[cif_for_genesis] checking {src} against parser_cif.jl's rules")
        if not problems:
            print("  no problems found")
            return
        for p in problems[:20]:
            print(f"  {p}")
        if len(problems) > 20:
            print(f"  ... and {len(problems) - 20} more")
        sys.exit(1)

    import gemmi

    st = gemmi.read_structure(str(src))
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()

    # Ligands, ions and waters have no label_seq_id, so gemmi writes '.' and
    # the reader's parse(Int, ...) raises on the first such atom. They are also
    # not beads in any force field the pipeline uses, so dropping them costs
    # nothing. 6CT9's Zn is one of these.
    #
    # UNLIKE prepare_structures.py, which drops nucleic acid too (its CG system
    # must not contain the crystal DNA as well as the test oligo), NUCLEIC ACID
    # IS KEPT here: the point of this path is to coarse-grain the complex.
    # remove_ligands_and_waters() removes non-polymer residues only, so both
    # polymers survive.
    st.remove_ligands_and_waters()
    # prepare_structures.py:477 records what this guards against, found on a
    # real 6CT9: gemmi presents one mmCIF auth chain as SEVERAL Chain objects
    # sharing a name (polymer part, het part, water). After the line above the
    # het and water parts are empty but still present, so the model holds two
    # chains both called "A" - one with 348 residues and one with 0. Dropping
    # the empty ones and merging what remains makes names unique again.
    st.remove_empty_chains()
    st.merge_chain_parts()
    st.setup_entities()

    model = st[0]
    kinds = {}
    for chain in model:
        n_aa = sum(1 for r in chain
                   if gemmi.find_tabulated_residue(r.name)
                   and gemmi.find_tabulated_residue(r.name).is_amino_acid())
        n_na = sum(1 for r in chain
                   if gemmi.find_tabulated_residue(r.name)
                   and gemmi.find_tabulated_residue(r.name).is_nucleic_acid())
        kinds[chain.name] = (n_aa, n_na)
    print(f"[cif_for_genesis] {src}: " + ", ".join(
        f"{c} ({aa} aa, {na} nt)" for c, (aa, na) in sorted(kinds.items())))
    if not any(na for _, na in kinds.values()):
        print("  NOTE: no nucleic residues. If you meant to coarse-grain a "
              "complex, check the input.", file=sys.stderr)

    # Atom names needing quotes make an mmCIF unreadable to this tool, full
    # stop. Catch it before writing rather than after aa_2_cg.jl gets 85% into
    # the DNA stage and dies on a Char lookup.
    quoted = sorted({at.name for ch in model for r in ch for at in r
                     if "'" in at.name or '"' in at.name})
    if a.out_cif and quoted:
        die(f"{len(quoted)} atom name(s) contain an apostrophe "
            f"({', '.join(quoted[:4])}...). mmCIF must quote these and "
            "parser_cif.jl splits ATOM lines with a plain split(), so the name "
            "keeps its quotes and the element-mass lookup fails with "
            "KeyError: key '\"' not found. Write --out-pdb instead.")

    ps = _prepare_structures()

    if a.out_pdb:
        # PDB has fixed columns, so the counts have to fit. 99999 atoms and a
        # one-character chain id are the limits that bite first.
        n_at = sum(1 for ch in model for r in ch for _ in r)
        if n_at > 99999:
            die(f"{n_at} atoms exceeds the PDB serial-number column")
        wide = [ch.name for ch in model if len(ch.name) > 1]
        if wide:
            die(f"chain name(s) {wide} do not fit PDB's one-character column")
        st.write_pdb(a.out_pdb)
        print(f"[cif_for_genesis] wrote {a.out_pdb} ({n_at} atoms, "
              f"{len(model)} chains). Pass it to aa_2_cg.jl WITHOUT --mmCIF.")
        return

    ps.write_for_genesis(st, Path(a.out_cif), src.stem)

    problems = check_reader_compatible(Path(a.out_cif))
    if problems:
        for p in problems[:10]:
            sys.stderr.write(f"  {p}\n")
        die(f"{a.out_cif} still breaks parser_cif.jl's rules after rewriting; "
            "it has NOT been left in a state aa_2_cg.jl can read")
    print(f"[cif_for_genesis] wrote {a.out_cif}; no blank line, no "
          "non-integer label_seq_id, no over-wide loop row")


if __name__ == "__main__":
    main()
