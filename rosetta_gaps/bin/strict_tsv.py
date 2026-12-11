"""Read a hand-edited samplesheet without letting one stray tab shift its columns.

pandas.read_csv has a rule that turns a typo into a plausible wrong answer:
when a data row has ONE MORE field than the header, it silently uses the first
column as the row index and moves every value one column to the right. A
trailing tab, or a doubled tab between two values, is enough. In
structures.tsv that made `structure_id` read as the PDB ID and `cif_path` as
the `revert` value - caught only because "auto" is not a file. A shift that
lands on plausible values is not caught at all: `flexible_auth` moved into
`assembly`, for instance.

read_tsv checks every data line against the header before pandas sees the
file and refuses a line with MORE fields. A line with FEWER is allowed: pandas
pads it with empty trailing values and nothing moves, which is what an
omitted trailing column (an old sheet without `flexible_auth`) should mean.

`#` starts a comment anywhere on a line, as with pandas' comment="#", so a
disabled row such as `#cgas_dna_monomer ...` is skipped rather than read as a
structure named "#cgas_dna_monomer".

An identical copy lives at rosetta_gaps/bin/strict_tsv.py, which the
rosetta_gaps steps import; rosetta_gaps is kept separate from the pipeline, and
tests/run_tests.sh fails if the two copies differ.
"""
from __future__ import annotations

import sys

import pandas as pd


def read_tsv(path: str, what: str = "samplesheet",
             comment: bool = True) -> pd.DataFrame:
    """The sheet at `path` as strings, with blanks as "".

    comment=True treats '#' as starting a comment anywhere on a line, for
    hand-edited sheets. Pass False for a generated file whose values may
    legitimately contain '#'.
    """
    header = None
    with open(path, newline="") as fh:
        for n, raw in enumerate(fh, start=1):
            line = raw.rstrip("\r\n")
            if comment:
                line = line.split("#", 1)[0]
            if not line.strip():
                continue
            fields = len(line.split("\t"))
            if header is None:
                header = (n, fields)
                continue
            if fields > header[1]:
                awk = f"awk -F'\\t' '!/^#/ {{print NR\": \"NF}}' {path}"
                sys.exit(
                    f"{path}: line {n} has {fields} tab-separated fields but "
                    f"the header (line {header[0]}) has {header[1]}. pandas "
                    "would use the first column as a row index and shift "
                    f"every value one column right, so this {what} is refused "
                    "rather than misread. Usually a trailing tab or a doubled "
                    f"tab; every data line should report {header[1]}:\n"
                    f"    {awk}")
    if header is None:
        sys.exit(f"{path}: no header line - every line is blank or a comment")
    return pd.read_csv(path, sep="\t", dtype=str,
                       comment="#" if comment else None,
                       index_col=False).fillna("")
