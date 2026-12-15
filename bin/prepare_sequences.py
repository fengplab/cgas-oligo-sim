#!/usr/bin/env python3
"""Validate oligo FASTA + lineage metadata into a canonical samplesheet.

Why lineage metadata is load-bearing
------------------------------------
ChIP BAMs are aligned to the genome, but a mutant oligo differs from the genome
by construction, so it CANNOT be located by alignment. Genomic coordinates are
therefore declared once on each lineage's wild-type parent and inherited by its
mutants. A lineage with no WT member has no coordinates and is excluded from any
genome-anchored step, loudly.

Coordinates
-----------
Metadata `start`/`end` are **0-based half-open (BED)**, matching the BAM/BED
convention, and are checked against the sequence length. Positions emitted for
the oligo itself elsewhere in this pipeline are 1-based sequence indices; the
two are never mixed without an explicit conversion.

One FASTA per oligo (--out-oligos, --out-fasta-dir)
---------------------------------------------------
The pipeline's --oligos sheet names one FASTA FILE per oligo, because
genesis_cg_tool's build_dna.jl (read_DNA_sequence) skips header lines and
CONCATENATES every sequence line in the file it is given: a multi-record FASTA
would silently become one long duplex made of every oligo end to end. The same
reader crashes on a blank line and rejects anything but uppercase ACGT. This
script writes each validated sequence as a one-record, single-line, uppercase
file and the sheet that names them, with absolute paths.

Oligo length is free to vary between sequences. Within one lineage, members are
expected to share a length (a substitution panel); an indel that changes length
is allowed but flagged, because it silently breaks positional comparison across
the lineage.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO

META_REQUIRED = ["sequence_id", "lineage_id", "role"]
META_OPTIONAL = ["chrom", "start", "end", "strand", "mutation", "notes"]
VALID_ROLES = {"wt", "mutant", "control", "shuffle"}
IUPAC_DNA = set("ACGT")


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


from stale_outputs import handle_orphans  # noqa: E402  (bin/, beside this)

SAFE_ID = re.compile(r"^[A-Za-z0-9._-]+$")


def write_oligo_fastas(df: pd.DataFrame, fasta_dir: Path, sheet: Path,
                       clean: bool) -> None:
    """One file per oligo, written whole, then the sheet that names them."""
    bad = [s for s in df["sequence_id"] if not SAFE_ID.match(str(s))]
    if bad:
        die(f"sequence_id(s) unsafe as file names: {bad[:5]}. Use letters, "
            "digits and . _ - only.")
    fasta_dir.mkdir(parents=True, exist_ok=True)
    handle_orphans(
        fasta_dir, ["*.fa"], {f"{r}.fa" for r in df["sequence_id"].astype(str)},
        "oligo FASTA(s)", clean,
        "An oligo the panel no longer names would still be simulated if "
        "anything globbed this directory instead of reading the sheet.")
    rows = []
    for _, r in df.iterrows():
        sid, seq = r["sequence_id"], r["sequence"]
        # Validated as uppercase ACGT above; asserted again at the point of
        # writing, because build_dna.jl's check is the next one to see it.
        if not re.fullmatch(r"[ACGT]+", seq):
            die(f"{sid}: refusing to write a non-ACGT sequence")
        path = fasta_dir / f"{sid}.fa"
        tmp = path.with_name(path.name + ".tmp")
        tmp.write_text(f">{sid}\n{seq}\n")
        tmp.replace(path)
        rows.append({"sequence_id": sid, "lineage_id": r["lineage_id"],
                     "fasta": str(path.resolve())})
    out = pd.DataFrame(rows, columns=["sequence_id", "lineage_id", "fasta"])
    tmp = sheet.with_name(sheet.name + ".tmp")
    out.to_csv(tmp, sep="\t", index=False)
    tmp.replace(sheet)
    print(f"[prepare_sequences] wrote {len(out)} one-record FASTA(s) to "
          f"{fasta_dir} and {sheet} (pass as --oligos)")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--metadata", required=True,
                    help="TSV: sequence_id, lineage_id, role [, chrom, start, end, "
                         "strand, mutation, notes]")
    ap.add_argument("--min-length", type=int, default=60,
                    help="human cGAS responds preferentially to DNA >45 bp; a "
                         "shorter oligo sits where it is built not to respond")
    ap.add_argument("--max-length", type=int, default=1000)
    ap.add_argument("--require-coords", action="store_true",
                    help="fail if any lineage lacks genomic coordinates on its WT "
                         "member. Use when a genome-anchored step is downstream.")
    ap.add_argument("--out-samplesheet", required=True)
    ap.add_argument("--out-lineages", required=True)
    ap.add_argument("--out-summary", required=True)
    ap.add_argument("--out-oligos",
                    help="TSV for the pipeline's --oligos: sequence_id, "
                         "lineage_id, fasta (absolute path, one record per "
                         "file). Needs --out-fasta-dir.")
    ap.add_argument("--clean", action="store_true",
                    help="remove oligo FASTAs from a previous run that this "
                         "panel does not name. Without this they are left in "
                         "place and the run is refused")
    ap.add_argument("--out-fasta-dir",
                    help="directory for the one-record FASTA files named in "
                         "--out-oligos")
    args = ap.parse_args()
    if bool(args.out_oligos) != bool(args.out_fasta_dir):
        die("--out-oligos and --out-fasta-dir go together: the sheet names "
            "files in that directory")

    records = {r.id: str(r.seq).upper() for r in SeqIO.parse(args.fasta, "fasta")}
    if not records:
        die(f"{args.fasta} contains no sequences")

    meta = pd.read_csv(args.metadata, sep="\t", dtype=str)
    missing_cols = [c for c in META_REQUIRED if c not in meta.columns]
    if missing_cols:
        die(f"{args.metadata} is missing required column(s): {', '.join(missing_cols)}")
    for c in META_OPTIONAL:
        if c not in meta.columns:
            meta[c] = pd.NA

    if meta["sequence_id"].duplicated().any():
        dup = sorted(meta.loc[meta["sequence_id"].duplicated(), "sequence_id"])
        die(f"duplicate sequence_id in metadata: {', '.join(dup[:10])}")

    # Identity join: FASTA headers against the metadata, both directions.
    fa_ids, md_ids = set(records), set(meta["sequence_id"])
    only_fa, only_md = sorted(fa_ids - md_ids), sorted(md_ids - fa_ids)
    if only_fa:
        die(f"{len(only_fa)} sequence(s) in the FASTA have no metadata row: "
            + ", ".join(only_fa[:10]) + (" ..." if len(only_fa) > 10 else ""))
    if only_md:
        die(f"{len(only_md)} metadata row(s) name a sequence absent from the FASTA: "
            + ", ".join(only_md[:10]) + (" ..." if len(only_md) > 10 else ""))

    bad_roles = sorted(set(meta["role"]) - VALID_ROLES)
    if bad_roles:
        die(f"unknown role(s) {bad_roles}; valid roles are {sorted(VALID_ROLES)}")

    rows, warnings = [], []
    for _, m in meta.iterrows():
        sid = m["sequence_id"]
        seq = records[sid]
        bad = sorted(set(seq) - IUPAC_DNA)
        if bad:
            die(f"{sid} contains non-ACGT character(s) {bad}. Degenerate or masked "
                "bases cannot be built into a CG structure; resolve them upstream.")
        n = len(seq)
        if n < args.min_length:
            die(f"{sid} is {n} bp, below --min-length {args.min_length}. Human cGAS "
                "responds preferentially to DNA >45 bp, so a null here is uninformative.")
        if n > args.max_length:
            die(f"{sid} is {n} bp, above --max-length {args.max_length}")
        rows.append({
            "sequence_id": sid, "lineage_id": m["lineage_id"], "role": m["role"],
            "length": n, "sequence": seq,
            "chrom": m["chrom"], "start": m["start"], "end": m["end"],
            "strand": m["strand"] if pd.notna(m["strand"]) else ".",
            "mutation": m["mutation"], "notes": m["notes"],
        })

    df = pd.DataFrame(rows)

    # Coordinate sanity on whoever declares them.
    for _, r in df[df["chrom"].notna()].iterrows():
        if pd.isna(r["start"]) or pd.isna(r["end"]):
            die(f"{r['sequence_id']} declares chrom but not both start and end")
        s, e = int(r["start"]), int(r["end"])
        if s < 0 or e <= s:
            die(f"{r['sequence_id']} has invalid 0-based half-open interval "
                f"[{s},{e})")
        if (e - s) != r["length"]:
            die(f"{r['sequence_id']}: interval [{s},{e}) spans {e - s} bp but the "
                f"sequence is {r['length']} bp. BED is 0-based half-open; an "
                "off-by-one here silently shifts every downstream coordinate.")

    # Lineage roll-up. Coordinates are inherited from the WT parent.
    lin_rows = []
    for lid, g in df.groupby("lineage_id", sort=True):
        wt = g[g["role"] == "wt"]
        if len(wt) > 1:
            die(f"lineage {lid} has {len(wt)} members with role 'wt'; exactly one "
                "parent defines the lineage's coordinates")
        has_wt = len(wt) == 1

        declared = g[g["chrom"].notna() & (g["chrom"].astype(str) != "")]
        loci = {(r["chrom"], int(r["start"]), int(r["end"]))
                for _, r in declared.iterrows()}
        if len(loci) > 1:
            die(f"lineage {lid} has members declaring different loci {sorted(loci)}. "
                "Members of one lineage occupy the same reference interval; a "
                "substitution mutant does not move. Fix the input rather than "
                "letting one of them win.")
        coords = {}
        if has_wt and pd.notna(wt.iloc[0]["chrom"]):
            coords = {"chrom": wt.iloc[0]["chrom"],
                      "start": int(wt.iloc[0]["start"]),
                      "end": int(wt.iloc[0]["end"]),
                      "strand": wt.iloc[0]["strand"]}
        lengths = sorted(set(g["length"]))
        if len(lengths) > 1:
            warnings.append(
                f"lineage {lid} has members of differing length {lengths}: an indel "
                "breaks positional comparison across the lineage, so occupancy "
                "positions are not aligned between its members")
        if not has_wt:
            warnings.append(f"lineage {lid} has no 'wt' member, so it inherits no "
                            "genomic coordinates and is excluded from genome-anchored steps")
        elif not coords:
            warnings.append(f"lineage {lid} has a 'wt' member but it declares no "
                            "chrom/start/end, so the lineage is excluded from "
                            "genome-anchored steps (ChIP coverage, liftover)")
        lin_rows.append({
            "lineage_id": lid, "n_members": len(g), "has_wt": has_wt,
            "roles": ",".join(sorted(set(g["role"]))),
            "lengths": ",".join(map(str, lengths)),
            "genome_anchored": bool(coords),
            **{k: coords.get(k) for k in ("chrom", "start", "end", "strand")},
        })
    lineages = pd.DataFrame(lin_rows)
    for c in ("start", "end"):
        lineages[c] = lineages[c].astype("Int64")

    # Propagate inherited coordinates onto every member.
    inherit = lineages.set_index("lineage_id")[["chrom", "start", "end", "strand"]]
    inherit = inherit.astype({"start": "Int64", "end": "Int64"})
    df = df.drop(columns=["chrom", "start", "end", "strand"]).join(
        inherit.rename(columns=lambda c: f"lineage_{c}"), on="lineage_id")

    if args.require_coords:
        un = sorted(lineages.loc[~lineages["genome_anchored"], "lineage_id"])
        if un:
            die("--require-coords is set but these lineage(s) have no WT genomic "
                "coordinates: " + ", ".join(un))

    if args.out_oligos:
        write_oligo_fastas(df, Path(args.out_fasta_dir), Path(args.out_oligos),
                           args.clean)

    df.to_csv(args.out_samplesheet, sep="\t", index=False)
    lineages.to_csv(args.out_lineages, sep="\t", index=False)
    summary = {
        "n_sequences": len(df),
        "n_lineages": len(lineages),
        "n_genome_anchored_lineages": int(lineages["genome_anchored"].sum()),
        "length_min": int(df["length"].min()),
        "length_max": int(df["length"].max()),
        "roles": df["role"].value_counts().to_dict(),
        "warnings": warnings,
        "coordinate_convention": "metadata start/end are 0-based half-open (BED)",
    }
    with open(args.out_summary, "w") as fh:
        json.dump(summary, fh, indent=2)

    print(f"[prepare_sequences] in={len(records)} out={len(df)} "
          f"lineages={len(lineages)} genome_anchored={summary['n_genome_anchored_lineages']} "
          f"lengths={summary['length_min']}-{summary['length_max']}bp")
    for w in warnings:
        print(f"[prepare_sequences] WARNING: {w}")


if __name__ == "__main__":
    main()
