#!/usr/bin/env python3
"""Mononucleotide-shuffled copies of one oligo, for the matched null panel.

The decision (BUILD_NULL_PANEL header, 2026-11-25) is a MONONUCLEOTIDE
shuffle: base composition is kept exactly and the arrangement is randomised,
so the null asks whether arrangement matters given composition. It also changes
dinucleotide step statistics, which 3SPN.2C reads as DNA shape and stiffness -
a limitation to state in the methods, recorded there.

What this guarantees, and refuses rather than approximates:
  - every shuffle has exactly the original's base counts (asserted);
  - no shuffle equals the original sequence;
  - no two shuffles are equal, so S shuffles are S distinct arrangements;
  - each shuffle is reproducible on its own: shuffle k of oligo X is drawn from
    a generator seeded by (seed, X, k), independent of S and of the other
    oligos, so raising --shuffles later keeps shuffles 1..S unchanged and a
    -resume reuses their simulations.
A low-complexity oligo with fewer than S+1 distinct arrangements (a homopolymer
has one) cannot meet these and is refused, naming how many exist.

Output: <out-dir>/<sequence_id>__sh<k>.fa, one record on one line (build_dna.jl
concatenates every record in a file and rejects blank lines and lowercase), and
a TSV: sequence_id, shuffle, sim_id, fasta, length, identity_to_original.
identity_to_original is the fraction of positions that kept their base, ~0.25
to ~0.4 for a typical oligo; it is reported, not filtered on.
"""
from __future__ import annotations

import argparse
import hashlib
import math
import random
import sys
from collections import Counter
from pathlib import Path

SEP = "__sh"
MAX_DRAWS = 1000          # per shuffle, before declaring the space exhausted


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def read_one_record(path: Path) -> tuple[str, str]:
    lines = path.read_text().splitlines()
    heads = [l for l in lines if l.startswith(">")]
    if len(heads) != 1 or not lines or not lines[0].startswith(">"):
        die(f"{path}: expected exactly one FASTA record, found {len(heads)}")
    seq = "".join(l.strip() for l in lines[1:]).upper()
    if not seq or set(seq) - set("ACGT"):
        die(f"{path}: sequence must be non-empty A/C/G/T only")
    return heads[0][1:].split()[0], seq


def n_arrangements(seq: str) -> int:
    """Number of distinct sequences with this base composition."""
    n = math.factorial(len(seq))
    for c in Counter(seq).values():
        n //= math.factorial(c)
    return n


def rng_for(seed: int, sequence_id: str, k: int, attempt: int) -> random.Random:
    key = f"{seed}|{sequence_id}|shuffle|{k}|{attempt}".encode()
    return random.Random(int(hashlib.sha256(key).hexdigest()[:16], 16))


def shuffles(seq: str, sequence_id: str, n: int, seed: int) -> list[str]:
    distinct = n_arrangements(seq)
    if distinct - 1 < n:
        die(f"{sequence_id}: its base composition allows only {distinct} "
            f"distinct arrangement(s), so {n} shuffles distinct from it and "
            "from each other cannot exist. A mononucleotide null is not "
            "meaningful for this oligo.")
    out: list[str] = []
    seen = {seq}
    for k in range(1, n + 1):
        for attempt in range(MAX_DRAWS):
            bases = list(seq)
            rng_for(seed, sequence_id, k, attempt).shuffle(bases)
            cand = "".join(bases)
            if cand not in seen:
                break
        else:
            die(f"{sequence_id}: shuffle {k} found no new arrangement in "
                f"{MAX_DRAWS} draws; the composition is too constrained for "
                f"{n} distinct shuffles.")
        if Counter(cand) != Counter(seq):
            die(f"{sequence_id}: shuffle {k} changed the base composition")
        seen.add(cand)
        out.append(cand)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True, help="one-record FASTA")
    ap.add_argument("--sequence-id", required=True)
    ap.add_argument("--shuffles", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--out-sheet", required=True)
    args = ap.parse_args()

    if args.shuffles < 1:
        die(f"--shuffles must be >= 1, got {args.shuffles}")
    if SEP in args.sequence_id:
        die(f"sequence_id {args.sequence_id!r} contains {SEP!r}, which names "
            "shuffles; it would be indistinguishable from one")
    header_id, seq = read_one_record(Path(args.fasta))
    if header_id != args.sequence_id:
        die(f"{args.fasta} is headed {header_id!r}, expected "
            f"{args.sequence_id!r}: refusing to shuffle the wrong oligo")

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for k, s in enumerate(shuffles(seq, args.sequence_id, args.shuffles,
                                   args.seed), start=1):
        sim_id = f"{args.sequence_id}{SEP}{k}"
        path = out / f"{sim_id}.fa"
        tmp = path.with_name(path.name + ".tmp")
        tmp.write_text(f">{sim_id}\n{s}\n")
        tmp.replace(path)
        ident = sum(a == b for a, b in zip(seq, s)) / len(seq)
        rows.append((args.sequence_id, k, sim_id, str(path.resolve()),
                     len(s), f"{ident:.4f}"))

    tmp = Path(args.out_sheet + ".tmp")
    with tmp.open("w") as fh:
        fh.write("sequence_id\tshuffle\tsim_id\tfasta\tlength\t"
                 "identity_to_original\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    tmp.replace(args.out_sheet)
    ids = [float(r[5]) for r in rows]
    print(f"[shuffle_panel] {args.sequence_id}: {len(rows)} distinct "
          f"mononucleotide shuffles of {len(seq)} bp, composition "
          f"{dict(sorted(Counter(seq).items()))}, identity to original "
          f"{min(ids):.2f}-{max(ids):.2f}")


if __name__ == "__main__":
    main()
