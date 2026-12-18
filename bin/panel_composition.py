#!/usr/bin/env python3
"""Composition spread across the oligo panel: can oligos share a null panel?

The null panel is ~98% of a campaign's cost because every oligo gets its own
shuffles. Sharing one panel between oligos of similar composition is the single
largest available saving, but it is only legitimate if a shuffle of oligo A is
genuinely a valid null for oligo B. This script measures whether it is.

WHAT DECIDES IT. shuffle_panel.py does a MONONUCLEOTIDE shuffle: it keeps each
oligo's base counts exactly and randomises the arrangement, so the null asks
whether arrangement matters given composition. Two oligos are therefore
exchangeable under this null exactly when their A/C/G/T counts match. Anything
the shuffle already randomises - dinucleotide steps above all - cannot affect
exchangeability, because the null spans that variation by construction.

So this script reports two things and is explicit about which one decides:

  1. MONONUCLEOTIDE composition (decisive). Per-oligo A/C/G/T counts and GC
     fraction; which oligos share an identical count vector, and so could share
     a panel with no approximation at all; and, for a proposed number of bins,
     the worst composition mismatch inside a bin, in bases out of the oligo
     length - the honest unit, since a shared panel means the null carries that
     many bases of the wrong type.

     Bins are formed on the full A/C/G/T vector, not on GC. GC only equalises
     (C+G) against (A+T); two oligos can share a GC fraction exactly and still
     differ by many bases through A-vs-T or C-vs-G skew, which the shuffle also
     preserves and which therefore also counts. An earlier version of this
     script binned by GC and understated nothing - it simply failed to reduce
     the mismatch, because GC is not the quantity being minimised.

  2. DINUCLEOTIDE composition (context, not a criterion). Reported because it
     is what 3SPN.2C reads as shape and stiffness, and because it is the
     natural thing to worry about. It is reported against a NOISE FLOOR,
     because a 60-mer has only 59 dinucleotide steps spread over 16 categories,
     so two samples from one underlying distribution are already far apart by
     chance. The floor is the total-variation distance between two independent
     59-step samples drawn from the panel's pooled dinucleotide distribution.
     If the between-oligo distances sit inside that floor, the oligos are
     INDISTINGUISHABLE in dinucleotide composition at this length and the
     metric cannot support an argument either way.

     Distances are also reported for the pairs that would actually share a
     panel under each binning, which is the decision-relevant subset:
     comparing all pairs mixes in composition differences binning removes.

This script decides nothing. It reports the mismatch a shared panel would
introduce; whether that mismatch is acceptable is a scientific judgement.

Standard library only. Reads one record per FASTA, as prepare_sequences.py and
shuffle_panel.py write them.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import random
import sys
from collections import Counter
from pathlib import Path

BASES = ("A", "C", "G", "T")
DINUCS = tuple(a + b for a in BASES for b in BASES)


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def read_one_record(path: Path) -> tuple[str, str]:
    """(header, sequence) from a single-record FASTA, uppercase, no gaps.

    Refuses anything build_dna.jl would also refuse, so a panel that passes here
    is a panel the simulation can run.
    """
    header, parts = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                die(f"{path}: blank line; build_dna.jl rejects these")
            if line.startswith(">"):
                if header is not None:
                    die(f"{path}: more than one record")
                header = line[1:].strip()
            else:
                if line != line.upper():
                    die(f"{path}: lowercase bases; build_dna.jl rejects these")
                parts.append(line.strip())
    if header is None or not parts:
        die(f"{path}: no FASTA record")
    seq = "".join(parts)
    bad = set(seq) - set(BASES)
    if bad:
        die(f"{path}: non-ACGT characters {sorted(bad)}")
    return header, seq


def mono(seq: str) -> tuple[int, ...]:
    c = Counter(seq)
    return tuple(c[b] for b in BASES)


def dinuc_freq(seq: str) -> dict[str, float]:
    c = Counter(seq[i:i + 2] for i in range(len(seq) - 1))
    n = max(sum(c.values()), 1)
    return {d: c[d] / n for d in DINUCS}


def tv(p: dict[str, float], q: dict[str, float]) -> float:
    """Total variation distance: 0 identical, 1 disjoint."""
    return 0.5 * sum(abs(p[d] - q[d]) for d in DINUCS)


def bases_wrong(a: tuple[int, ...], b: tuple[int, ...]) -> int:
    """Bases of the wrong type if a's shuffles were used as b's null.

    Half the L1 distance between count vectors: each surplus base of one type
    sits where a base of another type should be.
    """
    return sum(abs(x - y) for x, y in zip(a, b)) // 2


def bin_by_composition(items, k):
    """Partition into k bins that minimise the worst within-bin mismatch.

    Bins on the full A/C/G/T vector, NOT on GC. GC only equalises (C+G) against
    (A+T): two oligos can share a GC fraction exactly and still differ by many
    bases through A-vs-T or C-vs-G skew, and that skew is part of what the
    mononucleotide shuffle preserves, so it is part of the criterion. Binning
    by GC therefore does not control the quantity being reported.

    Exhaustive over all medoid subsets of size k, assigning each oligo to its
    nearest medoid and scoring by the worst within-bin pairwise mismatch. That
    is C(n, k) subsets - 15,504 for 20 oligos in 5 bins - so it is exact for
    this formulation and needs no seed. Minimising the worst within-bin
    DIAMETER is NP-hard in general; this is the medoid heuristic, and the
    number it reports is the true worst mismatch of the partition it found, so
    the figure is honest even where a better partition exists.
    """
    n = len(items)
    k = min(k, n)
    best, best_score = None, None
    for medoids in itertools.combinations(range(n), k):
        bins = [[] for _ in medoids]
        for i, r in enumerate(items):
            j = min(range(k), key=lambda m: (
                bases_wrong(r["mono"], items[medoids[m]]["mono"]), m))
            bins[j].append(r)
        score = 0
        for b in bins:
            for x, y in itertools.combinations(b, 2):
                score = max(score, bases_wrong(x["mono"], y["mono"]))
        if best_score is None or score < best_score:
            best, best_score = [b for b in bins if b], score
    return best


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", nargs="+", required=True,
                    help="the panel's per-oligo FASTA files (one record each)")
    ap.add_argument("--bins", type=int, nargs="+", default=[1, 2, 3, 4, 5],
                    help="bin counts to report a worst-case mismatch for")
    ap.add_argument("--shuffle-probe", type=int, default=50,
                    help="shuffles per oligo used to measure how far the null "
                         "itself moves dinucleotide composition")
    ap.add_argument("--seed", type=int, default=20261218,
                    help="seed for the probe shuffles; recorded in the output")
    ap.add_argument("--out", help="optional TSV of per-oligo composition")
    ap.add_argument("--pairs-out", help="optional TSV of all pairwise distances")
    a = ap.parse_args()

    if a.shuffle_probe < 2:
        die("--shuffle-probe must be >= 2")
    if any(k < 1 for k in a.bins):
        die("--bins values must be >= 1")

    rows = []
    for p in a.fasta:
        header, seq = read_one_record(Path(p))
        sid = header.split()[0]
        m = mono(seq)
        rows.append({"sequence_id": sid, "path": p, "length": len(seq),
                     "A": m[0], "C": m[1], "G": m[2], "T": m[3],
                     "gc": (m[1] + m[2]) / len(seq), "mono": m,
                     "dinuc": dinuc_freq(seq), "seq": seq})
    if len(rows) < 2:
        die("need at least two oligos to measure a spread")
    ids = [r["sequence_id"] for r in rows]
    if len(set(ids)) != len(ids):
        die("duplicate sequence_id across the FASTAs")
    lengths = {r["length"] for r in rows}
    if len(lengths) > 1:
        print(f"NOTE: oligos are not all the same length ({sorted(lengths)}); "
              "mismatches below are counts, not fractions", file=sys.stderr)
    L = max(lengths)

    print(f"[panel_composition] {len(rows)} oligos, length "
          f"{'/'.join(str(x) for x in sorted(lengths))}, probe seed {a.seed}")

    # ---- 1. mononucleotide composition: the decisive criterion -------------
    print("\n== Mononucleotide composition (this is what decides sharing) ==")
    gcs = sorted(r["gc"] for r in rows)
    print(f"  GC fraction: min {gcs[0]:.3f}, median {gcs[len(gcs) // 2]:.3f}, "
          f"max {gcs[-1]:.3f}  (spread {gcs[-1] - gcs[0]:.3f})")
    groups: dict[tuple[int, ...], list[str]] = {}
    for r in rows:
        groups.setdefault(r["mono"], []).append(r["sequence_id"])
    shareable = sum(len(v) for v in groups.values() if len(v) > 1)
    print(f"  distinct A/C/G/T count vectors: {len(groups)} across {len(rows)} oligos")
    print(f"  oligos sharing an identical vector: {shareable} "
          f"(these could share a panel with NO approximation)")
    for vec, members in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        if len(members) > 1:
            print(f"    A{vec[0]} C{vec[1]} G{vec[2]} T{vec[3]}: "
                  f"{', '.join(sorted(members))}")

    pairs = []
    for x, y in itertools.combinations(rows, 2):
        pairs.append({
            "oligo_a": x["sequence_id"], "oligo_b": y["sequence_id"],
            "bases_wrong": bases_wrong(x["mono"], y["mono"]),
            "delta_gc": round(abs(x["gc"] - y["gc"]), 4),
            "dinuc_tv": round(tv(x["dinuc"], y["dinuc"]), 4),
        })
    bw = sorted(p["bases_wrong"] for p in pairs)
    print(f"  pairwise mismatch if two oligos shared a panel: min {bw[0]}, "
          f"median {bw[len(bw) // 2]}, max {bw[-1]} bases of {L}")

    print("\n  Worst mismatch inside a bin, binning on the A/C/G/T vector:")
    print(f"    {'bins':>5} {'worst mismatch':>16} {'as % of length':>15} "
          f"{'median dinuc TV':>16} {'null panels':>12}")
    within_bin_tv = {}
    for k in a.bins:
        if k > len(rows):
            continue
        worst, tvs_k = 0, []
        for b in bin_by_composition(rows, k):
            for x, y in itertools.combinations(b, 2):
                worst = max(worst, bases_wrong(x["mono"], y["mono"]))
                tvs_k.append(tv(x["dinuc"], y["dinuc"]))
        tvs_k.sort()
        within_bin_tv[k] = tvs_k[len(tvs_k) // 2] if tvs_k else None
        shown = f"{within_bin_tv[k]:.3f}" if tvs_k else "n/a"
        print(f"    {k:>5} {f'{worst} bases':>16} {100 * worst / L:>14.1f}% "
              f"{shown:>16} {k:>12}")
    print(f"    {len(rows):>5} {'0 bases':>16} {0.0:>14.1f}% {'n/a':>16} "
          f"{len(rows):>12}   <- per-oligo (current)")

    # ---- 2. dinucleotide: context, against a sampling noise floor ---------
    print("\n== Dinucleotide composition (context, NOT the criterion) ==")
    n_steps = L - 1
    tvs = sorted(pr["dinuc_tv"] for pr in pairs)
    med_between = tvs[len(tvs) // 2]

    # Noise floor: TV between two independent n_steps samples from the panel's
    # pooled dinucleotide distribution. Two oligos cannot be told apart below
    # this, however different their underlying composition.
    pooled, cum, keys, acc = {}, [], [], 0.0
    for d in DINUCS:
        pooled[d] = sum(r["dinuc"][d] for r in rows) / len(rows)
        acc += pooled[d]
        cum.append(acc)
        keys.append(d)

    def sample_freq(rng):
        c = Counter()
        for _ in range(n_steps):
            u = rng.random()
            for d, hi in zip(keys, cum):
                if u <= hi:
                    c[d] += 1
                    break
            else:
                c[keys[-1]] += 1
        return {d: c[d] / n_steps for d in DINUCS}

    rng = random.Random(f"floor|{a.seed}")
    floor = sorted(tv(sample_freq(rng), sample_freq(rng)) for _ in range(400))
    f_lo, f_med, f_hi = floor[20], floor[200], floor[380]
    print(f"  noise floor at {n_steps} dinucleotide steps: TV between two")
    print(f"  independent samples of the SAME distribution is {f_med:.3f} "
          f"(90% range {f_lo:.3f}-{f_hi:.3f})")
    print(f"  between oligos, TV distance: min {tvs[0]:.3f}, "
          f"median {med_between:.3f}, max {tvs[-1]:.3f}")
    above = sum(1 for t in tvs if t > f_hi)
    print(f"  pairs above the floor's 95th percentile: {above}/{len(tvs)}")
    if med_between <= f_hi:
        print(f"  -> the between-oligo distances sit inside the sampling noise of")
        print(f"     a {L}-mer, so these oligos are INDISTINGUISHABLE in")
        print("     dinucleotide composition at this length. The metric cannot")
        print("     argue either way; decide on the mononucleotide mismatch above.")
    else:
        print("  -> some pairs differ by more than sampling noise, so dinucleotide")
        print("     composition does separate these oligos. The shuffle randomises")
        print("     dinucleotides anyway, so this does not affect exchangeability,")
        print("     but the oligos do differ in the DNA shape 3SPN.2C will read -")
        print("     which matters for interpreting any hit.")
    for k in sorted(within_bin_tv):
        if k > 1 and within_bin_tv[k] is not None:
            med = within_bin_tv[k]
            print(f"     with {k} bins, within-bin median TV {med:.3f} "
                  f"({'within noise' if med <= f_hi else 'above noise'})")

    if a.out:
        with open(a.out, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["sequence_id", "length", "A", "C", "G", "T", "gc_fraction"]
                       + [f"dinuc_{d}" for d in DINUCS])
            for r in sorted(rows, key=lambda x: x["sequence_id"]):
                w.writerow([r["sequence_id"], r["length"], r["A"], r["C"],
                            r["G"], r["T"], f"{r['gc']:.4f}"]
                           + [f"{r['dinuc'][d]:.4f}" for d in DINUCS])
        print(f"\n[panel_composition] per-oligo composition -> {a.out}")
    if a.pairs_out:
        with open(a.pairs_out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(pairs[0]), delimiter="\t")
            w.writeheader()
            w.writerows(sorted(pairs, key=lambda p: -p["bases_wrong"]))
        print(f"[panel_composition] pairwise distances -> {a.pairs_out}")


if __name__ == "__main__":
    main()
