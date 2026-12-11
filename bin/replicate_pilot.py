#!/usr/bin/env python3
"""Profile how many replicates the campaign needs, from one pilot run.

Reads one arm's observed occupancy (occupancy_<arm>.tsv) and its in-run null
(null_occupancy_<arm>.tsv), both run with R_max replicates, and reports, for
each replicate count R in --grid, what that R would have given. Nothing here
chooses R: the tables show the trade-off and the choice is the user's.

What is computed, per oligo
---------------------------
Variance components, from all R_max replicates:
  within_obs   mean over positions of the between-replicate variance of the
               observed dwell_frac. The noise one replicate carries.
  within_null  the same for the shuffles.
  between_null variance of the TRUE per-(shuffle, position) means, i.e. of the
               null distribution the threshold is a percentile of, estimated
               as var(observed means) - within_null / R_max (method of
               moments; clipped at 0 and flagged when it is).

By replicate count R (one row per oligo and R):
  obs_se_median, obs_se_max    standard error of an observed position's mean,
                               sqrt(within / R), over positions.
  null_noise_share             within_null/R / (between_null + within_null/R):
                               the share of the null's spread that is
                               replicate noise rather than real differences
                               between shuffled sequences. Noise widens the
                               null and lifts its upper percentile, which makes
                               the threshold conservative.
  threshold_mean, threshold_sd the null-percentile threshold over --bootstrap
                               subsamples of R replicates per shuffle, drawn
                               without replacement from the R_max that ran.
  n_calls_mean                 positions whose observed mean (R subsampled
                               replicates) exceeds that threshold.
  call_jaccard_mean            agreement of those calls with the calls made
                               from all R_max replicates (1 when both empty).

The tables also give, per oligo, the R at which null_noise_share falls to 10%
and to 5%. Those two levels are reference marks, not a recommendation.

Limits, to read the output with
-------------------------------
- Subsampling without replacement from R_max replicates makes call agreement
  optimistic as R approaches R_max (at R = R_max it is 1 by construction).
  Read the agreement curve where it flattens well below R_max.
- Calls here use the threshold alone. call_sites.py also applies dwell_min
  and, when set, the replicate gate, so its site counts will differ.
- One oligo in one arm is one pilot. Another arm or a longer oligo can need a
  different R.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd

OBS_COLS = ["sequence_id", "replicate", "position", "dwell_frac"]
NULL_COLS = ["sequence_id", "shuffle_id", "replicate", "position", "dwell_frac"]


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def read(path: str, cols: list[str], what: str) -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t")
    miss = [c for c in cols if c not in d.columns]
    if miss:
        die(f"{what} {path}: missing column(s) {miss}")
    if d.empty:
        die(f"{what} {path}: no rows")
    return d[cols]


def rng_for(seed: int, *parts) -> np.random.Generator:
    h = hashlib.sha256("|".join(map(str, (seed,) + parts)).encode()).digest()
    return np.random.default_rng(int.from_bytes(h[:8], "big"))


def to_matrix(d: pd.DataFrame, what: str) -> np.ndarray:
    """Replicates x positions, refusing gaps rather than filling them."""
    m = d.pivot(index="replicate", columns="position", values="dwell_frac")
    if m.isna().any().any():
        die(f"{what}: some replicate lacks some position; the pilot needs a "
            "complete replicate x position table")
    return m.sort_index().to_numpy(dtype=float)


def profile_oligo(sid, obs, nul, grid, pct, n_boot, seed):
    O = to_matrix(obs, f"{sid} observed")
    shuffles = sorted(nul["shuffle_id"].unique())
    N = np.stack([to_matrix(nul[nul["shuffle_id"] == s], f"{sid} shuffle {s}")
                  for s in shuffles])                  # shuffle x rep x pos
    r_obs, n_pos = O.shape
    n_sh, r_null, n_pos_null = N.shape
    if n_pos_null != n_pos:
        die(f"{sid}: observed has {n_pos} positions, null {n_pos_null}")
    if r_obs != r_null:
        die(f"{sid}: observed ran {r_obs} replicates and the null {r_null}. "
            "The pilot compares them at equal R; run with null_replicates "
            "unset so it matches cg_replicates.")
    r_max = r_obs
    if r_max < 2:
        die(f"{sid}: {r_max} replicate(s); a variance needs at least 2")
    bad = [r for r in grid if r > r_max]
    if bad:
        die(f"{sid}: grid value(s) {bad} exceed the {r_max} replicates that ran")

    within_obs = float(O.var(axis=0, ddof=1).mean())
    within_null = float(N.var(axis=1, ddof=1).mean())
    raw_between = float(N.mean(axis=1).var(ddof=1)) - within_null / r_max
    between_null = max(raw_between, 0.0)

    full_thr = np.percentile(N.mean(axis=1), pct)
    full_calls = set(np.flatnonzero(O.mean(axis=0) > full_thr))

    def r_for(share):
        if between_null <= 0:
            return float("nan")
        # within/R / (between + within/R) = share  ->  R = within (1-share) / (share between)
        return within_null * (1 - share) / (share * between_null)

    se = np.sqrt(O.var(axis=0, ddof=1))
    rows = []
    for R in grid:
        rng = rng_for(seed, sid, R)
        thr = np.empty(n_boot)
        ncalls = np.empty(n_boot)
        jac = np.empty(n_boot)
        for b in range(n_boot):
            oi = rng.choice(r_max, R, replace=False)
            ni = np.stack([rng.choice(r_max, R, replace=False) for _ in range(n_sh)])
            null_means = np.take_along_axis(N, ni[:, :, None], axis=1).mean(axis=1)
            t = np.percentile(null_means, pct)
            calls = set(np.flatnonzero(O[oi].mean(axis=0) > t))
            union = calls | full_calls
            thr[b] = t
            ncalls[b] = len(calls)
            jac[b] = 1.0 if not union else len(calls & full_calls) / len(union)
        noise = within_null / R
        rows.append({
            "sequence_id": sid, "R": R,
            "obs_se_median": float(np.median(se / np.sqrt(R))),
            "obs_se_max": float(np.max(se / np.sqrt(R))),
            "null_noise_share": (noise / (between_null + noise)) if (between_null + noise) > 0 else float("nan"),
            "threshold_mean": float(thr.mean()),
            "threshold_sd": float(thr.std(ddof=1)) if n_boot > 1 else float("nan"),
            "n_calls_mean": float(ncalls.mean()),
            "call_jaccard_mean": float(jac.mean()),
            "at_r_max": R == r_max,
        })
    var_row = {
        "sequence_id": sid, "replicates_run": r_max, "shuffles": n_sh,
        "positions": n_pos, "within_obs": within_obs,
        "within_null": within_null, "between_null": between_null,
        "between_null_clipped": raw_between < 0,
        "R_noise_share_10pct": r_for(0.10), "R_noise_share_5pct": r_for(0.05),
        "calls_at_r_max": len(full_calls), "threshold_at_r_max": float(full_thr),
    }
    return rows, var_row


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--occupancy", required=True, help="occupancy_<arm>.tsv")
    ap.add_argument("--null-occupancy", required=True, help="null_occupancy_<arm>.tsv")
    ap.add_argument("--grid", default="5,10,20,30,40,50",
                    help="comma-separated replicate counts to profile")
    ap.add_argument("--null-percentile", type=float, default=90.0,
                    help="as params.null_percentile (default 90)")
    ap.add_argument("--bootstrap", type=int, default=200)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    try:
        grid = sorted({int(x) for x in args.grid.split(",") if x.strip()})
    except ValueError:
        die(f"--grid must be integers, got {args.grid!r}")
    if not grid or grid[0] < 2:
        die("--grid values must be >= 2")
    if not 0 < args.null_percentile < 100:
        die("--null-percentile must be in (0, 100)")
    if args.bootstrap < 2:
        die("--bootstrap must be >= 2")

    obs = read(args.occupancy, OBS_COLS, "occupancy")
    nul = read(args.null_occupancy, NULL_COLS, "null occupancy")
    missing = sorted(set(obs["sequence_id"]) - set(nul["sequence_id"]))
    if missing:
        die(f"no null for {missing}")

    by_r, var = [], []
    for sid, o in obs.groupby("sequence_id", sort=True):
        rows, v = profile_oligo(sid, o, nul[nul["sequence_id"] == sid], grid,
                                args.null_percentile, args.bootstrap, args.seed)
        by_r += rows
        var.append(v)
        print(f"[replicate_pilot] {sid}: {v['replicates_run']} replicates, "
              f"{v['shuffles']} shuffles, {v['positions']} positions; "
              f"noise share <=10% at R~{v['R_noise_share_10pct']:.1f}, "
              f"<=5% at R~{v['R_noise_share_5pct']:.1f}"
              + ("  [between-shuffle variance clipped at 0: the null's spread "
                 "is all replicate noise at this R_max]"
                 if v["between_null_clipped"] else ""))

    os.makedirs(args.out_dir, exist_ok=True)
    outs = {
        "replicate_pilot_by_R.tsv": pd.DataFrame(by_r),
        "replicate_pilot_variance.tsv": pd.DataFrame(var),
    }
    for name, df in outs.items():
        tmp = os.path.join(args.out_dir, name + ".tmp")
        df.to_csv(tmp, sep="\t", index=False, float_format="%.6g")
        os.replace(tmp, os.path.join(args.out_dir, name))
    meta = {"occupancy": os.path.abspath(args.occupancy),
            "null_occupancy": os.path.abspath(args.null_occupancy),
            "grid": grid, "null_percentile": args.null_percentile,
            "bootstrap": args.bootstrap, "seed": args.seed,
            "numpy": np.__version__, "pandas": pd.__version__,
            "python": sys.version.split()[0]}
    tmp = os.path.join(args.out_dir, "replicate_pilot_run.json.tmp")
    with open(tmp, "w") as fh:
        json.dump(meta, fh, indent=2)
    os.replace(tmp, os.path.join(args.out_dir, "replicate_pilot_run.json"))
    print(f"[replicate_pilot] wrote {', '.join(outs)} and replicate_pilot_run.json "
          f"to {args.out_dir}")


if __name__ == "__main__":
    main()
