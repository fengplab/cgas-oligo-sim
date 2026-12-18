#!/usr/bin/env python3
"""Place the protein for one free-association replicate, or check that it can be.

The merged system from GENESIS_SETUP has the DNA where build_dna.jl built it
(along z, from the origin) and the protein in its crystal frame. Nothing
separates them, and the first real atdyn run started with 33 protein-DNA bead
pairs under 4 A apart: an excluded-volume energy of 265,394 at step 0, then a
segmentation fault. Every replicate also started from the same coordinates.

Placement (run mode, once per replicate, in GENESIS_CG_RUN):
  1. Translate the DNA so its centroid sits at the box centre. It keeps its
     built orientation and shape.
  2. Rotate the protein rigidly by a uniformly random rotation and translate
     its centroid to a uniformly random point, such that the whole protein
     lies inside the primary box.
  3. Accept only if every protein bead is at least --min-gap from every DNA
     bead, measured with the minimum-image convention - so from the DNA's
     periodic copies too. With --max-gap, also require the closest such
     distance to be no more than --max-gap. Otherwise draw again.
  The default gap is the Debye-Hueckel cutoff (cg_cutoffdist_ele): at the
  first step no protein-DNA electrostatic pair is inside the cutoff, so the
  first encounter comes from diffusion rather than from where the start file
  happened to put the protein.

  --max-gap turns the uniform-in-box start into a SHELL start: the protein
  begins between --min-gap and --max-gap from the DNA instead of anywhere in
  the box. This exists because the first pilot wasted most of its cost. In a
  550 A box only ~1.4% of the volume lies within 52 A of a 60-mer, so 82% of
  replicates never reached the DNA at all, and the measured bound rate fell
  monotonically with starting distance (45% below 60 A, 9% beyond 200 A;
  Cochran-Armitage z = -7.4 over 1000 null replicates).

  This changes what the arm measures, and the change is deliberate: a
  uniform-in-box start measures encounter rate AND occupancy together, while a
  shell start measures occupancy GIVEN an encounter. For a ChIP occupancy
  proxy the latter is the intended observable - ChIP does not report how long
  a protein took to find the fragment. Leave --max-gap unset to reproduce the
  uniform-in-box behaviour of the first pilot.

  Acceptance is by rejection from the same uniform draw, so a start is uniform
  over the ACCESSIBLE REGION of the shell, not uniform in the gap itself. That
  is the honest object: it weights by available volume (so realised gaps skew
  toward --max-gap), it stays unbiased between the DNA's ends and middle, and
  it never asks for an orientation that cannot achieve a given gap. Drawing
  the gap directly would require a gap-to-position map that is not well
  defined for a non-spherical protein beside a rod.

  The draw is seeded from the job's own seed through a separate stream
  ("placement|<seed>"), so a replicate's start is reproducible on its own and
  independent of atdyn's velocities, which use the seed directly.

Check (check mode, once per oligo and arm, in GENESIS_SETUP), so a box that
cannot work fails before any replicate is submitted:
  - the DNA must clear its own periodic copies by --min-gap along every axis
    (box - DNA extent >= gap). Otherwise the oligo interacts with itself across
    the boundary and behaves as an endless polymer;
  - the protein, in any orientation, must clear its own copies by --min-gap
    (box - protein diameter >= gap);
  - at least one placement must succeed with a fixed seed, and the acceptance
    rate is reported. With --max-gap the acceptance rate is the fraction of
    draws landing in the shell, which is small by construction (a few per cent
    in a large box); check mode therefore stops once it has seen a handful of
    successes rather than after a fixed number of draws.

Units: a .gro is in nanometres and GENESIS multiplies by 10 on read; --box and
--min-gap are in angstrom, like [BOUNDARY] box_size_x. The .gro's own box line
must agree with --box-angstrom, or the check would describe a different box
from the one simulated.

Standard library only: this runs inside the genesis-cg image, which has
python3 but no numpy.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import random
import sys


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def read_gro(path):
    """(lines, n, coords_angstrom). Coordinates parsed as GENESIS does:
    fixed columns up to 20, then free format (fileio_grocrd.fpp), as in
    merge_cg_system.py."""
    lines = open(path).read().splitlines()
    if len(lines) < 3:
        die(f"{path}: too short to be a .gro")
    try:
        n = int(lines[1])
    except ValueError:
        die(f"{path}: line 2 is not an atom count: {lines[1]!r}")
    if len(lines) < 3 + n:
        die(f"{path}: declares {n} atoms but has {len(lines) - 3} atom lines")
    xyz = []
    for ln, line in enumerate(lines[2:2 + n], start=3):
        rest = line[20:].split()
        if len(rest) not in (3, 6):
            die(f"{path}:{ln}: expected 3 or 6 coordinate fields, got {len(rest)}")
        xyz.append([float(v) * 10.0 for v in rest[:3]])
    return lines, n, xyz


def read_roles(path, n):
    """Role per bead from the bead map, keyed on bead_index, never row order."""
    roles = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            roles[int(row["bead_index"])] = row["role"]
    if sorted(roles) != list(range(n)):
        die(f"{path}: bead map covers {len(roles)} bead(s), but the .gro has {n}; "
            "they describe different systems")
    unknown = set(roles.values()) - {"dna", "protein"}
    if unknown:
        die(f"{path}: roles {sorted(unknown)} are not placed by this step "
            "(dna and protein only)")
    dna = [i for i in range(n) if roles[i] == "dna"]
    pro = [i for i in range(n) if roles[i] == "protein"]
    if not dna or not pro:
        die(f"{path}: need both DNA and protein beads (dna={len(dna)}, "
            f"protein={len(pro)})")
    return dna, pro


def centroid(pts):
    k = len(pts)
    return [sum(p[a] for p in pts) / k for a in range(3)]


def random_rotation(rng):
    """Uniform random rotation matrix (Shoemake 1992, unit quaternion)."""
    u1, u2, u3 = rng.random(), rng.random(), rng.random()
    a, b = math.sqrt(1 - u1), math.sqrt(u1)
    w = a * math.sin(2 * math.pi * u2)
    x = a * math.cos(2 * math.pi * u2)
    y = b * math.sin(2 * math.pi * u3)
    z = b * math.cos(2 * math.pi * u3)
    rot = [[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
           [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
           [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]
    return rot, (w, x, y, z)


def apply(rot, p):
    return [rot[r][0] * p[0] + rot[r][1] * p[1] + rot[r][2] * p[2]
            for r in range(3)]


def min_image_gap(pro, dna, box, floor2=0.0):
    """Smallest minimum-image protein-DNA distance (angstrom).

    Returns None as soon as any pair is closer than sqrt(floor2), which lets a
    caller reject a draw without scanning the rest. floor2 = 0 (the default)
    never short-circuits and always returns the true minimum.
    """
    best = float("inf")
    for p in pro:
        px, py, pz = p
        for d in dna:
            dx = px - d[0]
            dx -= box * round(dx / box)
            dy = py - d[1]
            dy -= box * round(dy / box)
            dz = pz - d[2]
            dz -= box * round(dz / box)
            r2 = dx * dx + dy * dy + dz * dz
            if r2 < floor2:
                return None
            if r2 < best:
                best = r2
    return math.sqrt(best)


def accepted(pro, dna, box, gap2, max_gap):
    """The realised gap if this draw is acceptable, else None.

    Acceptable means every minimum-image protein-DNA pair is at least
    sqrt(gap2) apart and, when max_gap is set, the closest one is within
    max_gap - i.e. the protein sits in the shell rather than anywhere beyond
    it.
    """
    g = min_image_gap(pro, dna, box, gap2)
    if g is None:
        return None
    if max_gap is not None and g > max_gap:
        return None
    return g


def draw(rng, pro_local, r_max, box):
    rot, quat = random_rotation(rng)
    centre = [rng.uniform(r_max, box - r_max) for _ in range(3)]
    placed = [[c + v for c, v in zip(centre, apply(rot, p))] for p in pro_local]
    return placed, quat, centre


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gro", required=True, help="merged system from GENESIS_SETUP")
    ap.add_argument("--bead-map", required=True)
    ap.add_argument("--box-angstrom", type=float, required=True)
    ap.add_argument("--min-gap", type=float, required=True,
                    help="angstrom; default in the pipeline: cg_cutoffdist_ele")
    ap.add_argument("--max-gap", type=float,
                    help="angstrom; with it, the start is drawn on a shell "
                         "between --min-gap and --max-gap from the DNA instead "
                         "of anywhere in the box. Unset reproduces the "
                         "uniform-in-box start of the first pilot.")
    ap.add_argument("--max-attempts", type=int, default=1000)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check-only", action="store_true",
                      help="validate the box and placement feasibility; write nothing")
    mode.add_argument("--seed", type=int, help="the job's seed (run mode)")
    ap.add_argument("--out", help="run mode: placed .gro")
    ap.add_argument("--report", help="run mode: one-row TSV recording the placement")
    args = ap.parse_args()

    for f in (args.gro, args.bead_map):
        if not os.path.isfile(f):
            die(f"{f}: no such file")
    box, gap = args.box_angstrom, args.min_gap
    if box <= 0 or gap <= 0:
        die("--box-angstrom and --min-gap must be > 0")
    if args.max_attempts < 1:
        die("--max-attempts must be >= 1")
    max_gap = args.max_gap
    if max_gap is not None:
        if max_gap <= gap:
            die(f"--max-gap ({max_gap:g} A) must be greater than --min-gap "
                f"({gap:g} A); the shell would be empty")
        if max_gap >= box / 2:
            die(f"--max-gap ({max_gap:g} A) must be less than half the box "
                f"({box / 2:g} A); beyond that the shell wraps around the "
                "periodic boundary and is not a shell")
    if args.seed is not None and not (args.out and args.report):
        die("run mode needs --out and --report")

    lines, n, xyz = read_gro(args.gro)
    box_line = lines[2 + n].split() if len(lines) > 2 + n else []
    if len(box_line) < 3 or any(abs(float(v) * 10.0 - box) > 1e-3 for v in box_line[:3]):
        die(f"{args.gro}: box line {box_line} (nm) is not a {box:g} A cube; the "
            ".gro and --box-angstrom describe different boxes")
    dna_idx, pro_idx = read_roles(args.bead_map, n)

    # DNA: centred in the box, shape and orientation as built.
    dna0 = [xyz[i] for i in dna_idx]
    dc = centroid(dna0)
    dna = [[p[a] - dc[a] + box / 2 for a in range(3)] for p in dna0]
    extent = [max(p[a] for p in dna) - min(p[a] for p in dna) for a in range(3)]

    # Protein in its own frame: centred, then rotated as a rigid body.
    pro0 = [xyz[i] for i in pro_idx]
    pc = centroid(pro0)
    pro_local = [[p[a] - pc[a] for a in range(3)] for p in pro0]
    r_max = max(math.sqrt(sum(v * v for v in p)) for p in pro_local)

    problems = []
    for a, name in enumerate("xyz"):
        if box - extent[a] < gap:
            problems.append(
                f"DNA spans {extent[a]:.1f} A along {name}, so it comes within "
                f"{box - extent[a]:.1f} A of its own periodic copy (needs >= "
                f"{gap:g} A). Minimum box for this oligo: {extent[a] + gap:.0f} A")
    if box - 2 * r_max < gap:
        problems.append(
            f"protein diameter is up to {2 * r_max:.1f} A, so in some orientation "
            f"it comes within {box - 2 * r_max:.1f} A of its own copy (needs >= "
            f"{gap:g} A). Minimum box: {2 * r_max + gap:.0f} A")
    if problems:
        die(f"box {box:g} A is too small:\n  " + "\n  ".join(problems))

    gap2 = gap * gap
    window = f"{gap:g}-{max_gap:g} A shell" if max_gap is not None \
        else f">= {gap:g} A"
    if args.check_only:
        rng = random.Random("placement|check")
        # A shell is a small target, so counting successes out of a fixed
        # number of draws would report 0 for a perfectly workable shell. Draw
        # until WANT successes or max_attempts draws, whichever comes first,
        # and report the rate over the draws actually made.
        want = 5 if max_gap is not None else 1
        trials = ok = 0
        gaps_seen = []
        while trials < args.max_attempts and ok < want:
            trials += 1
            g = accepted(draw(rng, pro_local, r_max, box)[0], dna, box, gap2,
                         max_gap)
            if g is not None:
                ok += 1
                gaps_seen.append(g)
        if ok == 0:
            die(f"no valid placement in {trials} draws: the protein cannot sit "
                f"{window} from the DNA in a {box:g} A box")
        rate = 100.0 * ok / trials
        shell_note = ""
        if max_gap is not None:
            shell_note = (f", realised gaps {min(gaps_seen):.0f}-"
                          f"{max(gaps_seen):.0f} A")
        print(f"[place_protein] box {box:g} A OK: DNA extent "
              f"{extent[0]:.1f} x {extent[1]:.1f} x {extent[2]:.1f} A, protein "
              f"radius {r_max:.1f} A, start {window}, placement acceptance "
              f"{ok}/{trials} ({rate:.1f}%){shell_note}")
        if max_gap is not None and rate < 1.0:
            # Not fatal: the run-mode loop gets max_attempts draws of its own.
            # But at this rate many replicates will exhaust them, so say so
            # here rather than let a fraction of the campaign fail later.
            sys.stderr.write(
                f"WARNING: only {rate:.2f}% of draws land in the "
                f"{window}; with --max-attempts {args.max_attempts} about "
                f"{100.0 * (1 - ok / trials) ** args.max_attempts:.1f}% of "
                "replicates would fail to place. Widen the shell or shrink "
                "the box.\n")
        return

    rng = random.Random(f"placement|{args.seed}")
    achieved = None
    for attempt in range(1, args.max_attempts + 1):
        placed, quat, centre = draw(rng, pro_local, r_max, box)
        achieved = accepted(placed, dna, box, gap2, max_gap)
        if achieved is not None:
            break
    else:
        die(f"no placement with gap {window} in {args.max_attempts} draws "
            f"(seed {args.seed})")

    new_xyz = list(xyz)
    for i, p in zip(dna_idx, dna):
        new_xyz[i] = p
    for i, p in zip(pro_idx, placed):
        new_xyz[i] = p
    out_lines = lines[:2]
    for i, line in enumerate(lines[2:2 + n]):
        x, y, z = (v / 10.0 for v in new_xyz[i])
        out_lines.append(f"{line[:20]}{x:>8.3f}{y:>8.3f}{z:>8.3f}")
    out_lines += lines[2 + n:]

    tmp_out, tmp_rep = args.out + ".tmp", args.report + ".tmp"
    with open(tmp_out, "w") as fh:
        fh.write("\n".join(out_lines) + "\n")
    with open(tmp_rep, "w") as fh:
        fh.write("seed\tattempt\tquat_w\tquat_x\tquat_y\tquat_z\tcentre_x\t"
                 "centre_y\tcentre_z\tmin_gap_angstrom\trequired_gap_angstrom\t"
                 "box_angstrom\tmax_gap_angstrom\n")
        fh.write("\t".join(str(v) for v in (
            args.seed, attempt, *(f"{q:.6f}" for q in quat),
            *(f"{c:.3f}" for c in centre), f"{achieved:.2f}", f"{gap:g}",
            f"{box:g}", "" if max_gap is None else f"{max_gap:g}")) + "\n")
    os.replace(tmp_out, args.out)
    os.replace(tmp_rep, args.report)
    print(f"[place_protein] seed {args.seed}: placed on attempt {attempt}, "
          f"min protein-DNA gap {achieved:.1f} A (required {window})")


if __name__ == "__main__":
    main()
