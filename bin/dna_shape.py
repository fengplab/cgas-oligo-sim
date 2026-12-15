#!/usr/bin/env python3
"""Intrinsic curvature and bendability of each oligo, from 3SPN.2C alone.

Reads what `build_dna.jl -C -t 1` writes for a sequence - the CG coordinates
(.gro) and the topology (.itp) - and reports, per base pair, how much the
helical axis bends there and how stiff that bend is. No simulation, no
protein. The input is the sequence; the output is the force field's own
answer about its shape.

This characterises H0: that a positional preference is explained by
sequence-dependent mechanics rather than base readout. It predicts no binding.

Why the built structure is the right thing to measure
-----------------------------------------------------
Checked against genesis_cg_tool 52b13a3a: every angle in the built .gro sits
at its .itp equilibrium value to a median of 0.01 deg (max 0.04). The built
coordinates are the minimum of the bonded terms, not a rough starting guess.
They are NOT the minimum of the whole potential - excluded volume,
electrostatics and base pairing relax it further during a simulation - so this
is the INTRINSIC shape, before non-bonded relaxation.

The helical axis
----------------
Base-pair centres, taken as the midpoint of the two base (DB) beads. Measured
on real builds this gives a rise of 3.46 +/- 0.21 A, against B-DNA's ~3.4.
Sugar (DS) midpoints were tried first and give 3.93 A, because sugars sit off
the axis and their midpoint traces a longer path. The rise is reported per
step and the run fails if the median leaves --rise-window, so a wrong axis
cannot pass quietly.

Two curvature numbers per oligo, because they answer different questions
------------------------------------------------------------------------
  net_bend_deg    angle between the smoothed axis direction at the two ends.
                  COHERENCE: bends that add give a large value, bends that
                  cancel give a small one.
  total_bend_deg  every per-base-pair bend added up, ignoring direction.
                  TOTAL BENDING, which stays large even for a straight oligo.

Measured on three 77-mers: A-tracts phased at ~10.5 bp gave net 58.6 deg,
the same bases shuffled gave 11.5, while their totals were 975 and 1017. A
high total with a low net is a wavy oligo; high in both is a curved one.

Precision of the per-base-pair numbers
--------------------------------------
A .gro stores coordinates to three decimals in nm, i.e. 0.01 A. Over a 3.4 A
rise that rounding alone moves a per-base-pair bend by up to +/-0.23 deg:
checked on a fixture whose exact geometry is 5.0000 deg at every step, where
reading it back through .gro precision gives 4.77-5.16 with a mean of 4.9987.
So per-base-pair bend is unbiased but grainy at a few tenths of a degree, and
small differences between neighbouring base pairs are not meaningful. The
whole-oligo numbers average over every step and do not carry this: the same
fixture's net bend came back exactly as constructed.

Bendability
-----------
The DS-DP-DS angle force constant: sugar-phosphate-sugar along one backbone,
which is the angle that governs the axis path. Lower = floppier. DB-DS-DP and
DP-DS-DB are base-orientation angles, reported separately as k_base.
DP-DS-DP is a constant 600 in every sequence built, so it carries no sequence
information and is excluded.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import sys
from pathlib import Path

import numpy as np

from stale_outputs import handle_orphans  # noqa: E402  (bin/, beside this)

COMPLEMENT = {"DA": "DT", "DT": "DA", "DC": "DG", "DG": "DC"}
# Sequential single-hue ramps: these are magnitudes, so no rainbow, which
# would invent boundaries the data does not have.
RAMP_BEND = ["#fff0d9", "#fdd9a3", "#fdb869", "#f8913c", "#e36a18",
             "#bd4a06", "#8c3503"]
RAMP_STIFF = ["#edf3ef", "#cbe3d6", "#a2cfbb", "#73b89c", "#479c7c",
              "#2d7a5e", "#1b5742"]


def die(msg: str) -> None:
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


# ---------------------------------------------------------------- parsing


def parse_itp(path: Path):
    """[atoms] and [angles] from a genesis_cg_tool DNA topology.

    Chain membership comes from the '; +INFO+ CHAIN:' comment lines the tool
    writes, never from residue order: the two strands are separate molecules
    and their numbering both start at 1.
    """
    text = path.read_text()
    atoms, angles = [], []
    section, chain = None, 0
    for line in text.splitlines():
        head = line.strip()
        if head.startswith("["):
            section = head.strip("[] ").strip()
            continue
        if "+INFO+" in head and "CHAIN" in head:
            chain += 1
            continue
        if not head or head.startswith(";"):
            continue
        f = head.split()
        if section == "atoms":
            atoms.append({"idx": int(f[0]), "res": int(f[2]), "resn": f[3],
                          "bead": f[4], "chain": chain})
        elif section == "angles" and len(f) >= 6:
            angles.append({"i": int(f[0]), "j": int(f[1]), "k": int(f[2]),
                           "func": f[3], "eq": float(f[4]), "kf": float(f[5])})
    if not atoms:
        die(f"{path}: no [atoms] records")
    if not angles:
        die(f"{path}: no [angles] records")
    if chain != 2:
        die(f"{path}: found {chain} chain(s); a duplex topology must have 2")
    return atoms, angles


def parse_gro(path: Path, n_expected: int) -> np.ndarray:
    """Coordinates in angstrom. A .gro is nm, so every value is scaled by 10.

    Parsed as GENESIS does (fileio_grocrd.fpp): fixed columns to 20, then free
    format - the same reader convention as merge_cg_system.py.
    """
    lines = path.read_text().splitlines()
    if len(lines) < 3:
        die(f"{path}: too short to be a .gro")
    try:
        n = int(lines[1])
    except ValueError:
        die(f"{path}: line 2 is not an atom count: {lines[1]!r}")
    if n != n_expected:
        die(f"{path}: {n} beads, but its topology declares {n_expected}; "
            "the .gro and .itp describe different molecules")
    xyz = []
    for ln, line in enumerate(lines[2:2 + n], start=3):
        parts = line[20:].split()
        if len(parts) not in (3, 6):
            die(f"{path}:{ln}: expected 3 or 6 coordinate fields, got {len(parts)}")
        xyz.append([float(v) * 10.0 for v in parts[:3]])
    return np.array(xyz)


# ------------------------------------------------------------- geometry


def pair_strands(atoms):
    """Base pairs as (strand1 residue, strand2 residue), checked for complementarity.

    Strand 2 runs antiparallel, so residue i of strand 1 pairs with residue
    (N + 1 - i) of strand 2. A mismatch means the pairing assumption is wrong,
    which would silently misplace every per-base value, so it fails.
    """
    s1 = sorted({a["res"] for a in atoms if a["chain"] == 1})
    s2 = sorted({a["res"] for a in atoms if a["chain"] == 2})
    if len(s1) != len(s2):
        die(f"strands have {len(s1)} and {len(s2)} residues; a duplex needs equal lengths")
    name = {(a["chain"], a["res"]): a["resn"] for a in atoms}
    pairs, bad = [], []
    for i, r1 in enumerate(s1):
        r2 = s2[len(s2) - 1 - i]
        n1, n2 = name[(1, r1)], name[(2, r2)]
        if COMPLEMENT.get(n1) != n2:
            bad.append(f"bp{i + 1}: {n1}/{n2}")
        pairs.append((r1, r2))
    if bad:
        die(f"{len(bad)} base pair(s) are not complementary under the "
            f"antiparallel pairing, e.g. {bad[:5]}; the strand pairing is wrong")
    return pairs


def helical_axis(atoms, xyz, pairs):
    """One axis point per base pair: the midpoint of the two base beads."""
    base = {(a["chain"], a["res"]): a["idx"] for a in atoms if a["bead"] == "DB"}
    missing = [p for p in pairs if (1, p[0]) not in base or (2, p[1]) not in base]
    if missing:
        die(f"{len(missing)} base pair(s) lack a DB bead on one strand")
    return np.array([(xyz[base[(1, r1)] - 1] + xyz[base[(2, r2)] - 1]) / 2.0
                     for r1, r2 in pairs])


def bend_profile(axis: np.ndarray, end_window: int):
    """Per-base-pair bend, plus the oligo's net and total bend.

    bend[i] is the angle between the axis segment entering base pair i and the
    one leaving it, so it is defined for the interior pairs only; the two ends
    get NaN rather than a fabricated value.
    """
    seg = np.diff(axis, axis=0)
    rise = np.linalg.norm(seg, axis=1)
    if np.any(rise < 1e-6):
        die("two base-pair centres coincide; the structure is degenerate")
    u = seg / rise[:, None]
    cos = np.clip(np.sum(u[:-1] * u[1:], axis=1), -1.0, 1.0)
    inner = np.degrees(np.arccos(cos))
    bend = np.full(len(axis), np.nan)
    bend[1:-1] = inner

    w = min(end_window, len(u))
    t0, t1 = u[:w].mean(axis=0), u[-w:].mean(axis=0)
    n0, n1 = np.linalg.norm(t0), np.linalg.norm(t1)
    if n0 < 1e-9 or n1 < 1e-9:
        die("the end tangents average to zero; the axis doubles back on itself")
    net = math.degrees(math.acos(float(np.clip(t0 @ t1 / (n0 * n1), -1.0, 1.0))))
    return bend, rise, float(inner.sum()), net


def bend_azimuth(atoms, xyz, pairs, axis):
    """Where each bend points, in the base pair's own frame (degrees, 0-360).

    Phasing is about direction: bends that point the same way add, bends that
    point opposite ways cancel. The frame is built per base pair from the local
    axis direction and the vector between the two sugars, so 0 deg means the
    bend points along that sugar-to-sugar vector. This is a direction in a
    bead-level frame; it is NOT 3DNA roll/tilt and is not comparable to them.
    """
    sug = {(a["chain"], a["res"]): a["idx"] for a in atoms if a["bead"] == "DS"}
    seg = np.diff(axis, axis=0)
    u = seg / np.linalg.norm(seg, axis=1)[:, None]
    out = np.full(len(axis), np.nan)
    for i in range(1, len(axis) - 1):
        z = u[i - 1] + u[i]
        nz = np.linalg.norm(z)
        if nz < 1e-9:
            continue
        z /= nz
        r1, r2 = pairs[i]
        if (1, r1) not in sug or (2, r2) not in sug:
            continue
        y = xyz[sug[(2, r2)] - 1] - xyz[sug[(1, r1)] - 1]
        y = y - (y @ z) * z
        ny = np.linalg.norm(y)
        if ny < 1e-9:
            continue
        y /= ny
        x = np.cross(y, z)
        d = u[i] - u[i - 1]
        out[i] = math.degrees(math.atan2(float(d @ y), float(d @ x))) % 360.0
    return out


# ---------------------------------------------------------- bendability


def stiffness(atoms, angles, pairs):
    """Per-base-pair bending and base-orientation stiffness from the topology.

    DS-DP-DS spans one backbone step, so its force constant is attached to the
    step it spans and then shared between the two base pairs that step joins.
    Every angle is mapped through the [atoms] records, never by line position.
    """
    by_idx = {a["idx"]: a for a in atoms}
    res_of = {}
    for n, (r1, r2) in enumerate(pairs):
        res_of[(1, r1)] = n
        res_of[(2, r2)] = n

    axis_k = [[] for _ in pairs]
    base_k = [[] for _ in pairs]
    seen = 0
    for ang in angles:
        beads = [by_idx.get(ang[c]) for c in ("i", "j", "k")]
        if any(b is None for b in beads):
            die("an [angles] record names a bead absent from [atoms]")
        names = tuple(b["bead"] for b in beads)
        if names == ("DS", "DP", "DS"):
            ends = [res_of[(b["chain"], b["res"])] for b in (beads[0], beads[2])]
            for n in ends:
                axis_k[n].append(ang["kf"])
            seen += 1
        elif names in (("DB", "DS", "DP"), ("DP", "DS", "DB")):
            mid = beads[1]
            base_k[res_of[(mid["chain"], mid["res"])]].append(ang["kf"])
            seen += 1
        elif names == ("DP", "DS", "DP"):
            seen += 1  # constant across sequences; carries no information
    if seen != len(angles):
        die(f"{len(angles) - seen} angle(s) did not match a known bead triple")
    mean = lambda v: float(np.mean(v)) if v else float("nan")
    return [mean(v) for v in axis_k], [mean(v) for v in base_k]


# ------------------------------------------------------------- A-tracts


def a_tracts(seq: str, min_len: int, helical_repeat: float):
    """A-tracts and how well they are phased with the helical repeat.

    An A-tract is a run of >= min_len consecutive A.T base pairs containing no
    TpA step. The TpA exclusion is the point, not a detail: A4T4 bends because
    its bends add, while T4A4 - the same bases - stays nearly straight, and a
    definition that counted both would score them alike.

    The phasing score is the circular order parameter of the tract centres
    against the helical repeat: 1.0 means every tract sits at the same point
    of the helical cycle, so their bends add; 0.0 means they are scattered and
    cancel.

    It needs at least two tracts and is NaN below that. The order parameter of
    a single tract is exactly 1.0 by construction, which would read as
    "perfectly phased" for a sequence that has nothing to be in phase with.
    """
    tracts, i, n = [], 0, len(seq)
    while i < n:
        if seq[i] not in "AT":
            i += 1
            continue
        j = i
        while j + 1 < n and seq[j + 1] in "AT" and seq[j:j + 2] != "TA":
            j += 1
        if j - i + 1 >= min_len:
            tracts.append((i + 1, j + 1))          # 1-based, inclusive
        i = j + 1
    if len(tracts) < 2:
        return tracts, float("nan")
    centres = [(a + b) / 2.0 for a, b in tracts]
    phases = [2 * math.pi * c / helical_repeat for c in centres]
    r = complex(sum(math.cos(p) for p in phases),
                sum(math.sin(p) for p in phases)) / len(phases)
    return tracts, abs(r)


# -------------------------------------------------------------- outputs


def write_pdb(path: Path, atoms, xyz, per_bp, pairs, scales):
    """One pseudo-atom per bead, with two MODELs: bend, then stiffness.

    Each bead carries the value of the base pair it belongs to. B-factors are
    scaled on ranges shared by every oligo in the run (scales), because
    per-oligo autoscaling would paint a straight oligo like a kinked one. The
    real numbers stay in the TSV.
    """
    res_of = {}
    for n, (r1, r2) in enumerate(pairs):
        res_of[(1, r1)] = n
        res_of[(2, r2)] = n
    lines = []
    for model, (key, (lo, hi)) in enumerate(scales.items(), start=1):
        lines.append(f"MODEL     {model:>4}")
        lines.append(f"REMARK   2 B-FACTOR IS {key.upper()} SCALED {lo:g}..{hi:g}")
        for serial, a in enumerate(atoms, start=1):
            v = per_bp[key][res_of[(a["chain"], a["res"])]]
            b = 0.0 if not np.isfinite(v) else \
                100.0 * min(1.0, max(0.0, (v - lo) / (hi - lo) if hi > lo else 0.0))
            x, y, z = xyz[a["idx"] - 1]
            # PDB fixed columns: 13-16 name, 18-20 resName, 22 chain, 23-26 resSeq
            lines.append(
                f"ATOM  {serial:>5} {a['bead']:<4} {a['resn']:>3} D"
                f"{res_of[(a['chain'], a['res'])] + 1:>4}    "
                f"{x:>8.3f}{y:>8.3f}{z:>8.3f}{1.00:>6.2f}{b:>6.2f}")
        lines.append("ENDMDL")
    lines.append("END")
    path.write_text("\n".join(lines) + "\n")


def legend_html(ramp, lo, hi, unit):
    cells = "".join(
        f'<span style="background:{c};width:26px;height:12px;display:inline-block"></span>'
        for c in ramp)
    return (f'<div class="legend">{cells}'
            f'<span class="lab">{lo:.3g} &rarr; {hi:.3g} {unit}</span></div>')


def write_oligo_html(path: Path, sid, pdb_text, rows, scales, viewer_rel, seq):
    bend_lo, bend_hi = scales["bend_deg"]
    k_lo, k_hi = scales["k_axis"]
    table = "".join(
        "<tr><td>{bp}</td><td>{base}</td><td>{bend}</td><td>{az}</td>"
        "<td>{rise}</td><td>{ka}</td><td>{kb}</td></tr>".format(
            bp=r["bp_index"], base=r["base_pair"],
            bend="" if not np.isfinite(r["bend_deg"]) else f"{r['bend_deg']:.2f}",
            az="" if not np.isfinite(r["bend_azimuth_deg"]) else f"{r['bend_azimuth_deg']:.0f}",
            rise="" if not np.isfinite(r["rise_a"]) else f"{r['rise_a']:.2f}",
            ka="" if not np.isfinite(r["k_axis"]) else f"{r['k_axis']:.0f}",
            kb="" if not np.isfinite(r["k_base"]) else f"{r['k_base']:.0f}")
        for r in rows)
    path.write_text(f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>DNA shape: {sid}</title>
<script src="{viewer_rel}"></script>
<style>
 body{{font:14px/1.5 system-ui,sans-serif;margin:1.5rem;color:#141413;background:#faf9f7}}
 h1{{font-size:1.2rem;margin:0 0 .2rem}} .sub{{color:#73726c;margin:0 0 1rem}}
 #viewer{{width:100%;max-width:760px;height:420px;position:relative;
   border:1px solid #e3e1dc;border-radius:6px;background:#fff}}
 button{{font:inherit;padding:.35rem .8rem;margin-right:.4rem;cursor:pointer;
   border:1px solid #c7c5bf;border-radius:5px;background:#fff}}
 button[aria-pressed=true]{{background:#141413;color:#fff;border-color:#141413}}
 .legend{{margin:.6rem 0}} .legend .lab{{margin-left:.6rem;color:#73726c}}
 table{{border-collapse:collapse;margin-top:1rem;font-size:13px}}
 th,td{{border:1px solid #e3e1dc;padding:2px 8px;text-align:right}}
 th{{background:#f0efea}} td:nth-child(2){{text-align:center;font-family:monospace}}
 .seq{{font-family:monospace;word-break:break-all;color:#73726c;max-width:760px}}
 .note{{color:#73726c;max-width:760px}}
</style></head><body>
<h1>DNA shape: {sid}</h1>
<p class="sub">Intrinsic curvature and bendability from 3SPN.2C. No simulation,
no protein &mdash; this is the shape the force field gives the sequence.</p>
<div>
 <button id="b-bend" aria-pressed="true">Curvature</button>
 <button id="b-stiff" aria-pressed="false">Bendability</button>
</div>
<div id="legend-bend">{legend_html(RAMP_BEND, bend_lo, bend_hi, "&deg; bend")}</div>
<div id="legend-stiff" hidden>{legend_html(RAMP_STIFF, k_lo, k_hi, "kJ/mol/rad&sup2; (dark = stiffer)")}</div>
<div id="viewer"></div>
<p class="note">Drag to rotate, scroll to zoom. Colour scales are shared across
every oligo in this run, so two oligos can be compared directly.</p>
<p class="seq">{seq}</p>
<table><thead><tr><th>bp</th><th>pair</th><th>bend&deg;</th><th>azimuth&deg;</th>
<th>rise&nbsp;&Aring;</th><th>k_axis</th><th>k_base</th></tr></thead>
<tbody>{table}</tbody></table>
<script id="pdb" type="text/plain">{pdb_text}</script>
<script>
(function(){{
  var el=document.getElementById('viewer');
  if(typeof $3Dmol==='undefined'){{
    el.textContent='3D viewer unavailable: 3Dmol.js did not load. '+
      'The table below carries every value.'; return;
  }}
  var RB={json.dumps(RAMP_BEND)}, RS={json.dumps(RAMP_STIFF)};
  var v=$3Dmol.createViewer(el,{{backgroundColor:'white'}});
  v.addModelsAsFrames(document.getElementById('pdb').textContent,'pdb');
  function paint(ramp,frame){{
    return v.setFrame(frame).then(function(){{
      v.setStyle({{}},{{sphere:{{radius:2.0,colorfunc:function(a){{
        var t=Math.max(0,Math.min(1,a.b/100));
        return ramp[Math.min(ramp.length-1,Math.floor(t*ramp.length))];
      }}}}}});
      v.render();
    }});
  }}
  var bb=document.getElementById('b-bend'), bs=document.getElementById('b-stiff');
  bb.onclick=function(){{bb.setAttribute('aria-pressed','true');
    bs.setAttribute('aria-pressed','false');
    document.getElementById('legend-bend').hidden=false;
    document.getElementById('legend-stiff').hidden=true; paint(RB,0);}};
  bs.onclick=function(){{bs.setAttribute('aria-pressed','true');
    bb.setAttribute('aria-pressed','false');
    document.getElementById('legend-bend').hidden=true;
    document.getElementById('legend-stiff').hidden=false; paint(RS,1);}};
  paint(RB,0).then(function(){{v.zoomTo();v.zoom(1.45);v.render();}});
}})();
</script></body></html>
""")


# ----------------------------------------------------------------- main


def analyse(sid, itp: Path, gro: Path, args):
    atoms, angles = parse_itp(itp)
    xyz = parse_gro(gro, len(atoms))
    pairs = pair_strands(atoms)
    axis = helical_axis(atoms, xyz, pairs)
    bend, rise, total, net = bend_profile(axis, args.end_window)
    azim = bend_azimuth(atoms, xyz, pairs, axis)
    k_axis, k_base = stiffness(atoms, angles, pairs)

    med = float(np.median(rise))
    lo, hi = args.rise_window
    if not lo <= med <= hi:
        die(f"{sid}: median base-pair rise is {med:.2f} A, outside {lo}-{hi}. "
            "The helical axis is not being measured correctly; refusing to "
            "report curvature from it.")

    name = {(a["chain"], a["res"]): a["resn"] for a in atoms}
    seq = "".join(name[(1, r1)][-1] for r1, _ in pairs)
    rise_bp = np.full(len(pairs), np.nan)
    rise_bp[:-1] = rise

    rows = []
    for n, (r1, r2) in enumerate(pairs):
        rows.append({
            "sequence_id": sid, "bp_index": n + 1,
            "base_pair": f"{name[(1, r1)][-1]}:{name[(2, r2)][-1]}",
            "step_bases": seq[n:n + 2] if n + 1 < len(seq) else "",
            "bend_deg": bend[n], "bend_azimuth_deg": azim[n],
            "rise_a": rise_bp[n], "k_axis": k_axis[n], "k_base": k_base[n],
        })
    tracts, phasing = a_tracts(seq, args.atract_min, args.helical_repeat)
    finite = bend[np.isfinite(bend)]
    summary = {
        "sequence_id": sid, "length_bp": len(pairs), "sequence": seq,
        "net_bend_deg": net, "total_bend_deg": total,
        "end_to_end_over_contour": float(np.linalg.norm(axis[-1] - axis[0]) / rise.sum()),
        "max_bend_deg": float(finite.max()) if finite.size else float("nan"),
        "max_bend_at_bp": int(np.nanargmax(bend) + 1) if finite.size else -1,
        "median_rise_a": med,
        "mean_k_axis": float(np.nanmean(k_axis)), "min_k_axis": float(np.nanmin(k_axis)),
        "softest_bp": int(np.nanargmin(k_axis) + 1),
        "n_atracts": len(tracts), "atract_bp": sum(b - a + 1 for a, b in tracts),
        "atract_phasing_score": phasing,
        "atracts": ";".join(f"{a}-{b}" for a, b in tracts),
    }
    return rows, summary, atoms, xyz, pairs, seq


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", action="append", default=[], metavar="ID=PREFIX",
                    help="oligo id and the build prefix: <PREFIX>_cg.itp/.gro. Repeatable.")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--clean", action="store_true",
                    help="remove oligo models from a previous run that this "
                         "one does not name. Without this they are left in "
                         "place and the run is refused")
    ap.add_argument("--viewer-js", required=True,
                    help="vendored 3Dmol build (assets/3Dmol-3.0.0.min.js)")
    ap.add_argument("--viewer-sha256",
                    help="expected SHA-256 of --viewer-js; checked when given")
    ap.add_argument("--end-window", type=int, default=5,
                    help="segments averaged at each end for net_bend_deg")
    ap.add_argument("--rise-window", type=float, nargs=2, default=(3.0, 4.5),
                    metavar=("LO", "HI"), help="allowed median rise, angstrom")
    ap.add_argument("--atract-min", type=int, default=4,
                    help="shortest run of A.T base pairs counted as an A-tract")
    ap.add_argument("--helical-repeat", type=float, default=10.5,
                    help="bp per turn, for the A-tract phasing score")
    args = ap.parse_args()

    if not args.build:
        die("no --build given; nothing to analyse")
    if args.end_window < 1:
        die("--end-window must be >= 1")
    if args.atract_min < 2:
        die("--atract-min must be >= 2")
    if args.helical_repeat <= 0:
        die("--helical-repeat must be > 0")
    if args.rise_window[0] >= args.rise_window[1]:
        die("--rise-window must be LO < HI")

    viewer = Path(args.viewer_js)
    if not viewer.is_file():
        die(f"{viewer}: no such file (the vendored 3Dmol build)")
    digest = hashlib.sha256(viewer.read_bytes()).hexdigest()
    if args.viewer_sha256 and digest != args.viewer_sha256:
        die(f"{viewer}: SHA-256 {digest} does not match the expected "
            f"{args.viewer_sha256}; the viewer has been substituted")

    jobs = []
    for spec in args.build:
        if "=" not in spec:
            die(f"--build {spec!r} must be ID=PREFIX")
        sid, prefix = spec.split("=", 1)
        itp, gro = Path(f"{prefix}_cg.itp"), Path(f"{prefix}_cg.gro")
        for f in (itp, gro):
            if not f.is_file():
                die(f"{sid}: {f} does not exist")
        jobs.append((sid, itp, gro))
    if len({s for s, _, _ in jobs}) != len(jobs):
        die("the same oligo id was given more than once")

    results = []
    for sid, itp, gro in jobs:
        results.append((sid, *analyse(sid, itp, gro, args)))
        print(f"[dna_shape] {sid}: {results[-1][2]['length_bp']} bp, "
              f"net bend {results[-1][2]['net_bend_deg']:.1f} deg, "
              f"{results[-1][2]['n_atracts']} A-tract(s)")

    # One colour scale for the whole run, so oligos can be compared by eye.
    all_bend = np.concatenate([[r["bend_deg"] for r in res[1]] for res in results])
    all_k = np.concatenate([[r["k_axis"] for r in res[1]] for res in results])
    scales = {
        "bend_deg": (0.0, float(np.nanmax(all_bend))),
        "k_axis": (float(np.nanmin(all_k)), float(np.nanmax(all_k))),
    }

    out = Path(args.out_dir)
    (out / "oligos").mkdir(parents=True, exist_ok=True)
    # Colour scales are shared across the run, so a model left from an earlier
    # run was scaled against a different range and cannot be compared with
    # these - and the gallery links only what the summary names, so it would
    # be unreachable except by browsing the directory.
    handle_orphans(
        out / "oligos", ["*_shape.pdb", "*_shape.html"],
        {f"{sid}_shape.{ext}" for sid, *_ in results for ext in ("pdb", "html")},
        "oligo model(s)", args.clean,
        "Their colour scales came from a different run, so they are not "
        "comparable with these.")
    shutil.copyfile(viewer, out / viewer.name)

    rows_all, summaries = [], []
    for sid, rows, summary, atoms, xyz, pairs, seq in results:
        per_bp = {"bend_deg": [r["bend_deg"] for r in rows],
                  "k_axis": [r["k_axis"] for r in rows]}
        pdb = out / "oligos" / f"{sid}_shape.pdb"
        write_pdb(pdb, atoms, xyz, per_bp, pairs, scales)
        write_oligo_html(out / "oligos" / f"{sid}_shape.html", sid,
                         pdb.read_text(), rows, scales,
                         f"../{viewer.name}", seq)
        rows_all += rows
        summaries.append(summary)

    cols = ["sequence_id", "bp_index", "base_pair", "step_bases", "bend_deg",
            "bend_azimuth_deg", "rise_a", "k_axis", "k_base"]
    with (out / "dna_shape_per_bp.tsv").open("w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows_all:
            fh.write("\t".join("" if isinstance(r[c], float) and not np.isfinite(r[c])
                               else (f"{r[c]:.4g}" if isinstance(r[c], float) else str(r[c]))
                               for c in cols) + "\n")
    scols = list(summaries[0])
    with (out / "dna_shape_summary.tsv").open("w") as fh:
        fh.write("\t".join(scols) + "\n")
        for s in summaries:
            fh.write("\t".join("" if isinstance(s[c], float) and not np.isfinite(s[c])
                               else (f"{s[c]:.4g}" if isinstance(s[c], float) else str(s[c]))
                               for c in scols) + "\n")
    (out / "dna_shape_versions.yml").write_text(
        "dna_shape:\n"
        f"    python: \"{sys.version.split()[0]}\"\n"
        f"    numpy: \"{np.__version__}\"\n"
        f"    viewer: \"{viewer.name}\"\n"
        f"    viewer_sha256: \"{digest}\"\n"
        f"    end_window: {args.end_window}\n"
        f"    rise_window: [{args.rise_window[0]}, {args.rise_window[1]}]\n"
        f"    atract_min: {args.atract_min}\n"
        f"    helical_repeat: {args.helical_repeat}\n"
        f"    bend_scale: [{scales['bend_deg'][0]:.4g}, {scales['bend_deg'][1]:.4g}]\n"
        f"    k_axis_scale: [{scales['k_axis'][0]:.4g}, {scales['k_axis'][1]:.4g}]\n"
        f"    n_oligos: {len(results)}\n")
    print(f"[dna_shape] wrote {len(results)} oligo(s) to {out}")
    json.dump({"scales": scales, "n_oligos": len(results)},
              (out / ".dna_shape_scales.json").open("w"))


if __name__ == "__main__":
    main()
