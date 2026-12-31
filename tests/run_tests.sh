#!/bin/bash
# End-to-end test of the visualisation branch on synthetic fixtures.
# Runs the bin/ scripts directly: it does NOT exercise Nextflow, Slurm or
# Singularity. Those are cluster-side and untested from here.
set -euo pipefail
cd "$(dirname "$0")/.."

rm -rf tests/fixtures tests/out
mkdir -p tests/fixtures tests/out/figs tests/out/report/figures

python3 bin/make_synthetic.py --outdir tests/fixtures

python3 bin/call_sites.py \
    --occupancy tests/fixtures/occupancy.tsv \
    --null-occupancy tests/fixtures/null_occupancy.tsv \
    --null-percentile 90 --dwell-min 0.05 --bootstrap-n 2000 --seed 20261120 \
    --replicate-min "" \
    --out-sites tests/out/sites.tsv --out-profile tests/out/profile.tsv \
    --out-tiers tests/out/tiers.tsv --out-summary tests/out/summary.json

# Fixture-only: rekey synthetic poses onto the called site ids, matched by
echo
echo "--- build_panel: coordinate convention is DETECTED, and refused when unclear ---"
python3 tests/make_coord_fixtures.py

for conv in 1closed 0half; do
    if [ "$conv" = 1closed ]; then want=1-closed; else want=0-half-open; fi
    got=$(python3 bin/build_panel.py --fasta tests/out/coords_$conv.fa \
            --out-fasta tests/out/coords_$conv.built.fa \
            --out-metadata tests/out/coords_$conv.tsv \
            --out-summary tests/out/coords_$conv.json \
          | sed -n 's/.*detected as \([^ ]*\) .*/\1/p')
    if [ "$got" != "$want" ]; then
        echo "FAIL: $conv detected as '$got', expected '$want'"; exit 1
    fi
    python3 tests/check_coord_detection.py "$conv"
done

for bad in mixed neither; do
    if python3 bin/build_panel.py --fasta tests/out/coords_$bad.fa \
        --out-fasta /dev/null --out-metadata /dev/null \
        --out-summary /dev/null >/dev/null 2>&1; then
        echo "FAIL: a '$bad' file was accepted; detection must refuse it"; exit 1
    fi
done
echo "  OK mixed and fits-neither files are both refused"

echo
echo "--- pixi.toml matches the code's imports ---"
python3 tests/check_environment.py

echo
echo "--- container build script, and recipe sizes ---"
# pytest collections, unlike the rest of this suite, because they drive shell
# scripts against fakes on PATH:
#   test_build_containers  - the build script against a fake `wave`, so it
#                            touches no registry and no real
#                            docs/containers.tsv; its last test asserts every
#                            recipe pins the pixi files as they are now.
#   test_recipe_size       - recipe size limits.
#   test_run_gated_campaign - the launcher against a fake `nextflow` and fake
#                            check scripts. Its point is that a failed gate
#                            must stop before the campaign is submitted, which
#                            no amount of reading the script confirms.
if command -v pytest >/dev/null 2>&1; then
    pytest -q tests/test_build_containers.py tests/test_recipe_size.py \
           tests/test_run_gated_campaign.py
else
    echo "FAIL: pytest not found. Run inside the pixi environment:" \
         "pixi run test (or pixi install first)"
    exit 1
fi

echo
echo "--- prepare_structures: find crystallisation mutations by ALIGNMENT ---"
# The fixture carries K186N and L195R relative to its reference. No mutation
# table is given to the script; it must recover both from the alignment, and
# must refuse a reference that is the wrong protein.
python3 tests/make_structure_fixture.py
python3 bin/prepare_structures.py --samplesheet tests/fixtures/structures.tsv \
    --reference tests/fixtures/structure_reference.fasta --out-dir tests/out/struct
python3 - <<'PYCHK'
import sys
import gemmi
import pandas as pd
rv = pd.read_csv("tests/out/struct/wt_reversions.tsv", sep="\t")
got = {(int(r.auth_seq), r["from"], r["to"]) for _, r in rv.iterrows()}
want = {(186, "ASN(N)", "LYS(K)"), (195, "ARG(R)", "LEU(L)")}
if got != want:
    sys.exit(f"FAIL: reversions {sorted(got)} != {sorted(want)}")
st = gemmi.read_structure("tests/out/struct/structures/FIXWT.wt.cif")
for res in st[0]["A"]:
    if res.seqid.num in (186, 195):
        names = sorted(a.name for a in res)
        if names != ["C", "CA", "CB", "N", "O"]:
            sys.exit(f"FAIL: residue {res.seqid.num} kept {names}; strip policy "
                     "must leave only backbone + CB so no contact is derived "
                     "from a sidechain the wild-type residue lacks")
print("  OK K186->LYS, L195->LEU, sidechains stripped to backbone+CB")
PYCHK

echo "--- prepare_structures: duplicate chain names must not delete the protein ---"
# gemmi splits one mmCIF auth chain into polymer/het/water Chain objects that
# share a name, so a real entry yields two chains called "A". remove_chain()
# deletes the first match by name, which deleted the protein.
python3 tests/check_dupchain.py

echo "--- prepare_structures: the wrong reference must FAIL, not revert blindly ---"
printf '>unrelated\nMKTVRQERLKSIVRILERSKEPVSGAQLAEELSVSRQVIVQDIAYLRSLGYNIVATPRGYVLAGG\n' \
    > tests/out/wrong_reference.fasta
if python3 bin/prepare_structures.py --samplesheet tests/fixtures/structures.tsv \
    --reference tests/out/wrong_reference.fasta --out-dir tests/out/struct_wrong 2>/dev/null; then
    echo "FAIL: an unrelated reference sequence was accepted"; exit 1
fi
echo "  OK rejected"

echo
echo "--- prepare_sequences: one record per oligo FASTA for --oligos ---"
# build_dna.jl concatenates every record in the file it is given, so a
# multi-record FASTA would become one duplex of all oligos end to end. The
# pipeline's --oligos sheet therefore names one file per oligo.
mkdir -p tests/out/seq
python3 - <<'PYF'
import random
random.seed(7)
seqs = {"rank1": "".join(random.choice("ACGT") for _ in range(60)),
        "rank2": "".join(random.choice("ACGT") for _ in range(72))}
with open("tests/out/seq/panel.fasta", "w") as fh:
    for k, v in seqs.items():
        fh.write(f">{k}\n{v[:40]}\n{v[40:]}\n")      # wrapped on purpose
with open("tests/out/seq/expected.tsv", "w") as fh:
    for k, v in seqs.items():
        fh.write(f"{k}\t{v}\n")
PYF
printf 'sequence_id\tlineage_id\trole\nrank1\trank1\twt\nrank2\trank2\twt\n' \
    > tests/out/seq/metadata.tsv
python3 bin/prepare_sequences.py --fasta tests/out/seq/panel.fasta \
    --metadata tests/out/seq/metadata.tsv \
    --out-samplesheet tests/out/seq/sequences.tsv \
    --out-lineages tests/out/seq/lineages.tsv \
    --out-summary tests/out/seq/summary.json \
    --out-oligos tests/out/seq/oligos.tsv --out-fasta-dir tests/out/seq/fa
python3 - <<'PYC'
import csv, os, sys
rows = list(csv.DictReader(open("tests/out/seq/oligos.tsv"), delimiter="\t"))
exp = dict(l.rstrip("\n").split("\t") for l in open("tests/out/seq/expected.tsv"))
assert [r["sequence_id"] for r in rows] == ["rank1", "rank2"], rows
for r in rows:
    assert os.path.isabs(r["fasta"]), f"relative path {r['fasta']}"
    lines = open(r["fasta"]).read().split("\n")
    assert lines[-1] == "" and lines.count("") == 1, f"blank line in {r['fasta']}"
    body = lines[:-1]
    assert len([l for l in body if l.startswith(">")]) == 1, body
    assert body[1] == exp[r["sequence_id"]], "sequence differs from input"
print("prepare_sequences: one record per file, single line, absolute paths, "
      "sequences unchanged")
PYC
if python3 bin/prepare_sequences.py --fasta tests/out/seq/panel.fasta \
        --metadata tests/out/seq/metadata.tsv \
        --out-samplesheet /dev/null --out-lineages /dev/null \
        --out-summary /dev/null --out-oligos tests/out/seq/x.tsv \
        >/dev/null 2>&1; then
    echo "FAIL: --out-oligos without --out-fasta-dir was accepted"; exit 1
fi
sed 's/^rank2/rank 2/' tests/out/seq/metadata.tsv > tests/out/seq/meta_bad.tsv
sed 's/^>rank2/>rank 2/' tests/out/seq/panel.fasta > tests/out/seq/panel_bad.fasta
if python3 bin/prepare_sequences.py --fasta tests/out/seq/panel_bad.fasta \
        --metadata tests/out/seq/meta_bad.tsv \
        --out-samplesheet /dev/null --out-lineages /dev/null \
        --out-summary /dev/null --out-oligos tests/out/seq/x.tsv \
        --out-fasta-dir tests/out/seq/fa_bad >/dev/null 2>&1; then
    echo "FAIL: a sequence_id unsafe as a file name was accepted"; exit 1
fi

echo "--- enumerate_arms: commented and shifted structures rows ---"
# A '#' row in structures.tsv used to arrive as a structure literally named
# "#S9", whose jobs then vanished at the join with prepared_structures. A row
# with one extra tab would shift every column right.
printf 'structure_id\tpdb_id\n#S9\tOLD\nS1\tX\n' > tests/out/arm_structures_c.tsv
printf 'name\nrank1\n' > tests/out/arm_panel1.tsv
python3 bin/enumerate_arms.py --panel tests/out/arm_panel1.tsv \
    --structures tests/out/arm_structures_c.tsv --partners TFAM \
    --replicates 1 --shuffles 1 --null-replicates 1 \
    --out-jobs tests/out/jobs_c.tsv --out-arms tests/out/arms_c.tsv \
    --out-summary tests/out/arms_c.json > /dev/null
if grep -q '#S9' tests/out/jobs_c.tsv; then
    echo "FAIL: a commented structures row became a structure"; exit 1
fi
printf 'structure_id\tpdb_id\nS1\tX\t\n' > tests/out/arm_structures_t.tsv
if python3 bin/enumerate_arms.py --panel tests/out/arm_panel1.tsv \
        --structures tests/out/arm_structures_t.tsv --partners TFAM \
        --replicates 1 --shuffles 1 --null-replicates 1 \
        --out-jobs tests/out/jobs_t.tsv --out-arms tests/out/arms_t.tsv \
        --out-summary tests/out/arms_t.json > /dev/null 2>&1; then
    echo "FAIL: a structures row with an extra tab was accepted"; exit 1
fi
cmp -s bin/strict_tsv.py rosetta_gaps/bin/strict_tsv.py \
    || { echo "FAIL: the two copies of strict_tsv.py differ"; exit 1; }
echo "enumerate_arms: commented row skipped, stray tab refused"

echo "--- setup steps: stale outputs refused, --clean removes them ---"
# A step that names its outputs after its inputs leaves orphans when the input
# list changes: on 2026-12-15 work/struct held two .wt.cif files from a sheet
# that no longer listed them, and they read as extra structures. Nothing
# overwrites or reads them, so only a guard catches it.
rm -rf tests/out/clean && mkdir -p tests/out/clean
check_clean() {   # name, orphan path(s) to plant, then -- then the command
    local name="$1"; shift
    local orphans=""
    while [ "$1" != "--" ]; do orphans="$orphans $1"; shift; done
    shift
    # shellcheck disable=SC2086  # deliberate word split
    for o in $orphans; do mkdir -p "$(dirname "$o")"; : > "$o"; done
    if "$@" > tests/out/clean/$name.refuse.log 2>&1; then
        echo "FAIL: $name accepted a stale output"; exit 1
    fi
    for o in $orphans; do
        grep -q "$(basename "$o")" tests/out/clean/$name.refuse.log \
            || { echo "FAIL: $name did not name the stale $(basename "$o")"; exit 1; }
        [ -e "$o" ] || { echo "FAIL: $name removed $o without --clean"; exit 1; }
    done
    "$@" --clean > tests/out/clean/$name.clean.log 2>&1 \
        || { echo "FAIL: $name --clean failed"; cat tests/out/clean/$name.clean.log; exit 1; }
    for o in $orphans; do
        [ -e "$o" ] && { echo "FAIL: $name --clean left $o"; exit 1; }
    done
    grep -q "^\[clean\] removed" tests/out/clean/$name.clean.log \
        || { echo "FAIL: $name --clean did not report what it removed"; exit 1; }
    # An unchanged rerun must NOT need --clean: this run's own files are
    # overwritten, so demanding it would make the guard a nuisance.
    "$@" > tests/out/clean/$name.rerun.log 2>&1 \
        || { echo "FAIL: $name refused an unchanged rerun"; cat tests/out/clean/$name.rerun.log; exit 1; }
    echo "  OK $name"
}

check_clean prepare_structures tests/out/clean/struct/structures/ghost.wt.cif -- \
    python3 bin/prepare_structures.py --samplesheet tests/fixtures/structures.tsv \
    --reference tests/fixtures/structure_reference.fasta --out-dir tests/out/clean/struct

check_clean prepare_sequences tests/out/clean/fa/ghost.fa -- \
    python3 bin/prepare_sequences.py --fasta tests/out/seq/panel.fasta \
    --metadata tests/out/seq/metadata.tsv \
    --out-samplesheet tests/out/clean/s.tsv --out-lineages tests/out/clean/l.tsv \
    --out-summary tests/out/clean/s.json --out-fasta-dir tests/out/clean/fa \
    --out-oligos tests/out/clean/o.tsv

printf 'motif_id\tconsensus\nTESTM\tWGATAR\n' > tests/out/clean/iupac.tsv
check_clean convert_motifs tests/out/clean/pfm/ghost.pfm -- \
    python3 bin/convert_motifs.py --iupac tests/out/clean/iupac.tsv \
    --outdir tests/out/clean/pfm --out-manifest tests/out/clean/m.json

# An unrelated file a person parked in the directory must survive untouched.
mkdir -p tests/out/clean/pfm && echo "notes" > tests/out/clean/pfm/README.txt
python3 bin/convert_motifs.py --iupac tests/out/clean/iupac.tsv \
    --outdir tests/out/clean/pfm --out-manifest tests/out/clean/m.json --clean > /dev/null 2>&1
[ -f tests/out/clean/pfm/README.txt ] \
    || { echo "FAIL: --clean removed a file the step does not write"; exit 1; }
echo "  OK a non-output file in the directory is left alone"
echo "setup steps: stale outputs refused and cleared in 3 steps"

echo "--- dna_shape: recovers a known geometry; A-tracts; viewer renders ---"
rm -rf tests/out/shape && mkdir -p tests/out/shape
# Fixtures with a geometry we chose, so the maths is checked against an
# analytic answer and not only against another build of the same tool.
python3 tests/make_dna_shape_fixture.py --bend-per-bp 0 \
    --out-prefix tests/out/shape/straight > /dev/null
python3 tests/make_dna_shape_fixture.py --bend-per-bp 5 \
    --out-prefix tests/out/shape/bent5 > /dev/null
# Phased A-tracts vs the same bases unphased: the sequences differ only in
# arrangement, so a curvature measure that cannot tell them apart is useless.
python3 tests/make_dna_shape_fixture.py --bend-per-bp 0 \
    --seq AAAAACGCGCAAAAACGCGCAAAAACGCGCAAAAACGCGC \
    --out-prefix tests/out/shape/phased > /dev/null
python3 tests/make_dna_shape_fixture.py --bend-per-bp 0 \
    --seq ACGAACAGCACAAACGCAGCAAACGACAGCAAACGCAGCA \
    --out-prefix tests/out/shape/scattered > /dev/null
python3 bin/dna_shape.py \
    --build straight=tests/out/shape/straight --build bent5=tests/out/shape/bent5 \
    --build phased=tests/out/shape/phased --build scattered=tests/out/shape/scattered \
    --out-dir tests/out/shape/out --viewer-js assets/3Dmol-3.0.0.min.js \
    --viewer-sha256 "$(cut -d' ' -f1 assets/3Dmol-3.0.0.min.js.sha256)" > /dev/null
python3 - <<'PYCHK'
import csv
import math
S = {r["sequence_id"]: r for r in
     csv.DictReader(open("tests/out/shape/out/dna_shape_summary.tsv"), delimiter="\t")}
P = list(csv.DictReader(open("tests/out/shape/out/dna_shape_per_bp.tsv"), delimiter="\t"))

# A straight duplex must read as straight, not nearly straight.
assert float(S["straight"]["net_bend_deg"]) == 0.0, S["straight"]["net_bend_deg"]
assert all(float(r["bend_deg"]) == 0.0 for r in P
           if r["sequence_id"] == "straight" and r["bend_deg"]), "straight bent"

# 5 deg/bp: net is 5 x the steps between the smoothed end tangents (32 bp,
# end window 5 -> 26 steps). Per-bp bend is graded at +/-0.23 deg by the
# .gro's 0.01 A coordinates, so the MEAN is the thing to test, not each value.
assert abs(float(S["bent5"]["net_bend_deg"]) - 130.0) < 0.5, S["bent5"]["net_bend_deg"]
b5 = [float(r["bend_deg"]) for r in P if r["sequence_id"] == "bent5" and r["bend_deg"]]
assert abs(sum(b5) / len(b5) - 5.0) < 0.05, sum(b5) / len(b5)
assert max(abs(x - 5.0) for x in b5) < 0.35, max(abs(x - 5.0) for x in b5)
assert abs(float(S["bent5"]["median_rise_a"]) - 3.4) < 0.02

# Stiffness comes from the topology, so it must be exactly what was written.
assert float(S["bent5"]["mean_k_axis"]) == 500.0, S["bent5"]["mean_k_axis"]

# A-tracts: 4 phased tracts vs none scattered, and the score needs >= 2.
assert int(S["phased"]["n_atracts"]) == 4, S["phased"]["atracts"]
ph = float(S["phased"]["atract_phasing_score"])
assert ph > 0.9, ph                      # spaced 10 bp against a 10.5 repeat
assert int(S["scattered"]["n_atracts"]) == 0, S["scattered"]["atracts"]
assert S["scattered"]["atract_phasing_score"] == "", "score without tracts"
PYCHK
# TpA breaks an A-tract: AAAATAAAA is two tracts, not one run of nine.
python3 - <<'PYCHK'
import importlib.util
import sys
# Loading the script as a module skips what a normal `python3 bin/x.py` does:
# put the script's own directory on sys.path. Its sibling imports need it.
sys.path.insert(0, "bin")
spec = importlib.util.spec_from_file_location("ds", "bin/dna_shape.py")
ds = importlib.util.module_from_spec(spec); spec.loader.exec_module(ds)
assert ds.a_tracts("GGAAAATAAAAGG", 4, 10.5)[0] == [(3, 7), (8, 11)], \
    ds.a_tracts("GGAAAATAAAAGG", 4, 10.5)[0]
assert ds.a_tracts("GGAAAAGG", 4, 10.5)[0] == [(3, 6)]
assert ds.a_tracts("GGAAAGG", 4, 10.5)[0] == []          # three is too short
import math
assert math.isnan(ds.a_tracts("GGAAAAGG", 4, 10.5)[1])   # one tract: no score
PYCHK
# A .gro from a different sequence than the .itp must fail, not mis-report.
if python3 bin/dna_shape.py --build x=tests/out/shape/straight \
        --out-dir tests/out/shape/x --viewer-js assets/3Dmol-3.0.0.min.js \
        --rise-window 9 10 > /dev/null 2>&1; then
    echo "FAIL: an impossible rise window was accepted"; exit 1
fi
if python3 bin/dna_shape.py --build x=tests/out/shape/straight \
        --out-dir tests/out/shape/x --viewer-js assets/3Dmol-3.0.0.min.js \
        --viewer-sha256 0000000000000000000000000000000000000000000000000000000000000000 \
        > /dev/null 2>&1; then
    echo "FAIL: a substituted viewer file was accepted"; exit 1
fi
python3 bin/dna_shape_gallery.py --summary tests/out/shape/out/dna_shape_summary.tsv \
    --out tests/out/shape/out/dna_shape_index.html > /dev/null
# The page is the deliverable and it fails silently: if a 3Dmol upgrade breaks
# an API the viewer throws, yet the title, legend and table all still render.
# So load it in a real browser and count coloured pixels. Skips if no browser.
python3 tests/check_dna_shape_html.py --html tests/out/shape/out/oligos/bent5_shape.html \
    --min-rows 32
echo "dna_shape: straight=0, 5deg/bp recovered, A-tracts and TpA split, 2 refusals"

echo "--- place_protein: seeded, separated, rigid starts; box check ---"
# The first real atdyn run started with protein and DNA overlapping (CG_EXV
# 265,394 at step 0) and segfaulted. The fixture overlaps the same way.
mkdir -p tests/out/place
python3 tests/make_placement_fixture.py --box 550 \
    --out-gro tests/out/place/sys.gro --out-map tests/out/place/map.tsv
place() {  # seed, tag
    python3 bin/place_protein.py --gro tests/out/place/sys.gro \
        --bead-map tests/out/place/map.tsv --box-angstrom 550 --min-gap 52 \
        --seed "$1" --out "tests/out/place/start_$2.gro" \
        --report "tests/out/place/rep_$2.tsv" > /dev/null
}
place 11 11; place 11 11b; place 12 12
python3 - <<'PYCHK'
import csv
import numpy as np
def rd(p):
    L = open(p).read().splitlines(); n = int(L[1])
    return np.array([[float(v) for v in l[20:].split()[:3]] for l in L[2:2 + n]]) * 10
role = np.array([r["role"] for r in csv.DictReader(open("tests/out/place/map.tsv"), delimiter="\t")])
a, b = rd("tests/out/place/sys.gro"), rd("tests/out/place/start_11.gro")
for r in ("dna", "protein"):
    da = np.linalg.norm(a[role == r][:, None] - a[role == r][None], axis=-1)
    db = np.linalg.norm(b[role == r][:, None] - b[role == r][None], axis=-1)
    assert np.abs(da - db).max() < 0.02, f"{r} not moved rigidly"
P, D, L = b[role == "protein"], b[role == "dna"], 550.0
d = P[:, None] - D[None]; d -= L * np.round(d / L)
gap = np.linalg.norm(d, axis=-1).min()
assert gap >= 52, f"start gap {gap:.1f} A < 52 A"
assert np.allclose(D.mean(0), L / 2, atol=0.01), "DNA not centred"
assert ((P >= 0) & (P <= L)).all(), "protein not inside the box"
rep = list(csv.DictReader(open("tests/out/place/rep_11.tsv"), delimiter="\t"))[0]
assert abs(float(rep["min_gap_angstrom"]) - gap) < 0.05, "report disagrees with the file"
same = open("tests/out/place/start_11.gro").read() == open("tests/out/place/start_11b.gro").read()
diff = open("tests/out/place/start_11.gro").read() != open("tests/out/place/start_12.gro").read()
assert same, "the same seed gave a different start"
assert diff, "different seeds gave the same start"
PYCHK
# A 450 A rod in a 480 A box comes within 30 A of its own copy: refuse.
python3 tests/make_placement_fixture.py --box 480 --dna-beads 137 \
    --out-gro tests/out/place/long.gro --out-map tests/out/place/long.tsv
if python3 bin/place_protein.py --check-only --gro tests/out/place/long.gro \
        --bead-map tests/out/place/long.tsv --box-angstrom 480 --min-gap 52 \
        > /dev/null 2>&1; then
    echo "FAIL: a box shorter than the DNA plus the gap was accepted"; exit 1
fi
python3 bin/place_protein.py --check-only --gro tests/out/place/sys.gro \
    --bead-map tests/out/place/map.tsv --box-angstrom 550 --min-gap 52 > /dev/null
if python3 bin/place_protein.py --check-only --gro tests/out/place/sys.gro \
        --bead-map tests/out/place/map.tsv --box-angstrom 300 --min-gap 52 \
        > /dev/null 2>&1; then
    echo "FAIL: a .gro box line disagreeing with --box-angstrom was accepted"; exit 1
fi
head -n 50 tests/out/place/map.tsv > tests/out/place/short_map.tsv
if python3 bin/place_protein.py --check-only --gro tests/out/place/sys.gro \
        --bead-map tests/out/place/short_map.tsv --box-angstrom 550 --min-gap 52 \
        > /dev/null 2>&1; then
    echo "FAIL: a bead map not covering every bead was accepted"; exit 1
fi
echo "place_protein: gap >= 52 A under PBC, rigid, seeded; 3 refusals"

echo "--- place_protein: shell start (--max-gap) ---"
# The first pilot started cGAS anywhere in the box, so 82% of replicates never
# touched the DNA. --max-gap confines the start to a shell. These tests check
# that the shell is actually enforced, that it is not vacuously satisfied (the
# unconfined draw must produce starts beyond it), and that the bounds are sane.
shell_place() {  # seed, tag
    python3 bin/place_protein.py --gro tests/out/place/sys.gro \
        --bead-map tests/out/place/map.tsv --box-angstrom 550 \
        --min-gap 52 --max-gap 80 \
        --seed "$1" --out "tests/out/place/shell_$2.gro" \
        --report "tests/out/place/shellrep_$2.tsv" > /dev/null
}
for s in 21 22 23 24 25 26 27 28; do shell_place "$s" "$s"; done
shell_place 21 21b
# Unconfined starts, for the contrast below.
for s in 21 22 23 24 25 26 27 28; do
    python3 bin/place_protein.py --gro tests/out/place/sys.gro \
        --bead-map tests/out/place/map.tsv --box-angstrom 550 --min-gap 52 \
        --seed "$s" --out "tests/out/place/free_$s.gro" \
        --report "tests/out/place/freerep_$s.tsv" > /dev/null
done
python3 - <<'PYCHK'
import csv, glob
import numpy as np
L = 550.0
role = np.array([r["role"] for r in csv.DictReader(open("tests/out/place/map.tsv"), delimiter="\t")])

def rd(p):
    lines = open(p).read().splitlines(); n = int(lines[1])
    return np.array([[float(v) for v in l[20:].split()[:3]] for l in lines[2:2 + n]]) * 10

def pbc_gap(path):
    """Independently measured minimum-image protein-DNA gap."""
    x = rd(path)
    d = x[role == "protein"][:, None] - x[role == "dna"][None]
    d -= L * np.round(d / L)
    return np.linalg.norm(d, axis=-1).min()

seeds = [21, 22, 23, 24, 25, 26, 27, 28]
shell = {s: pbc_gap(f"tests/out/place/shell_{s}.gro") for s in seeds}
free = {s: pbc_gap(f"tests/out/place/free_{s}.gro") for s in seeds}
for s, g in shell.items():
    assert 52 <= g <= 80, f"seed {s}: shell start gap {g:.1f} A outside 52-80 A"
# The shell must not be vacuous: the same seeds, drawn without --max-gap, must
# put at least one start beyond the shell. Otherwise this test would pass even
# if --max-gap were silently ignored.
assert max(free.values()) > 80, (
    "unconfined starts never exceeded 80 A, so the shell test proves nothing; "
    f"max free gap {max(free.values()):.1f} A")
# The report must agree with the coordinates, and record the shell.
for s in seeds:
    r = list(csv.DictReader(open(f"tests/out/place/shellrep_{s}.tsv"), delimiter="\t"))[0]
    assert abs(float(r["min_gap_angstrom"]) - shell[s]) < 0.05, \
        f"seed {s}: report disagrees with the placed file"
    assert r["max_gap_angstrom"] == "80", \
        f"seed {s}: max_gap_angstrom is {r['max_gap_angstrom']!r}, expected '80'"
# Unset leaves the column empty rather than dropping it.
r = list(csv.DictReader(open("tests/out/place/freerep_21.tsv"), delimiter="\t"))[0]
assert r["max_gap_angstrom"] == "", \
    f"no --max-gap should leave max_gap_angstrom empty, got {r['max_gap_angstrom']!r}"
# Rigid body and determinism hold on the shell path too.
a, b = rd("tests/out/place/sys.gro"), rd("tests/out/place/shell_21.gro")
for role_name in ("dna", "protein"):
    da = np.linalg.norm(a[role == role_name][:, None] - a[role == role_name][None], axis=-1)
    db = np.linalg.norm(b[role == role_name][:, None] - b[role == role_name][None], axis=-1)
    assert np.abs(da - db).max() < 0.02, f"{role_name} not moved rigidly on the shell path"
assert open("tests/out/place/shell_21.gro").read() == \
       open("tests/out/place/shell_21b.gro").read(), \
    "the same seed gave a different shell start"
print(f"  shell gaps {min(shell.values()):.0f}-{max(shell.values()):.0f} A; "
      f"unconfined {min(free.values()):.0f}-{max(free.values()):.0f} A")
PYCHK
# Check mode must report the shell and a non-zero acceptance rate.
python3 bin/place_protein.py --check-only --gro tests/out/place/sys.gro \
    --bead-map tests/out/place/map.tsv --box-angstrom 550 --min-gap 52 \
    --max-gap 80 2>/dev/null | grep -q "52-80 A shell" || {
    echo "FAIL: check mode did not report the shell"; exit 1; }
# An empty shell, and one wider than half the box, are refused.
if python3 bin/place_protein.py --gro tests/out/place/sys.gro \
        --bead-map tests/out/place/map.tsv --box-angstrom 550 --min-gap 52 \
        --max-gap 52 --seed 1 --out /dev/null --report /dev/null \
        > /dev/null 2>&1; then
    echo "FAIL: --max-gap equal to --min-gap was accepted"; exit 1
fi
if python3 bin/place_protein.py --gro tests/out/place/sys.gro \
        --bead-map tests/out/place/map.tsv --box-angstrom 550 --min-gap 52 \
        --max-gap 300 --seed 1 --out /dev/null --report /dev/null \
        > /dev/null 2>&1; then
    echo "FAIL: --max-gap beyond half the box was accepted"; exit 1
fi
echo "place_protein: shell start enforced, recorded, seeded; 2 refusals"

echo "--- check_placement: the smoke-test gate ---"
# Before another campaign, a short run must prove the starts landed on the
# shell. This is that gate, so it has to fail on each way the run can be wrong.
rm -rf tests/out/placechk && mkdir -p tests/out/placechk/run tests/out/placechk/occ
i=0
for s in 21 22 23 24 25 26 27 28; do
    cp "tests/out/place/shellrep_$s.tsv" \
       "tests/out/placechk/run/seqA_baseline_rep${i}_placement.tsv"
    bound=$([ $((i % 3)) -eq 0 ] && echo false || echo true)
    printf '{"sequence_id": "seqA", "arm": "baseline", "replicate": %d, "no_binding_events": %s, "any_contact_frac": 0.1, "frames_with_binding_frac": 0.1}\n' \
        "$i" "$bound" > "tests/out/placechk/occ/seqA_baseline_rep${i}_occupancy_summary.json"
    i=$((i + 1))
done
python3 bin/check_placement.py --placement-dir tests/out/placechk/run \
    --occ-dir tests/out/placechk/occ --expect-min 52 --expect-max 80 > /dev/null
# An empty directory is a failure, not an empty result.
mkdir -p tests/out/placechk/none
if python3 bin/check_placement.py --placement-dir tests/out/placechk/none \
        > /dev/null 2>&1; then
    echo "FAIL: an empty placement directory was accepted"; exit 1
fi
# A run whose shell was silently unset must be caught by --expect-max.
cp tests/out/place/freerep_21.tsv \
   tests/out/placechk/run/seqA_baseline_rep99_placement.tsv
if python3 bin/check_placement.py --placement-dir tests/out/placechk/run \
        --expect-min 52 --expect-max 80 > /dev/null 2>&1; then
    echo "FAIL: a replicate with no shell passed --expect-max 80"; exit 1
fi
rm tests/out/placechk/run/seqA_baseline_rep99_placement.tsv
# A record whose realised gap contradicts its own window must be caught even
# without --expect-*, because then the record cannot be trusted as provenance.
awk 'BEGIN{FS=OFS="\t"} NR==1{print; next} {$10 = 250.0; print}' \
    tests/out/placechk/run/seqA_baseline_rep0_placement.tsv \
    > tests/out/placechk/run/doctored && \
    mv tests/out/placechk/run/doctored \
       tests/out/placechk/run/seqA_baseline_rep0_placement.tsv
if python3 bin/check_placement.py --placement-dir tests/out/placechk/run \
        > /dev/null 2>&1; then
    echo "FAIL: a start outside its own recorded shell was accepted"; exit 1
fi
echo "check_placement: window, shell and bound rate checked; 3 refusals"

echo "--- check_run_health: the faults that leave plausible output ---"
# The first pilot exited zero on every one of 2,124 tasks and still could not
# answer its question. These are the failures that look fine: a melted duplex,
# a protein bridging periodic copies, binding that starts inside the discarded
# equilibration window, and bookkeeping that shrinks n without an error. Each
# fixture mode plants exactly one, so a mode that is NOT caught is a real gap.
rm -rf tests/out/runhealth && mkdir -p tests/out/runhealth
rh_check() {  # mode, box, expected exit
    python3 tests/make_run_health_fixture.py --outdir "tests/out/runhealth/$1" \
        --mode "$1" --box "$2" --replicates 3 --frames 40 > /dev/null
    local box="$2"
    [ "$1" = self_image ] && box=230.6
    set +e
    python3 bin/check_run_health.py \
        --run-dir "tests/out/runhealth/$1/genesis_cg_run" \
        --occ-dir "tests/out/runhealth/$1/extract_occupancy" \
        --bead-map "tests/out/runhealth/$1/bead_map.tsv" \
        --box-angstrom "$box" --cutoff-ele 52 --contact-cutoff 12 \
        --nsteps 400000 --crdout-period 10000 \
        --out "tests/out/runhealth/$1/per_replicate.tsv" \
        > "tests/out/runhealth/$1/report.txt" 2>&1
    local got=$?
    set -e
    if [ "$got" -ne "$3" ]; then
        echo "FAIL: check_run_health on '$1' exited $got, expected $3"
        cat "tests/out/runhealth/$1/report.txt"
        exit 1
    fi
}
# A clean run must pass, or every failure below proves nothing.
rh_check healthy 260 0
# Physics faults, each over its threshold.
rh_check melting 260 1
rh_check bridging 260 1
rh_check self_image 260 1
# Bookkeeping faults.
rh_check truncated 260 1
rh_check dup_seed 260 1
rh_check dup_start 260 1
rh_check no_traj 260 1
# Binding before the equilibration cut is a FINDING, not a failure: the run is
# sound, the observable has shifted. It must be reported and must not fail.
rh_check already_bound 260 0
grep -q "before the equilibration cut" \
    tests/out/runhealth/already_bound/report.txt || {
    echo "FAIL: binding before the equilibration cut was not reported"; exit 1; }
python3 - <<'PYCHK'
h = open("tests/out/runhealth/healthy/report.txt").read()
m = open("tests/out/runhealth/melting/report.txt").read()
a = open("tests/out/runhealth/already_bound/report.txt").read()
# The healthy run must reach contact, or check 3 is untested by it.
assert "reached contact at all (from frame 0): 3/3" in h, \
    "healthy fixture never made contact; check 3 is not being exercised"
assert "already in contact at the first ANALYSED frame: 0/3" in h, h
assert "already in contact at the first ANALYSED frame: 3/3" in a, a
# Melting must separate interior from terminal: the fixture leaves the
# outermost two pairs at each end intact, so a check that lumped them together
# would not show 100% / 0%.
assert "interior pairs broken in the final frame: median 100.0%" in m, m
assert "terminal pairs (outermost 2 each end) broken: median 0.0%" in m, m
import csv
rows = list(csv.DictReader(open("tests/out/runhealth/healthy/per_replicate.tsv"),
                           delimiter="\t"))
assert len(rows) == 3, f"expected 3 per-replicate rows, got {len(rows)}"
assert all(int(r["frames"]) == 40 for r in rows), "frame count not recorded"
print("  healthy passes; 7 fault modes caught; 1 finding reported")
PYCHK
echo "check_run_health: 3 physics faults, 4 bookkeeping faults, 1 finding"

echo "--- panel_composition: does the panel allow a shared null? ---"
# The null is ~98% of a campaign's cost. Sharing a panel is only legitimate if
# a shuffle of one oligo is a valid null for another, which under a
# MONONUCLEOTIDE shuffle means matching A/C/G/T counts. These tests pin the
# arithmetic that decision rests on.
rm -rf tests/out/panelcomp && mkdir -p tests/out/panelcomp/fa
python3 - <<'PYFIX'
import random
rng = random.Random(11)
d = "tests/out/panelcomp/fa"
# Six 60-mers: two with an identical count vector in different arrangements,
# and one deliberately far from the rest in GC.
specs = [("a", 30), ("b", 30), ("c", 28), ("d", 32), ("e", 34), ("f", 48)]
for name, n_gc in specs:
    bases = ["G"] * (n_gc // 2) + ["C"] * (n_gc - n_gc // 2)
    rest = 60 - n_gc
    bases += ["A"] * (rest // 2) + ["T"] * (rest - rest // 2)
    rng.shuffle(bases)
    open(f"{d}/{name}.fa", "w").write(f">{name}\n{''.join(bases)}\n")
# make b an exact composition twin of a, different arrangement
seq = open(f"{d}/a.fa").read().split("\n")[1]
b = list(seq)
while "".join(b) == seq:
    rng.shuffle(b)
open(f"{d}/b.fa", "w").write(f">b\n{''.join(b)}\n")
PYFIX
python3 bin/panel_composition.py --fasta tests/out/panelcomp/fa/*.fa \
    --out tests/out/panelcomp/comp.tsv --pairs-out tests/out/panelcomp/pairs.tsv \
    > /dev/null
python3 bin/panel_composition.py --fasta tests/out/panelcomp/fa/*.fa \
    > tests/out/panelcomp/report.txt
python3 - <<'PYCHK'
import csv
rep = open("tests/out/panelcomp/report.txt").read()
assert "a, b" in rep, "the planted identical-composition pair was not reported"
comp = {r["sequence_id"]: r for r in
        csv.DictReader(open("tests/out/panelcomp/comp.tsv"), delimiter="\t")}
assert set(comp) == set("abcdef"), f"unexpected ids {sorted(comp)}"
for sid, r in comp.items():
    tot = sum(int(r[b]) for b in "ACGT")
    assert tot == 60, f"{sid}: counts sum to {tot}, not 60"
    gc = (int(r["C"]) + int(r["G"])) / 60
    # gc_fraction is written to 4 decimals, so compare at that resolution.
    assert abs(gc - float(r["gc_fraction"])) < 1e-4, f"{sid}: gc_fraction wrong"
# a and b share a vector -> zero mismatch; a and f differ by 9 GC each side.
pairs = {(p["oligo_a"], p["oligo_b"]): p for p in
         csv.DictReader(open("tests/out/panelcomp/pairs.tsv"), delimiter="\t")}
def get(x, y):
    return pairs.get((x, y)) or pairs[(y, x)]
assert int(get("a", "b")["bases_wrong"]) == 0, "identical composition must be 0"
# a is GC 30/60, f is GC 48/60: 18 surplus GC, 18 missing AT -> 18 bases wrong
assert int(get("a", "f")["bases_wrong"]) == 18, \
    f"expected 18, got {get('a', 'f')['bases_wrong']}"
assert abs(float(get("a", "f")["delta_gc"]) - 0.3) < 1e-6, "delta_gc wrong"
print(f"  {len(pairs)} pairs; a/b mismatch 0, a/f mismatch 18 bases")
PYCHK
# Same seed, same report: the probe shuffles and the noise floor must not
# drift between runs. Both runs take identical flags, since --out makes the
# report name its output paths.
python3 bin/panel_composition.py --fasta tests/out/panelcomp/fa/*.fa \
    > tests/out/panelcomp/report2.txt
cmp -s tests/out/panelcomp/report.txt tests/out/panelcomp/report2.txt || {
    echo "FAIL: panel_composition is not reproducible at a fixed seed"; exit 1; }
# Refusals: lowercase, blank line, non-ACGT, two records, a single oligo.
printf '>x\nacgt\n' > tests/out/panelcomp/lower.fa
printf '>x\nACGT\n\nACGT\n' > tests/out/panelcomp/blank.fa
printf '>x\nACGTN\n' > tests/out/panelcomp/ambig.fa
printf '>x\nACGT\n>y\nACGT\n' > tests/out/panelcomp/two.fa
for bad in lower blank ambig two; do
    if python3 bin/panel_composition.py \
            --fasta "tests/out/panelcomp/$bad.fa" tests/out/panelcomp/fa/a.fa \
            > /dev/null 2>&1; then
        echo "FAIL: panel_composition accepted $bad.fa"; exit 1
    fi
done
if python3 bin/panel_composition.py --fasta tests/out/panelcomp/fa/a.fa \
        > /dev/null 2>&1; then
    echo "FAIL: panel_composition accepted a single oligo"; exit 1
fi
echo "panel_composition: counts, mismatch arithmetic, seeded; 5 refusals"

echo "--- enumerate_arms: every seed fits GENESIS's signed 32-bit iseed ---"
# 400 jobs: with 32-bit seeds about half would exceed 2**31 - 1, which failed
# the first real run at launch ("For input string") and would overflow atdyn.
python3 bin/enumerate_arms.py --panel tests/out/arm_panel1.tsv \
    --structures tests/out/arm_structures_c.tsv \
    --replicates 200 --shuffles 1 --null-replicates 200 \
    --out-jobs tests/out/jobs_seed.tsv --out-arms tests/out/arms_seed.tsv \
    --out-summary tests/out/arms_seed.json > /dev/null
python3 - <<'PYCHK'
import pandas as pd
j = pd.read_csv("tests/out/jobs_seed.tsv", sep="\t")
assert len(j) == 400, len(j)
assert j["seed"].between(0, 2**31 - 1).all(), j["seed"].max()
assert j["seed"].is_unique, "two jobs share a seed"
PYCHK
echo "enumerate_arms: 400 seeds, all within 0..2^31-1 and distinct"

echo "--- enumerate_arms: PWMcos arms appear ONLY when motifs are passed ---"
printf 'name\nrank1\nrank2\nrank3\n' > tests/out/arm_panel.tsv
printf 'structure_id\nS1\nS2\n' > tests/out/arm_structures2.tsv
printf 'structure_id\nS1\n' > tests/out/arm_structures1.tsv
printf 'family\nfamA\nfamB\n' > tests/out/arm_motifs.tsv

python3 bin/enumerate_arms.py --panel tests/out/arm_panel.tsv \
    --structures tests/out/arm_structures1.tsv --partners TFAM \
    --replicates 10 --shuffles 4 --null-replicates 3 \
    --out-jobs tests/out/jobs_nomotif.tsv --out-arms tests/out/arms_nomotif.tsv \
    --out-summary tests/out/arms_nomotif.json

python3 bin/enumerate_arms.py --panel tests/out/arm_panel.tsv \
    --structures tests/out/arm_structures2.tsv --motifs tests/out/arm_motifs.tsv \
    --partners TFAM,HMGB1 --replicates 10 --shuffles 4 --null-replicates 3 \
    --out-jobs tests/out/jobs_full.tsv --out-arms tests/out/arms_full.tsv \
    --out-summary tests/out/arms_full.json
python3 - <<'PYCHK'
import json, sys
import pandas as pd
a = json.load(open("tests/out/arms_nomotif.json"))
if a["pwmcos_arms"] != 0 or not a["pwmcos_skipped_no_motifs"]:
    sys.exit("FAIL: PWMcos arms generated with no motifs passed")
if a["arms"] != ["baseline", "partner:TFAM"]:
    sys.exit(f"FAIL: unexpected arms without motifs: {a['arms']}")
b = json.load(open("tests/out/arms_full.json"))
if b["pwmcos_arms"] != 2 or not b["multibasin_arm"]:
    sys.exit(f"FAIL: expected 2 PWMcos arms and a multibasin arm, got {b}")
j = pd.read_csv("tests/out/jobs_full.tsv", sep="\t")
if j.job_id.duplicated().any():
    sys.exit("FAIL: duplicate job_id would make jobs overwrite each other")
if j.seed.nunique() != len(j):
    sys.exit("FAIL: seeds are not unique per job")
print(f"  OK {a['n_arms']} arms without motifs, {b['n_arms']} with; "
      f"{len(j)} unique jobs")
PYCHK

echo
echo "--- extract_occupancy: synthetic trajectory with a known register ---"
# The fixture puts one cGAS copy over nucleotides 28-45, so the register the
# extractor reports must be their midpoint, 36. A 10 A cutoff in 3D also
# catches beads ~2.5 nt beyond each end, which widens the CONTACT window but
# must not move the register.
python3 tests/make_occupancy_fixture.py --out-prefix tests/out/occfix
# A box far larger than this fixture's 417 A extent, so the minimum-image
# convention cannot wrap any pair and the expected register below is unchanged
# by it. The convention itself is exercised further down, on a fixture built to
# straddle a face.
python3 bin/extract_occupancy.py \
    --trajectory tests/out/occfix.npz --bead-map tests/out/occfix.bead_map.tsv \
    --sequence-id FIX_A --replicate 1 --arm baseline --box-angstrom 2000 \
    --out-occupancy tests/out/occfix.occupancy.tsv \
    --out-contacts tests/out/occfix.contacts.tsv \
    --out-orientation tests/out/occfix.orientation.tsv \
    --out-summary tests/out/occfix.summary.json
python3 - <<'PYCHK'
import json, sys
import pandas as pd
occ = pd.read_csv("tests/out/occfix.occupancy.tsv", sep="\t")
top = occ.loc[occ.dwell_frac.idxmax()]
if int(top.position) != 36:
    sys.exit(f"FAIL: register {int(top.position)} != 36 (window 28-45 midpoint)")
if not 0.45 < top.dwell_frac < 0.75:
    sys.exit(f"FAIL: dwell_frac {top.dwell_frac:.3f} outside 0.45-0.75 for a 0.6 fixture")
s = json.load(open("tests/out/occfix.summary.json"))
if s["frames_with_binding_frac"] > 1.0:
    sys.exit("FAIL: frames_with_binding_frac must never exceed 1")
print(f"  OK register=36 dwell={top.dwell_frac:.3f}")
PYCHK

echo "--- extract_occupancy: a replicate that never binds is a VALID result ---"
python3 tests/make_occupancy_fixture.py --out-prefix tests/out/occnb --bound-frac 0.0
python3 bin/extract_occupancy.py \
    --trajectory tests/out/occnb.npz --bead-map tests/out/occnb.bead_map.tsv \
    --sequence-id FIX_NB --replicate 1 --box-angstrom 2000 \
    --out-occupancy tests/out/occnb.occupancy.tsv \
    --out-contacts tests/out/occnb.contacts.tsv \
    --out-orientation tests/out/occnb.orientation.tsv \
    --out-summary tests/out/occnb.summary.json
python3 -c "
import json,sys,pandas as pd
assert json.load(open('tests/out/occnb.summary.json'))['no_binding_events'] is True
assert pd.read_csv('tests/out/occnb.occupancy.tsv',sep='\t').dwell_frac.max() == 0.0
print('  OK zero occupancy, exit 0')"

echo "--- merge_cg_system: a chain break must FAIL, not become a bond ---"
# In AICG2+ the reference structure IS the force field: coarse_graining.jl
# records each protein bond as CGTopBond(i, i+1, dist12) with dist12 the
# MEASURED C-alpha distance. A break therefore becomes the bond's equilibrium
# length - zero force at the starting geometry, so nothing pulls it closed and
# nothing errors. The simulation holds the chain open for the whole trajectory
# while occupancy is read off it. This is the independent guard: the tool's own
# warning prints only with --verbose, and warns rather than failing.
python3 - <<'PYEOF'
import os
os.makedirs("tests/out", exist_ok=True)

def protein(path, break_before=None, step=1.00, name_at=None):
    n, lines, x = 6, ["protein", "6"], 0.0
    for i in range(1, n + 1):
        x += step if i == break_before else 0.38   # nm; 0.38 nm = 3.8 A
        res = name_at if i == break_before and name_at else "ALA"
        lines.append(f"{i:>5}{res:>5}{'CA':>5}{i:>5}"
                     f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}")
    lines.append("  5.000   5.000   5.000")
    open(path, "w").write("\n".join(lines) + "\n")

def dna(path):
    lines, n, res = ["dna", "PLACEHOLDER"], 0, 0
    for _strand in (1, 2):
        for nt in (1, 2):
            res += 1
            for b in (["DS", "DB"] if nt == 1 else ["DP", "DS", "DB"]):
                n += 1
                lines.append(f"{res:>5}{'DA':>5}{b:>5}{n:>5}"
                             f"{0.38 * n:8.3f}{1.0:8.3f}{0.0:8.3f}")
    lines[1] = str(n)
    lines.append("  5.000   5.000   5.000")
    open(path, "w").write("\n".join(lines) + "\n")

protein("tests/out/merge_good.gro")
protein("tests/out/merge_broken.gro", break_before=4)
# A cis peptide: 2.98 A before a proline (6CT9 Ser305-Pro306) is real geometry.
protein("tests/out/merge_cispro.gro", break_before=4, step=0.298, name_at="PRO")
# The same 2.98 A before an alanine is not a cis-proline: refuse.
protein("tests/out/merge_short.gro", break_before=4, step=0.298)
# A proline does not excuse a break: 10 A before PRO still fails.
protein("tests/out/merge_pro_break.gro", break_before=4, name_at="PRO")
dna("tests/out/merge_dna.gro")
PYEOF

if ! python3 bin/merge_cg_system.py --dna tests/out/merge_dna.gro         --protein tests/out/merge_good.gro --box-angstrom 300         --out-gro tests/out/merge_ok.gro         --out-bead-map tests/out/merge_ok.tsv >/dev/null 2>&1; then
    echo "FAIL: correctly spaced protein was rejected"; exit 1
fi
echo "  OK 3.8 A spacing accepted"

if python3 bin/merge_cg_system.py --dna tests/out/merge_dna.gro         --protein tests/out/merge_broken.gro --box-angstrom 300         --out-gro tests/out/merge_bad.gro         --out-bead-map tests/out/merge_bad.tsv >/dev/null 2>&1; then
    echo "FAIL: a 10 A C-alpha gap was accepted as a bond"; exit 1
fi
if [ -e tests/out/merge_bad.gro ]; then
    echo "FAIL: output written despite the failure"; exit 1
fi
echo "  OK 10 A gap refused, and no output written"

out=$(python3 bin/merge_cg_system.py --dna tests/out/merge_dna.gro \
        --protein tests/out/merge_cispro.gro --box-angstrom 300 \
        --out-gro tests/out/merge_cis.gro --out-bead-map tests/out/merge_cis.tsv 2>&1) \
    || { echo "FAIL: a 2.98 A cis X-Pro spacing was refused"; echo "$out"; exit 1; }
echo "$out" | grep -q "cis peptide accepted.*ALA3-PRO4 2.98 A" \
    || { echo "FAIL: the accepted cis peptide was not reported"; echo "$out"; exit 1; }
for f in merge_short merge_pro_break; do
    if python3 bin/merge_cg_system.py --dna tests/out/merge_dna.gro \
            --protein tests/out/$f.gro --box-angstrom 300 \
            --out-gro tests/out/${f}_x.gro --out-bead-map tests/out/${f}_x.tsv \
            >/dev/null 2>&1; then
        echo "FAIL: $f was accepted"; exit 1
    fi
done
echo "  OK cis X-Pro 2.98 A accepted and reported; short non-Pro and Pro break refused"

echo
echo "--- extract_occupancy: bead-map mismatch must FAIL ---"
head -250 tests/out/occfix.bead_map.tsv > tests/out/occfix.short.tsv
if python3 bin/extract_occupancy.py \
    --trajectory tests/out/occfix.npz --bead-map tests/out/occfix.short.tsv \
    --sequence-id X --replicate 1 --box-angstrom 2000 \
    --out-occupancy /dev/null --out-contacts /dev/null \
    --out-orientation /dev/null --out-summary /dev/null 2>/dev/null; then
    echo "FAIL: a bead map shorter than the trajectory was accepted"; exit 1
fi
echo "  OK rejected"

# position. The real pipeline has no such step - pose extraction runs
# downstream of CALL_SITES and is keyed on site_id directly.
python3 tests/rekey_fixture_poses.py

while IFS=$'\t' read -r seq sid npz; do
    [ "$seq" = "sequence_id" ] && continue
    python3 bin/cluster_poses.py --npz "$npz" --site-id "$sid" --sequence-id "$seq" \
        --contacts tests/fixtures/contacts.tsv --rmsd-cutoff 3.5 --min-frames 50 \
        --out-pdb "tests/out/${sid}.pdb" \
        --out-clusters "tests/out/${sid}_clusters.tsv" \
        --out-summary "tests/out/${sid}_cluster.json"
done < tests/fixtures/poses.tsv

python3 bin/make_figures.py --profile tests/out/profile.tsv --sites tests/out/sites.tsv \
    --occupancy tests/fixtures/occupancy.tsv --contacts tests/fixtures/contacts.tsv \
    --outdir tests/out/figs

cp tests/out/figs/*.png tests/out/report/figures/
python3 bin/build_index.py --sites tests/out/sites.tsv \
    --cluster-summaries tests/out/*_cluster.json --pdbs tests/out/*.pdb \
    --figdir tests/out/figs --out tests/out/report/index.html \
    --run-params '{"null_percentile":90,"dwell_min":0.05,"replicate_min":"unset","rmsd_cutoff":3.5,"seed":20261120}'

echo
echo "--- check_flexible_itp: a flexible selection must be visible in the .itp ---"
# GENESIS_SETUP declares rebuilt loops AICG2p_IDR_local/_nonlocal. If the TOML
# were ignored or named the wrong beads, aa_2_cg.jl would still write a clean
# .itp with the loops pinned. The checker reads the output, so each way of not
# taking effect must fail and the real thing must pass.
python3 tests/make_flexible_itp_fixture.py tests/out/flex
python3 bin/check_flexible_itp.py --itp tests/out/flex/flex_good.itp \
    --beads 4-6 --n-beads 10 --seq FKA \
    || { echo "FAIL: a correctly flexible .itp was rejected"; exit 1; }
for v in pair angle dihedral; do
    if python3 bin/check_flexible_itp.py --itp tests/out/flex/flex_$v.itp \
            --beads 4-6 --n-beads 10 --seq FKA >/dev/null 2>&1; then
        echo "FAIL: a surviving structure term ($v) was not caught"; exit 1
    fi
done
# One extra N-terminal bead: the bead count is right for the file but the
# selection now sits one residue over, and the sequence check must say so.
if python3 bin/check_flexible_itp.py --itp tests/out/flex/flex_shifted.itp \
        --beads 4-6 --n-beads 11 --seq FKA >tests/out/flex/shifted.log 2>&1; then
    echo "FAIL: a selection one bead off was accepted"; exit 1
fi
grep -q "spell 'AFK'" tests/out/flex/shifted.log \
    || { echo "FAIL: the off-by-one was not reported as a sequence mismatch"; exit 1; }
if python3 bin/check_flexible_itp.py --itp tests/out/flex/flex_good.itp \
        --beads 4-6 --n-beads 11 --seq FKA >/dev/null 2>&1; then
    echo "FAIL: a bead-count mismatch was accepted"; exit 1
fi
echo "check_flexible_itp: pass, and all five failure modes refused"

# ---- null panel: shuffle_panel.py ----
rm -rf tests/out/null && mkdir -p tests/out/null
printf '>nt1\nACGTTGCAACGGTTACGATCGATCGGCTAGCTAGGATCCATGCAAGTC\n' > tests/out/null/nt1.fa
python3 bin/shuffle_panel.py --fasta tests/out/null/nt1.fa --sequence-id nt1 --shuffles 8 \
    --seed 42 --out-dir tests/out/null/a --out-sheet tests/out/null/a.tsv >/dev/null
python3 bin/shuffle_panel.py --fasta tests/out/null/nt1.fa --sequence-id nt1 --shuffles 5 \
    --seed 42 --out-dir tests/out/null/b --out-sheet tests/out/null/b.tsv >/dev/null
python3 - <<'PYCHK'
import collections, csv, pathlib
orig = "ACGTTGCAACGGTTACGATCGATCGGCTAGCTAGGATCCATGCAAGTC"
def seqs(d):
    out = {}
    for f in sorted(pathlib.Path(d).glob("*.fa")):
        lines = f.read_text().splitlines()
        assert len(lines) == 2 and lines[0] == ">" + f.stem, f"{f}: not one record, one line"
        out[f.stem] = lines[1]
    return out
a, b = seqs("tests/out/null/a"), seqs("tests/out/null/b")
assert len(a) == 8 and len(b) == 5, (len(a), len(b))
for k, s in a.items():
    assert collections.Counter(s) == collections.Counter(orig), f"{k}: composition changed"
    assert s != orig, f"{k}: identical to the original"
assert len(set(a.values())) == 8, "shuffles are not distinct"
for k in b:
    assert a[k] == b[k], f"{k}: changed when the shuffle count changed"
rows = list(csv.DictReader(open("tests/out/null/a.tsv"), delimiter="\t"))
assert [r["sim_id"] for r in rows] == [f"nt1__sh{k}" for k in range(1, 9)]
PYCHK
printf '>hp\nAAAAAAAAAAAAAAAAAAAA\n' > tests/out/null/hp.fa
if python3 bin/shuffle_panel.py --fasta tests/out/null/hp.fa --sequence-id hp --shuffles 2 \
        --seed 1 --out-dir tests/out/null/hp --out-sheet tests/out/null/hp.tsv >/dev/null 2>&1; then
    echo "FAIL: a homopolymer (one arrangement) was shuffled"; exit 1
fi
printf '>x__sh1\nACGTACGTAC\n' > tests/out/null/bad.fa
if python3 bin/shuffle_panel.py --fasta tests/out/null/bad.fa --sequence-id x__sh1 --shuffles 2 \
        --seed 1 --out-dir tests/out/null/bad --out-sheet tests/out/null/bad.tsv >/dev/null 2>&1; then
    echo "FAIL: a sequence_id containing the shuffle separator was accepted"; exit 1
fi
if python3 bin/shuffle_panel.py --fasta tests/out/null/nt1.fa --sequence-id other --shuffles 2 \
        --seed 1 --out-dir tests/out/null/mm --out-sheet tests/out/null/mm.tsv >/dev/null 2>&1; then
    echo "FAIL: a FASTA header that does not match the sequence_id was accepted"; exit 1
fi
echo "shuffle_panel: composition, distinctness, stable-under-count pass; 3 refusals"

# ---- null panel: assemble_null.py ----
python3 - <<'PYMK'
for k in range(1, 9):
    for r in (1, 2, 3):
        with open(f"tests/out/null/occ_sh{k}_r{r}.tsv", "w") as fh:
            fh.write("sequence_id\tarm\treplicate\tposition\tdwell_frac\n")
            for p in range(1, 49):
                fh.write(f"nt1__sh{k}\tbaseline\t{r}\t{p}\t0.{k}{r}\n")
PYMK
python3 bin/assemble_null.py --arm baseline --panel-sheets tests/out/null/a.tsv \
    --occupancy tests/out/null/occ_sh*_r*.tsv --replicates 3 --out tests/out/null/null.tsv >/dev/null
[ "$(head -1 tests/out/null/null.tsv)" = "$(printf 'sequence_id\tshuffle_id\treplicate\tposition\tdwell_frac')" ] \
    || { echo "FAIL: assemble_null header"; exit 1; }
[ "$(($(wc -l < tests/out/null/null.tsv) - 1))" -eq $((8 * 3 * 48)) ] \
    || { echo "FAIL: assemble_null row count"; exit 1; }
awk -F'\t' 'NR > 1 && $1 != "nt1" { bad = 1 } END { exit bad }' tests/out/null/null.tsv \
    || { echo "FAIL: null rows not keyed on the original oligo"; exit 1; }
if python3 bin/assemble_null.py --arm baseline --panel-sheets tests/out/null/a.tsv \
        --occupancy $(ls tests/out/null/occ_sh*_r*.tsv | grep -v occ_sh5_r2) --replicates 3 \
        --out tests/out/null/x.tsv >/dev/null 2>&1; then
    echo "FAIL: a null missing one replicate was accepted"; exit 1
fi
if python3 bin/assemble_null.py --arm other --panel-sheets tests/out/null/a.tsv \
        --occupancy tests/out/null/occ_sh*_r*.tsv --replicates 3 --out tests/out/null/x.tsv >/dev/null 2>&1; then
    echo "FAIL: another arm's null was accepted"; exit 1
fi
if python3 bin/assemble_null.py --arm baseline --panel-sheets tests/out/null/a.tsv \
        --occupancy tests/out/null/occ_sh*_r*.tsv tests/out/null/occ_sh1_r1.tsv --replicates 3 \
        --out tests/out/null/x.tsv >/dev/null 2>&1; then
    echo "FAIL: a replicate passed twice was accepted"; exit 1
fi
[ ! -e tests/out/null/x.tsv ] || { echo "FAIL: a refused null still wrote output"; exit 1; }
echo "assemble_null: format pass; missing, wrong-arm and duplicate replicates refused"

# ---- replicate_pilot.py against known variance components ----
python3 tests/make_pilot_fixture.py --out-obs tests/out/null/pilot_obs.tsv \
    --out-null tests/out/null/pilot_null.tsv --within 0.01 --between 0.0025
python3 bin/replicate_pilot.py --occupancy tests/out/null/pilot_obs.tsv \
    --null-occupancy tests/out/null/pilot_null.tsv --bootstrap 50 --seed 1 \
    --out-dir tests/out/null/pilot >/dev/null
python3 - <<'PYCHK'
import pandas as pd
v = pd.read_csv("tests/out/null/pilot/replicate_pilot_variance.tsv", sep="\t").iloc[0]
r = pd.read_csv("tests/out/null/pilot/replicate_pilot_by_R.tsv", sep="\t")
# Truth: within 0.01, between 0.0025 -> R_10% = 36, R_5% = 76. Tolerances are
# the sampling error of 100 shuffles x 60 positions, not slack for a wrong formula.
assert abs(v.within_null / 0.01 - 1) < 0.05, v.within_null
assert abs(v.between_null / 0.0025 - 1) < 0.15, v.between_null
assert 30 < v.R_noise_share_10pct < 43, v.R_noise_share_10pct
assert 64 < v.R_noise_share_5pct < 90, v.R_noise_share_5pct
assert (r.obs_se_median.diff().dropna() < 0).all(), "SE must fall with R"
assert (r.null_noise_share.diff().dropna() < 0).all(), "noise share must fall with R"
assert r.call_jaccard_mean.iloc[-1] == 1.0 and r.at_r_max.iloc[-1]
PYCHK
if python3 bin/replicate_pilot.py --occupancy tests/out/null/pilot_obs.tsv \
        --null-occupancy tests/out/null/pilot_null.tsv --grid 5,60 --seed 1 \
        --out-dir tests/out/null/pilot_x >/dev/null 2>&1; then
    echo "FAIL: a grid beyond the replicates that ran was accepted"; exit 1
fi
echo "replicate_pilot: recovers the known variance components; grid overrun refused"

echo "--- calibrate_thresholds: the surface must predict the pipeline ---"
# contact_cutoff is marked UNVERIFIED in nextflow.config and footprint_min has
# never been calibrated. The calibrator sweeps both from one neighbour query,
# which is only worth anything if each cell equals what extract_occupancy would
# actually compute at that pair. This asserts exactly that, against the real
# extractor, at nine threshold pairs spanning the interesting range. Appended at
# the end of the file on purpose: three PRs in a row collided on a shared anchor
# mid-file.
rm -rf tests/out/calib && mkdir -p tests/out/calib/one tests/out/calib/eo
python3 tests/make_run_health_fixture.py --outdir tests/out/calib/run \
    --mode healthy --box 550 --replicates 3 --frames 40 > /dev/null
cp tests/out/calib/run/genesis_cg_run/seqA_baseline_rep0.npz tests/out/calib/one/
for cc in 10 12 14; do
    for fp in 6 10 12; do
        python3 bin/extract_occupancy.py \
            --trajectory tests/out/calib/one/seqA_baseline_rep0.npz \
            --bead-map tests/out/calib/run/bead_map.tsv \
            --sequence-id seqA --replicate 0 --arm baseline \
            --contact-cutoff "$cc" --footprint-min "$fp" \
            --equil-frac 0.2 --min-frames 10 --box-angstrom 550 \
            --out-occupancy tests/out/calib/eo/o.tsv \
            --out-contacts tests/out/calib/eo/c.tsv \
            --out-orientation tests/out/calib/eo/or.tsv \
            --out-summary tests/out/calib/eo/s.json > /dev/null
        python3 bin/calibrate_thresholds.py --run-dir tests/out/calib/one \
            --bead-map tests/out/calib/run/bead_map.tsv --box-angstrom 550 \
            --cutoffs "$cc" --footprints "$fp" \
            --out-grid tests/out/calib/grid_one.tsv > /dev/null
        python3 - "$cc" "$fp" <<'PYCMP'
import csv, json, sys
cc, fp = sys.argv[1], sys.argv[2]
want = json.load(open("tests/out/calib/eo/s.json"))["frames_with_binding_frac"]
got = float(list(csv.DictReader(open("tests/out/calib/grid_one.tsv"),
                               delimiter="\t"))[0]["frames_with_binding_frac"])
assert abs(want - got) < 1e-5, (
    f"cutoff {cc}, footprint {fp}: calibrate says {got}, extract_occupancy "
    f"says {want}. The sweep no longer predicts the pipeline.")
PYCMP
    done
done
# The surface must actually vary, or the comparison above is vacuous.
python3 bin/calibrate_thresholds.py \
    --run-dir tests/out/calib/run/genesis_cg_run \
    --bead-map tests/out/calib/run/bead_map.tsv --box-angstrom 550 \
    --out-grid tests/out/calib/grid.tsv --out-distances tests/out/calib/dist.tsv \
    > tests/out/calib/report.txt
python3 - <<'PYCHK'
import csv
rows = list(csv.DictReader(open("tests/out/calib/grid.tsv"), delimiter="\t"))
vals = {float(r["frames_with_binding_frac"]) for r in rows}
assert len(rows) == 35, f"expected 5 cutoffs x 7 footprints = 35 cells, got {len(rows)}"
assert len(vals) > 3, (
    "the occupancy surface is nearly constant across the whole grid, so the "
    "cross-check above proves nothing about sensitivity")
rep = open("tests/out/calib/report.txt").read()
assert "minimum-image disagreement" in rep, "the PBC comparison is not reported"
assert "extract_occupancy.py's own default is 10.0" in rep, \
    "the config/default mismatch is no longer surfaced"
d = list(csv.DictReader(open("tests/out/calib/dist.tsv"), delimiter="\t"))
assert len(d) == 96, f"expected 3 x 32 analysed frames, got {len(d)}"
print(f"  9/9 threshold pairs match extract_occupancy; {len(vals)} distinct "
      f"values across 35 cells")
PYCHK
# Refusals: an equil_frac that leaves nothing, and a run directory with no
# trajectories.
if python3 bin/calibrate_thresholds.py --run-dir tests/out/calib/one \
        --bead-map tests/out/calib/run/bead_map.tsv --box-angstrom 550 \
        --equil-frac 1.0 > /dev/null 2>&1; then
    echo "FAIL: --equil-frac 1.0 was accepted"; exit 1
fi
mkdir -p tests/out/calib/empty
if python3 bin/calibrate_thresholds.py --run-dir tests/out/calib/empty \
        --bead-map tests/out/calib/run/bead_map.tsv --box-angstrom 550 \
        > /dev/null 2>&1; then
    echo "FAIL: a run directory with no trajectories was accepted"; exit 1
fi
# The note explaining that disagreement has to follow the convention the sweep
# actually used; it claimed "the pipeline scores them as not in contact" for a
# while after the pipeline had stopped doing that. The healthy fixture has zero
# disagreement, so the note only appears on one that crosses a face.
python3 tests/make_run_health_fixture.py --outdir tests/out/calib/across \
    --mode across_boundary --box 550 --replicates 1 --frames 40 \
    --n-bp 60 --n-protein 93 > /dev/null
python3 bin/calibrate_thresholds.py --run-dir tests/out/calib/across/genesis_cg_run \
    --bead-map tests/out/calib/across/bead_map.tsv --box-angstrom 550 \
    --cutoffs 12 --footprints 4 > tests/out/calib/across_mic.txt
python3 bin/calibrate_thresholds.py --run-dir tests/out/calib/across/genesis_cg_run \
    --bead-map tests/out/calib/across/bead_map.tsv --box-angstrom 550 \
    --cutoffs 12 --footprints 4 --raw-contacts > tests/out/calib/across_raw.txt
python3 - <<'PYNOTE'
mic = open("tests/out/calib/across_mic.txt").read()
raw = open("tests/out/calib/across_raw.txt").read()
assert "The surface below COUNTS them" in mic, \
    "the minimum-image note does not say those frames are counted"
assert "the surface below DISCARDS" in raw, \
    "the --raw-contacts note does not say those frames are discarded"
for rep in (mic, raw):
    assert "the pipeline scores them as" not in rep, \
        "the note still asserts one convention regardless of which is in force"
# And the surfaces themselves must differ, or the note is describing nothing.
def cell(text):
    line = [l for l in text.splitlines() if l.strip().startswith("12.0 A |")][0]
    return float(line.split("|")[1].split()[0])
assert cell(mic) > 0.9 and cell(raw) == 0.0, \
    f"expected the conventions to disagree on this fixture: {cell(mic)} vs {cell(raw)}"
print(f"  across a face: min-image surface {cell(mic)}, raw surface {cell(raw)}")
PYNOTE
echo "calibrate_thresholds: surface matches extract_occupancy at 9 pairs; 2 refusals"

echo "--- genesis_setup: content hashing, so a null panel stays extensible ---"
# BUILD_NULL_PANEL embeds params.null_shuffles in its script, so raising the
# shuffle count regenerates every shuffle FASTA in a fresh work directory. The
# sequences are unchanged - shuffle_panel.py draws shuffle k from a generator
# seeded by (seed, sequence_id, k), independent of S - but under Nextflow's
# DEFAULT caching (name, size, timestamp) the new timestamps re-simulate
# shuffles that were already done. `cache 'deep'` on GENESIS_SETUP hashes the
# FASTA by content instead, so shuffles 1..S cache and only new ones run.
# Measured by stub run: 4 -> 6 shuffles cached 5 of 7 setups and 11 of 15 runs,
# against 1 and 3 without it.
#
# The suite does not drive Nextflow, so this is a regression guard on the
# directive itself. Removing it would cost a whole null panel on the next
# extension, and nothing else would complain.
grep -q "^    cache 'deep'$" modules/local/genesis_setup/main.nf || {
    echo "FAIL: GENESIS_SETUP has lost cache 'deep'; extending a null panel"
    echo "      would re-simulate every shuffle already run"
    exit 1; }
# It belongs on GENESIS_SETUP alone: everything downstream consumes that task's
# outputs, which keep their work directory when it caches, and content hashing
# the trajectories would be wasteful.
for m in genesis_cg_run extract_occupancy; do
    if grep -q "cache 'deep'" "modules/local/$m/main.nf"; then
        echo "FAIL: $m has cache 'deep'; it is only needed on GENESIS_SETUP"
        exit 1
    fi
done
echo "genesis_setup: cache 'deep' present, and confined to that process"

echo "--- extract_occupancy: contacts under the minimum-image convention ---"
# GENESIS ran under PBC, so every force it computed used the nearest periodic
# copy. Measuring contacts on raw coordinates contradicts that: a protein bound
# across a box face reads as half a box away and is scored unbound. On a
# 35-replicate smoke run the two measures disagreed in 40.67% of frames.
#
# Two things have to hold: the convention must change the answer where a
# boundary is crossed, and must change NOTHING where one is not.
rm -rf tests/out/micontact && mkdir -p tests/out/micontact
occ_run() {  # fixture dir, tag, convention flag...
    python3 bin/extract_occupancy.py \
        --trajectory "$1/genesis_cg_run/seqA_baseline_rep0.npz" \
        --bead-map "$1/bead_map.tsv" \
        --sequence-id seqA --replicate 0 --arm baseline \
        --contact-cutoff 12 --footprint-min 4 --equil-frac 0.2 --min-frames 10 \
        --out-occupancy "tests/out/micontact/o_$2.tsv" \
        --out-contacts "tests/out/micontact/c_$2.tsv" \
        --out-orientation "tests/out/micontact/or_$2.tsv" \
        --out-summary "tests/out/micontact/s_$2.json" \
        "${@:3}" > /dev/null
}
# 1. Bound across a periodic face.
python3 tests/make_run_health_fixture.py --outdir tests/out/micontact/across \
    --mode across_boundary --box 550 --replicates 1 --frames 50 \
    --n-bp 60 --n-protein 93 > /dev/null
occ_run tests/out/micontact/across across_raw --raw-contacts
occ_run tests/out/micontact/across across_mic --box-angstrom 550
# 2. The ordinary case, where nothing crosses.
python3 tests/make_run_health_fixture.py --outdir tests/out/micontact/near \
    --mode healthy --box 550 --replicates 1 --frames 50 \
    --n-bp 60 --n-protein 93 > /dev/null
occ_run tests/out/micontact/near near_raw --raw-contacts
occ_run tests/out/micontact/near near_mic --box-angstrom 550
python3 - <<'PYCHK'
import json
raw = json.load(open("tests/out/micontact/s_across_raw.json"))
mic = json.load(open("tests/out/micontact/s_across_mic.json"))
assert raw["no_binding_events"] and raw["frames_with_binding_frac"] == 0.0, \
    f"the across-boundary fixture should read as unbound on raw coords: {raw}"
assert mic["frames_with_binding_frac"] > 0.9, \
    f"minimum image should see that same protein bound: {mic}"
print(f"  across a face: raw {raw['frames_with_binding_frac']} vs "
      f"min-image {mic['frames_with_binding_frac']}")
PYCHK
# Where nothing crosses a boundary the two conventions must agree EXACTLY, or
# the change is not a correction but an alteration.
for f in o c or; do
    cmp -s "tests/out/micontact/${f}_near_raw.tsv" \
           "tests/out/micontact/${f}_near_mic.tsv" || {
        echo "FAIL: ${f} differs between conventions with nothing across a face"
        exit 1; }
done
cmp -s tests/out/micontact/s_near_raw.json tests/out/micontact/s_near_mic.json || {
    echo "FAIL: the summary differs between conventions with nothing across a face"
    exit 1; }
# Refusals: no box given, and a cutoff that would reach two copies at once.
if python3 bin/extract_occupancy.py \
        --trajectory tests/out/micontact/near/genesis_cg_run/seqA_baseline_rep0.npz \
        --bead-map tests/out/micontact/near/bead_map.tsv \
        --sequence-id seqA --replicate 0 --arm baseline \
        --contact-cutoff 12 --footprint-min 4 --equil-frac 0.2 --min-frames 10 \
        --out-occupancy /dev/null --out-contacts /dev/null \
        --out-orientation /dev/null --out-summary /dev/null > /dev/null 2>&1; then
    echo "FAIL: minimum image was accepted without --box-angstrom"; exit 1
fi
if occ_run tests/out/micontact/near bad --box-angstrom 20 > /dev/null 2>&1; then
    echo "FAIL: a contact cutoff past half the box was accepted"; exit 1
fi
echo "extract_occupancy: minimum image finds the across-face binding, agrees"
echo "                   elsewhere byte for byte; 2 refusals"

echo "--- native_footprint: cGAS's footprint measured, not guessed ---"
# params.footprint_min has never been calibrated and currently sits at the
# median of the observed footprint distribution, discarding about half the
# contact frames. This measures the real footprint from a complex. The fixture
# builds one with a footprint known by construction.
rm -rf tests/out/footprint && mkdir -p tests/out/footprint
python3 tests/make_footprint_fixture.py --out tests/out/footprint/complex.pdb \
    > /dev/null
python3 bin/native_footprint.py --structure tests/out/footprint/complex.pdb \
    --cutoffs 3.5 4.0 5.0 --out tests/out/footprint/footprint.tsv \
    > tests/out/footprint/report.txt
python3 - <<'PYCHK'
import csv
rows = {(r["protein_chain"], float(r["cutoff_angstrom"])): r for r in
        csv.DictReader(open("tests/out/footprint/footprint.tsv"), delimiter="\t")}
def g(chain, cut, field):
    return int(rows[(chain, cut)][field])
# Chain A contacts 14 nt at 3.8 A: inside 4.0, outside 3.5.
assert g("A", 4.0, "longest_contiguous_run") == 14, rows[("A", 4.0)]
assert g("A", 3.5, "nt_contacted") == 0, "3.8 A should not count at a 3.5 A cutoff"
assert g("A", 4.0, "reaches_construct_end") == 0, "A does not touch either end"
# Chain B runs to the construct's first residue, so its footprint is censored.
assert g("B", 4.0, "reaches_construct_end") == 1, "B reaches the construct end"
assert g("B", 4.0, "longest_contiguous_run") == 10, rows[("B", 4.0)]
# Chain C has a far atom and a near atom per residue. Stopping at the first
# neighbour found would miss the near one and under-report this at 4.0 A.
assert g("C", 4.0, "longest_contiguous_run") == 10, (
    "chain C should contact 10 nt at 4.0 A through its near atoms; a smaller "
    f"number means the search stopped at the first neighbour: {rows[('C', 4.0)]}")
# The footprint must widen with the cutoff, which is why the bead cutoff matters.
assert g("C", 5.0, "longest_contiguous_run") == 12, rows[("C", 5.0)]
rep = open("tests/out/footprint/report.txt").read()
assert "LOWER BOUND" in rep and "B-D" in rep, "the censoring warning is missing"
assert "not the pipeline's bead distances" in rep, \
    "the report does not say these are heavy-atom contacts"
print("  A 14 nt (uncensored), B 10 nt (censored), C 10 nt at 4.0 A / 12 at 5.0")
PYCHK
# A structure with no DNA must say so rather than report an empty footprint.
python3 - <<'PYSTRIP'
import gemmi
st = gemmi.read_structure("tests/out/footprint/complex.pdb")
for ch in [c.name for c in st[0]]:
    if ch == "D":
        st[0].remove_chain(ch)
st.write_pdb("tests/out/footprint/no_dna.pdb")
PYSTRIP
if python3 bin/native_footprint.py --structure tests/out/footprint/no_dna.pdb \
        > /dev/null 2>&1; then
    echo "FAIL: a structure with no DNA was accepted"; exit 1
fi
# The pipeline pools both strands: extract_occupancy takes nt_index from every
# contacted bead with no strand distinction, and merge_cg_system numbers the
# second strand in reverse, so its footprint is a run of consecutive BASE PAIRS.
# Reporting per-strand runs alone understates it, which is how the first 6CT9
# measurement was read.
python3 tests/make_duplex_footprint_fixture.py \
    --out tests/out/footprint/duplex.pdb > /dev/null
python3 bin/native_footprint.py --structure tests/out/footprint/duplex.pdb \
    --cutoffs 4.0 --out tests/out/footprint/duplex.tsv \
    > tests/out/footprint/duplex_report.txt
python3 - <<'PYPOOL'
import csv
rows = {r["nucleic_chain"]: r for r in
        csv.DictReader(open("tests/out/footprint/duplex.tsv"), delimiter="\t")}
# Built so the strands give 3 and 2 but the duplex gives one run of 5.
assert int(rows["D"]["longest_contiguous_run"]) == 3, rows["D"]
assert int(rows["E"]["longest_contiguous_run"]) == 2, rows["E"]
pooled = rows["D+E pooled"]
assert int(pooled["longest_contiguous_run"]) == 5, (
    "pooling must join contacts on opposite strands at neighbouring base pairs; "
    f"got {pooled}")
assert int(pooled["n_runs"]) == 1, f"expected a single pooled run: {pooled}"
assert int(pooled["construct_length"]) == 24, \
    f"all 24 base pairs should be identified by C1'-C1': {pooled}"
assert int(pooled["reaches_construct_end"]) == 0, \
    f"a run at base pairs 10..14 of 1..24 is not censored: {pooled}"
rep = open("tests/out/footprint/duplex_report.txt").read()
assert "identified by C1'-C1' distance" in rep, \
    "the report does not say base pairs were found geometrically"
print(f"  per-strand runs 3 and 2 pool into one run of "
      f"{pooled['longest_contiguous_run']} base pairs")
PYPOOL
# Censoring must be COMPUTED for the pooled row, not assumed. It was hardcoded
# to "not censored" at first, which asserted the pooled footprint was a
# measurement without checking - and on 6CT9 one strand's own run does reach its
# construct end, so the claim was not idle.
python3 tests/make_duplex_footprint_fixture.py \
    --out tests/out/footprint/duplex_end.pdb --at-end > /dev/null
python3 bin/native_footprint.py --structure tests/out/footprint/duplex_end.pdb \
    --cutoffs 4.0 --out tests/out/footprint/duplex_end.tsv > /dev/null
python3 - <<'PYEND'
import csv
rows = {r["nucleic_chain"]: r for r in
        csv.DictReader(open("tests/out/footprint/duplex_end.tsv"), delimiter="\t")}
pooled = rows["D+E pooled"]
assert int(pooled["reaches_construct_end"]) == 1, (
    "a pooled run touching base pair 1 of the axis must be flagged as a lower "
    f"bound: {pooled}")
print("  a pooled run at the axis end is flagged as a lower bound")
PYEND

# A single-stranded case must say the pooled figure is unavailable rather than
# quietly reporting only per-strand runs.
grep -q "no duplex to pool across" tests/out/footprint/report.txt || {
    echo "FAIL: the single-strand fixture did not say pooling was impossible"
    exit 1; }
echo "native_footprint: footprint, censoring and the near-atom case; 1 refusal"

echo "--- cif_for_genesis: make a structure readable by parser_cif.jl ---"
# aa_2_cg.jl --mmCIF parses with its own reader, which crashes rather than
# diagnoses. Four of its assumptions have bitten this project; the fourth
# decides the output FORMAT, so these tests cover both routes.
rm -rf tests/out/cifgen && mkdir -p tests/out/cifgen

# --- rule 3: a loop_ data row with more tokens than its loop declared keys.
# 6CT9 failed this way at parser_cif.jl:144 with a 7-key loop.
cat > tests/out/cifgen/bad.cif <<'BADCIF'
data_BAD
#
loop_
_citation_author.citation_id
_citation_author.name
_citation_author.ordinal
_citation_author.identifier_ORCID
_citation_author.a
_citation_author.b
_citation_author.c
primary Smith,J.A. 1 ? x y z
primary DNA (5'-D(*AP*TP*G)-3') 2 ? x y z
#
BADCIF
if python3 bin/cif_for_genesis.py --in-structure tests/out/cifgen/bad.cif \
        --check-only > tests/out/cifgen/bad.txt 2>&1; then
    echo "FAIL: the over-long loop row was not caught"; cat tests/out/cifgen/bad.txt
    exit 1
fi
grep -q "index TABULAR_KEYS\[8\]" tests/out/cifgen/bad.txt || {
    echo "FAIL: the report does not name the index the reader would reach"
    cat tests/out/cifgen/bad.txt; exit 1; }
# The offending row is the SECOND in its loop. An earlier version cleared the
# key list after the first data row and so passed this file.
grep -q "line 12:" tests/out/cifgen/bad.txt || {
    echo "FAIL: only the first row of the loop is being checked"
    cat tests/out/cifgen/bad.txt; exit 1; }

# --- rule 1: a blank line, the oldest of the four.
printf 'data_B2\n_cell.length_a 1.0\n\n_cell.length_b 2.0\n' \
    > tests/out/cifgen/blank.cif
if python3 bin/cif_for_genesis.py --in-structure tests/out/cifgen/blank.cif \
        --check-only > /dev/null 2>&1; then
    echo "FAIL: a blank line was not caught"; exit 1
fi

# --- the mmCIF route is valid for PROTEIN ONLY (see rule 4 below), so the
# mmCIF writer is exercised on a protein-only structure, as the pipeline does.
python3 tests/make_duplex_footprint_fixture.py \
    --out tests/out/cifgen/complex.pdb > /dev/null
grep -E '^(ATOM|HETATM)' tests/out/cifgen/complex.pdb | awk '$0 ~ /^.{21}P/' \
    > tests/out/cifgen/protein_only.pdb
echo "END" >> tests/out/cifgen/protein_only.pdb
python3 bin/cif_for_genesis.py --in-structure tests/out/cifgen/protein_only.pdb \
    --out-cif tests/out/cifgen/protein.cif > /dev/null
python3 bin/cif_for_genesis.py --in-structure tests/out/cifgen/protein.cif \
    --check-only > /dev/null

# --- rule 2: a '.' label_seq_id, which crashes in mmCIF_to_AAMolecule AFTER
# the file has parsed as CIF. gemmi writes '.' for every non-polymer residue,
# so a ligand, ion or water left in the model is enough. 6CT9 reached that
# crash on its Zn and waters while this script was reporting label_seq_id as
# checked without checking it.
python3 - <<'PYDOT'
body = open("tests/out/cifgen/protein.cif").read().splitlines(True)
keys = [l.strip() for l in body if l.strip().startswith("_atom_site.")]
j = keys.index("_atom_site.label_seq_id")
for i, l in enumerate(body):
    if l.startswith("ATOM"):
        f = l.split(); f[j] = "."
        body[i] = " ".join(f) + "\n"
        break
else:
    raise SystemExit("no ATOM row to plant a '.' in")
open("tests/out/cifgen/dot.cif", "w").writelines(body)
PYDOT
if python3 bin/cif_for_genesis.py --in-structure tests/out/cifgen/dot.cif \
        --check-only > tests/out/cifgen/dot.txt 2>&1; then
    echo "FAIL: a non-integer label_seq_id was not caught"
    cat tests/out/cifgen/dot.txt; exit 1
fi
grep -q "label_seq_id is '\.'" tests/out/cifgen/dot.txt || {
    echo "FAIL: the report does not name the offending value"
    cat tests/out/cifgen/dot.txt; exit 1; }

# --- the rewrite must REMOVE what carries the '.', while keeping both
# polymers. prepare_structures.py drops nucleic acid as well; this path must
# not, or there is nothing to coarse-grain.
python3 - <<'PYHET'
lines = [l for l in open("tests/out/cifgen/complex.pdb")
         if not l.startswith(("END", "MASTER"))]
lines += [
 "HETATM 9001 ZN    ZN Z 501      10.000  10.000  10.000  1.00 20.00          ZN\n",
 "HETATM 9002  O   HOH W 601      12.000  12.000  12.000  1.00 30.00           O\n",
 "HETATM 9003  O   HOH W 602      14.000  14.000  14.000  1.00 30.00           O\n",
 "END\n"]
open("tests/out/cifgen/het.pdb", "w").writelines(lines)
PYHET

# --- rule 4, which decides the FORMAT: mmCIF must quote a value holding an
# apostrophe, so every DNA sugar atom is written "C1'". The reader splits ATOM
# lines with a plain split(), keeps the quotes, and looks up the element mass
# by the name's first character -> KeyError: key '"' not found at
# biomath.jl:276, 85% into the DNA stage. No mmCIF can carry nucleic acid
# through this reader, so a complex must go as PDB.
if python3 bin/cif_for_genesis.py --in-structure tests/out/cifgen/het.pdb \
        --out-cif tests/out/cifgen/refused.cif \
        > tests/out/cifgen/refused.txt 2>&1; then
    echo "FAIL: writing mmCIF for a model with nucleic acid was allowed"
    cat tests/out/cifgen/refused.txt; exit 1
fi
grep -q "apostrophe" tests/out/cifgen/refused.txt || {
    echo "FAIL: the refusal does not name the cause"
    cat tests/out/cifgen/refused.txt; exit 1; }
[ ! -e tests/out/cifgen/refused.cif ] || {
    echo "FAIL: a file the reader cannot read was still written"; exit 1; }

python3 bin/cif_for_genesis.py --in-structure tests/out/cifgen/het.pdb \
    --out-pdb tests/out/cifgen/het_genesis.pdb > tests/out/cifgen/pdb.txt
python3 - <<'PYPDB'
rows = [l for l in open("tests/out/cifgen/het_genesis.pdb")
        if l.startswith(("ATOM", "HETATM"))]
assert len(rows) == 53, f"expected 53 polymer atoms, got {len(rows)}"
assert not any(l.startswith("HETATM") for l in rows), \
    "the Zn or a water survived into the PDB"
names = {l[12:16] for l in rows}
assert any("'" in n for n in names), "no primed DNA atom name survived"
assert not any('"' in n for n in names), \
    "an atom name is quoted; PDB names must be bare"
chains = {l[21] for l in rows}
assert chains == {"D", "E", "P"}, f"chains lost in the PDB: {chains}"
print("  mmCIF refused for nucleic acid; PDB written with bare primed names")
PYPDB
grep -q "WITHOUT --mmCIF" tests/out/cifgen/pdb.txt || {
    echo "FAIL: the PDB report does not say to drop --mmCIF"; exit 1; }

# And the checker flags quoted names in an mmCIF it is handed. gemmi writes it
# here directly, since the script now refuses to produce one.
python3 - <<'PYQ'
import gemmi
st = gemmi.read_structure("tests/out/cifgen/complex.pdb")
st.setup_entities()
st.make_mmcif_document().write_file("tests/out/cifgen/quoted.cif")
PYQ
if python3 bin/cif_for_genesis.py --in-structure tests/out/cifgen/quoted.cif \
        --check-only > tests/out/cifgen/quoted.txt 2>&1; then
    echo "FAIL: quoted atom names in an mmCIF complex were not caught"
    cat tests/out/cifgen/quoted.txt; exit 1
fi
grep -q "is quoted" tests/out/cifgen/quoted.txt || {
    echo "FAIL: the report does not name the quoting problem"
    cat tests/out/cifgen/quoted.txt; exit 1; }
echo "cif_for_genesis: 4 reader rules checked; both output routes exercised"

echo "--- cg_native_bead_map: the native structure in the pipeline's units ---"
# footprint_min can only be judged against the native footprint if the native
# structure is measured by the SAME code, so the converter's output has to be
# accepted by calibrate_thresholds.py, which imports extract_occupancy's own
# contiguous_runs() and load_frames().
rm -rf tests/out/cgmap && mkdir -p tests/out/cgmap/run
python3 tests/make_duplex_footprint_fixture.py \
    --out tests/out/cgmap/complex.pdb > /dev/null
python3 tests/make_cg_gro_fixture.py --in-pdb tests/out/cgmap/complex.pdb \
    --out-gro tests/out/cgmap/blunt.gro --out-pdb tests/out/cgmap/blunt.pdb \
    > /dev/null
python3 bin/cg_native_bead_map.py --gro tests/out/cgmap/blunt.gro \
    --structure tests/out/cgmap/blunt.pdb \
    --out-npz tests/out/cgmap/run/blunt.npz \
    --out-bead-map tests/out/cgmap/blunt.tsv > tests/out/cgmap/blunt.txt
# A deposited complex has an overhang, which the pipeline's blunt-duplex rule
# (merge_cg_system.split_dna_strands) refuses. 6CT9 is 13 nt against 16.
python3 tests/make_cg_gro_fixture.py --in-pdb tests/out/cgmap/complex.pdb \
    --out-gro tests/out/cgmap/over.gro --out-pdb tests/out/cgmap/over.pdb \
    --trim-5prime 3 > /dev/null
python3 bin/cg_native_bead_map.py --gro tests/out/cgmap/over.gro \
    --structure tests/out/cgmap/over.pdb \
    --out-npz tests/out/cgmap/over.npz \
    --out-bead-map tests/out/cgmap/over.tsv > tests/out/cgmap/over.txt
python3 - <<'PYMAP'
import collections

def rows(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        assert head == ["bead_index", "role", "nt_index", "strand", "copy"], head
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]

blunt, over = rows("tests/out/cgmap/blunt.tsv"), rows("tests/out/cgmap/over.tsv")

# bead_index must be 0..N-1 with no gaps or extract_occupancy refuses it, and
# an off-by-one here would index the coordinate array one bead out.
for name, r in (("blunt", blunt), ("overhang", over)):
    idx = [int(x["bead_index"]) for x in r]
    assert idx == list(range(len(r))), f"{name}: bead_index is not 0..N-1"

# 5 CA + two strands of 24 nt at 3 beads each less the 5'-terminal DP
assert len(blunt) == 5 + 2 * (24 * 3 - 1) == 147, len(blunt)
bc = collections.Counter(x["role"] for x in blunt)
assert bc["protein"] == 5 and bc["dna"] == 142 and not bc["dna_unpaired"], bc
nts = sorted({int(x["nt_index"]) for x in blunt if x["role"] == "dna"})
assert nts == list(range(1, 25)), f"blunt axis is not 1..24: {nts[:5]}...{nts[-3:]}"
# both strands must reach every base pair, or the pooling in
# extract_occupancy.py:245 would double-count one strand and miss the other
for s in ("1", "2"):
    got = sorted({int(x["nt_index"]) for x in blunt
                  if x["role"] == "dna" and x["strand"] == s})
    assert got == list(range(1, 25)), f"strand {s} covers {len(got)} of 24 bp"

# The overhang's unpaired nucleotides keep their rows but are excluded from the
# measurement: neither role == "dna" nor role == "protein" matches.
oc = collections.Counter(x["role"] for x in over)
assert oc["dna_unpaired"] == 9, f"expected 9 unpaired BEADS (3 nt), got {oc}"
assert oc["protein"] == 5 and oc["dna"] == 124, oc
onts = sorted({int(x["nt_index"]) for x in over if x["role"] == "dna"})
assert onts == list(range(1, 22)), f"overhang axis is not 1..21: {onts}"

# The summary must agree with the file it wrote. An earlier version counted
# unpaired RESIDUES and reported them as beads, saying 3 where the file held 9.
rep = open("tests/out/cgmap/over.txt").read()
assert "dna 124" in rep and "dna_unpaired 9" in rep, rep
assert "4..24 (21 bp" in rep, f"the axis is not reported from the structure: {rep}"
print("  bead_index 0-based; blunt axis 1..24 on both strands; overhang 21 bp + 9 unpaired beads")
PYMAP
# The real check: the pipeline's own calibrator reads it and reports a footprint.
python3 bin/calibrate_thresholds.py --run-dir tests/out/cgmap/run \
    --bead-map tests/out/cgmap/blunt.tsv --box-angstrom 200 --equil-frac 0 \
    --cutoffs 8 12 --footprints 6 12 > tests/out/cgmap/calib.txt
grep -q "duplex 24 nt" tests/out/cgmap/calib.txt || {
    echo "FAIL: the calibrator did not read the converted duplex"
    cat tests/out/cgmap/calib.txt; exit 1; }
grep -q "1 analysed frames" tests/out/cgmap/calib.txt || {
    echo "FAIL: the one-frame npz was not analysed (equil_frac discarded it?)"
    cat tests/out/cgmap/calib.txt; exit 1; }
# Strand identity comes from the sequence, not from chain order, and a .gro
# that is not the same molecule must be refused rather than mapped.
if python3 bin/cg_native_bead_map.py --gro tests/out/cgmap/blunt.gro \
        --structure tests/out/cgmap/over.pdb \
        --out-npz tests/out/cgmap/bad.npz \
        --out-bead-map tests/out/cgmap/bad.tsv > tests/out/cgmap/bad.txt 2>&1; then
    echo "FAIL: a .gro and structure with different sequences were accepted"
    cat tests/out/cgmap/bad.txt; exit 1
fi
grep -q "matches by sequence" tests/out/cgmap/bad.txt || {
    echo "FAIL: the refusal does not name the sequence mismatch"
    cat tests/out/cgmap/bad.txt; exit 1; }
echo "cg_native_bead_map: blunt and overhang mapped; calibrate_thresholds reads it"

echo "--- site_occupancy: contact broken down by cGAS binding site ---"
# Occupancy alone is one number per frame and says nothing about WHERE on cGAS
# the DNA sits. These fixtures put protein residues on real annotated
# positions so every fraction below is checkable by hand.
rm -rf tests/out/sites && mkdir -p tests/out/sites/run_a tests/out/sites/run_b
python3 tests/make_duplex_footprint_fixture.py \
    --out tests/out/sites/base.pdb > /dev/null
python3 - <<'PYNUM'
# 173,176,187,195 are site-A key residues and 328 is a site-B key residue;
# 250 is in no annotated site. 173 is deliberately OUTSIDE the 175-198 spine
# helix, so a bead can carry a site without carrying an element.
for name, nums in (("a.pdb", [173, 176, 187, 195, 328]),
                   ("b.pdb", [173, 176, 187, 195, 250])):
    out, k, seen = [], -1, None
    for l in open("tests/out/sites/base.pdb"):
        if l.startswith(("ATOM", "HETATM")) and l[21] == "P":
            if l[22:26] != seen:
                seen = l[22:26]; k += 1
            l = l[:22] + f"{nums[k]:>4d}" + l[26:]
        out.append(l)
    open("tests/out/sites/" + name, "w").writelines(out)
PYNUM
for v in a b; do
    python3 tests/make_cg_gro_fixture.py --in-pdb tests/out/sites/$v.pdb \
        --out-gro tests/out/sites/$v.gro --out-pdb tests/out/sites/${v}_m.pdb \
        > /dev/null
    python3 bin/cg_native_bead_map.py --gro tests/out/sites/$v.gro \
        --structure tests/out/sites/${v}_m.pdb --sites docs/cgas_sites.tsv \
        --out-npz tests/out/sites/run_$v/f.npz \
        --out-bead-map tests/out/sites/$v.tsv > tests/out/sites/$v.txt
    python3 bin/site_occupancy.py --run-dir tests/out/sites/run_$v \
        --bead-map tests/out/sites/$v.tsv --sites docs/cgas_sites.tsv \
        --contact-cutoff 5.0 --box-angstrom 200 > tests/out/sites/${v}_occ.txt
done
python3 - <<'PYSITE'
import re

def rows(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]

a = {r["res_id"]: r for r in rows("tests/out/sites/a.tsv")
     if r["role"] == "protein"}
assert set(a) == {"173", "176", "187", "195", "328"}, sorted(a)
assert a["173"]["site"] == "A" and a["173"]["element"] == "", \
    f"173 is site A but outside the 175-198 spine helix: {a['173']}"
for n in ("176", "187", "195"):
    assert a[n]["site"] == "A" and a[n]["element"] == "spine_helix", a[n]
assert a["328"]["site"] == "B" and a["328"]["element"] == "", a["328"]
# Residues named in a site but absent from the model must stay in the
# denominator and be reported, or coverage is inflated.
rep = open("tests/out/sites/a.txt").read()
assert "A 4/6" in rep and "B 1/3" in rep, rep
assert "384, 407" in rep, f"absent site-A residues are not reported: {rep}"

def frac(path, site):
    for line in open(path):
        f = line.split()
        if len(f) > 3 and f[0] == site:
            return float(f[1])
    raise AssertionError(f"no row for site {site} in {path}")

def share(path, label):
    for line in open(path):
        if label in line:
            return float(line.split()[-2])
    raise AssertionError(f"no {label!r} row in {path}:\n{open(path).read()}")

# 4 of site A's 6 key residues contact, 1 of site B's 3, none of C's 11.
# The report prints three decimals, so the tolerance is 1e-3, not 1e-6.
assert abs(frac("tests/out/sites/a_occ.txt", "A") - 4 / 6) < 1e-3
assert abs(frac("tests/out/sites/a_occ.txt", "B") - 1 / 3) < 1e-3
assert frac("tests/out/sites/a_occ.txt", "C") == 0.0
# Every contacting bead is in a site here, so the key-residue share is 1. The
# ELEMENT share is 3/5, because 176/187/195 are in the 175-198 spine helix
# while 173 and 328 are not - that gap is why the partition is reported against
# elements as well: the key residues are a sparse marker set and read low even
# for a native complex (6CT9 scores 0.072 at 12 A against them).
assert abs(share("tests/out/sites/a_occ.txt", "KEY residues") - 1.0) < 1e-3
assert abs(share("tests/out/sites/a_occ.txt", "structural ELEMENT") - 3 / 5) < 1e-3
assert abs(share("tests/out/sites/a_occ.txt", "outside every") - 0.0) < 1e-3
# Variant b swaps the site-B residue for 250, which is in no site: site B drops
# to zero and one contacting bead in five is off-site.
assert frac("tests/out/sites/b_occ.txt", "B") == 0.0
assert abs(frac("tests/out/sites/b_occ.txt", "A") - 4 / 6) < 1e-3
assert abs(share("tests/out/sites/b_occ.txt", "KEY residues") - 0.8) < 1e-3
assert abs(share("tests/out/sites/b_occ.txt", "structural ELEMENT") - 3 / 5) < 1e-3
assert abs(share("tests/out/sites/b_occ.txt", "outside every") - 0.2) < 1e-3
occb = open("tests/out/sites/b_occ.txt").read()
assert "250:1" in occb, f"the off-site residue is not named: {occb}"
print("  site A 4/6, site B 1/3 -> 0; key share 1.000 -> 0.800, "
      "element share 0.600, 250 named")
PYSITE
# The PIPELINE's bead map, from merge_cg_system.py, has no res_id column - it
# never sees author numbering. Annotating at analysis time from the reference
# structure must give the SAME answer as a map that carries res_id, or the
# pipeline output and the native reference would not be comparable.
cut -f1-5 tests/out/sites/a.tsv > tests/out/sites/a_nores.tsv
python3 bin/site_occupancy.py --run-dir tests/out/sites/run_a \
    --bead-map tests/out/sites/a_nores.tsv --sites docs/cgas_sites.tsv \
    --protein-structure tests/out/sites/a_m.pdb \
    --contact-cutoff 5.0 --box-angstrom 200 \
    --out-tsv tests/out/sites/a_nores.out.tsv > tests/out/sites/a_nores.txt
python3 - <<'PYSAME'
def table(path):
    out = {}
    with open(path) as fh:
        fh.readline()
        for l in fh:
            f = l.rstrip("\n").split("\t")
            out[(f[0], f[1])] = round(float(f[2]), 6)
    return out

# a_occ.txt came from the res_id map; this one was annotated at analysis time.
got = table("tests/out/sites/a_nores.out.tsv")
assert abs(got[("site_coverage", "A")] - 4 / 6) < 1e-6, got
assert abs(got[("site_coverage", "B")] - 1 / 3) < 1e-6, got
assert abs(got[("contact_partition", "share_structural_element")] - 3 / 5) < 1e-6, got
# Mapping without residue names is a weaker check than the native path's, and
# the output has to say so rather than let it pass as equivalent.
rep = open("tests/out/sites/a_nores.txt").read()
assert "RESIDUE COUNT only" in rep, f"the weaker guarantee is not stated: {rep}"
print("  analysis-time annotation matches the res_id map, and says the check "
      "was by count")
PYSAME
# The pipeline process must stay GATED on both parameters: the site table
# cannot be applied without a structure to read author numbering from, and
# enabling it must never be able to rehash a campaign in flight.
grep -q "params.site_table && params.site_reference_structure" main.nf || {
    echo "FAIL: SITE_OCCUPANCY is not gated on both parameters in main.nf"
    exit 1; }
grep -q "site_reference_structure = null" nextflow.config || {
    echo "FAIL: site_reference_structure must default to null, or enabling "
    echo "      the breakdown would change every existing run's task hashes"
    exit 1; }
# extract_occupancy.py must stay out of this: its headline number is already
# published by a running campaign.
git diff --name-only main -- bin/extract_occupancy.py 2>/dev/null | grep -q . && {
    echo "FAIL: bin/extract_occupancy.py was modified; the per-site breakdown"
    echo "      must not move a number the campaign has already produced"
    exit 1; }
echo "site_occupancy: per-site coverage, partition, analysis-time annotation, gating"

echo "--- retry on transient filesystem errors ---"
# A single BeeGFS read error (libpthread.so.0: "cannot read file data:
# Input/output error", exit 127) ended a campaign holding 1,396 finished
# simulations, because no errorStrategy was set anywhere and Nextflow's
# default is terminate.
grep -q "errorStrategy" nextflow.config || {
    echo "FAIL: no errorStrategy in nextflow.config; one transient read error"
    echo "      will again terminate a whole campaign"
    exit 1; }
grep -q "task.exitStatus == 127" nextflow.config || {
    echo "FAIL: the retry is not keyed on exit status 127, the signature of a"
    echo "      container-image read failure"
    exit 1; }
# Must stay narrow. A blanket retry would mask real script failures, which
# exit 1, and would turn a deterministic bug into three identical failures.
grep -q "return 'terminate'" nextflow.config || {
    echo "FAIL: non-127 failures must still terminate, not retry"
    exit 1; }
# The project sets no time limits anywhere, and a retry must not introduce
# one. Checked as a directive assignment rather than as the word "time":
# Nextflow comments start with // and an earlier version of this guard
# matched its own explanatory comment instead of any code.
if grep -qE "^[[:space:]]*time[[:space:]]*=" nextflow.config; then
    echo "FAIL: a time directive is set in nextflow.config"; exit 1
fi
echo "retry: keyed on 127, narrow, and introduces no time directive"

echo
echo "PASS: full chain completed. Report at tests/out/report/index.html"
